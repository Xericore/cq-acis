"""Independent stepped-cylinder area and actual shell-incidence regressions."""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from ocp_helpers import make_box
from test_m4_geometry import raw, cone

N, R = a.NULL_REF, a.EntityRef


def stepped_cylinder(alpha=.2, beta=3., bottom=0., low=4., high=6., *, split_base=False):
    """Radius two; upper rim has two horizontal arcs and two vertical steps."""
    surface = cone(major_axis=a.Vec3(2, 0, 0), reference_radius=2,
                   parameter_scale=2, sin_half_angle=0., cos_half_angle=1.)
    entries = [a.FaceEntity(raw(0, 'face'), N, N, R(2), N, N, R(1), False, False, None),
               replace(surface, raw=raw(1, 'cone-surface')), None, None]

    def ring(loop_index, vertices, specs, reverse):
        vertex_refs = []
        for xyz in vertices:
            i = len(entries)
            entries.extend([a.VertexEntity(raw(i, 'vertex'), N, N, R(i+1)),
                            a.PointEntity(raw(i+1, 'point'), N, xyz)])
            vertex_refs.append(R(i))
        coedges = []
        for j, (kind, first, last, z) in enumerate(specs):
            i = len(entries)
            start, end = vertices[j], vertices[(j+1) % len(vertices)]
            if kind == 'circle':
                curve = a.EllipseCurveEntity(raw(i+2, 'ellipse-curve'), N,
                    a.Vec3(0, 0, z), a.Vec3(0, 0, 1), a.Vec3(2, 0, 0), 1., None)
            else:
                curve = a.StraightCurveEntity(raw(i+2, 'straight-curve'), N,
                    start, (end-start).normalized(), None)
                first, last = 0., (end-start).magnitude
            entries.extend([None, a.EdgeEntity(raw(i+1, 'edge'), N,
                vertex_refs[j], first, vertex_refs[(j+1) % len(vertices)], last,
                R(i), R(i+2), False, None), curve])
            coedges.append(i)
        order = coedges[::-1] if reverse else coedges
        for j, i in enumerate(order):
            entries[i] = a.CoedgeEntity(raw(i, 'coedge'), N, R(order[(j+1) % len(order)]),
                R(order[j-1]), N, R(i+1), reverse, R(loop_index), N)
        entries[loop_index] = a.LoopEntity(raw(loop_index, 'loop'), N,
            R(3) if loop_index == 2 else N, R(order[0]), R(0))

    def point(u, z):
        return a.Vec3(2*math.cos(u), 2*math.sin(u), z)

    if split_base:
        ring(2, [point(0., bottom), point(math.pi, bottom)],
             [('circle', 0., math.pi, bottom), ('circle', math.pi, 2*math.pi, bottom)], False)
    else:
        ring(2, [point(0., bottom)], [('circle', 0., 2*math.pi, bottom)], False)
    ring(3, [point(alpha, low), point(beta, low), point(beta, high), point(alpha, high)],
         [('circle', alpha, beta, low), ('line', 0., 0., 0.),
          ('circle', beta, alpha+2*math.pi, high), ('line', 0., 0., 0.)], True)
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entries))


def with_reversed_sense(model):
    """The same face with the opposite face sense: the face reversed and every loop traversed the other way."""
    def turned(e):
        if isinstance(e, a.CoedgeEntity):
            return replace(e, reversed=not e.reversed, next_coedge=e.previous_coedge, previous_coedge=e.next_coedge)
        return replace(e, reversed=not e.reversed) if isinstance(e, a.FaceEntity) else e
    return replace(model, entities=tuple(turned(e) for e in model.entities))


class CylinderSeamTests(unittest.TestCase):
    def test_mitred_steps_preserve_half_ellipses_and_straight_generators(self):
        for bottom in (0., 4., 4.5):
            model = stepped_cylinder(-math.pi / 2, math.pi / 2, bottom=bottom)
            entries = list(model.entities)
            _, low_arc, high_arc = [e for e in entries if isinstance(e, a.EllipseCurveEntity)]
            for curve, slope in ((low_arc, .75), (high_arc, -.75)):
                entries[curve.index] = replace(curve, major_axis=a.Vec3(2, 0, 2*slope),
                    normal=a.Vec3(-slope, 0, 1).normalized(), ratio=.8)
            converter = a.CadQueryConverter(replace(model, entities=tuple(entries)), backend='occt')
            with self.subTest(bottom=bottom):
                if bottom:
                    with self.assertRaises(a.CadQueryConversionError):
                        converter._face(entries[0], _Placement(None, 1.))
                else:
                    face = converter._face(entries[0], _Placement(None, 1.))
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(face.Area(), 20 * math.pi + 12, delta=1e-6)
                    self.assertEqual(converter.periodic_seam_faces[0]['source_edges'], 5)

    def test_mitred_seam_does_not_land_on_an_existing_rim_vertex(self):
        from OCP.BRep import BRep_Tool
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape

        converter, entries, face = self.mitred_face()
        self.assertTrue(face.isValid())
        (seam,) = (edge for edge in face.Edges() if BRep_Tool.IsClosed_s(edge.wrapped, face.wrapped))
        for vertex in face.Vertices():
            if any(math.dist(vertex.toTuple(), (p.location.x, p.location.y, p.location.z)) <= converter.tolerance
                   for p in entries if isinstance(p, a.PointEntity)):
                distance = BRepExtrema_DistShapeShape(vertex.wrapped, seam.wrapped)
                self.assertTrue(distance.IsDone())
                self.assertGreater(distance.Value(), converter.tolerance)

    def test_mitred_face_keeps_the_default_cut_when_the_chart_seam_refuses(self):
        from unittest import mock
        from cq_acis import _analytic_seams

        with mock.patch.object(_analytic_seams, 'periodic_seam_face', return_value=None) as chart:
            converter, _, face = self.mitred_face()
        chart.assert_called_once()
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), self.mitred_face()[2].Area(), delta=1e-6)
        (record,) = converter.periodic_seam_faces
        self.assertTrue(record['elliptic_sections'])

    def mitred_face(self):
        # A half-ellipse intersects the chart cut at a joint in the rim.
        model = stepped_cylinder(0., math.pi, split_base=True)
        entries = list(model.entities)
        _, _, low_arc, high_arc = [e for e in entries if isinstance(e, a.EllipseCurveEntity)]
        for curve, slope in ((low_arc, .25), (high_arc, -.25)):
            entries[curve.index] = replace(curve, major_axis=a.Vec3(2, 0, 2*slope),
                normal=a.Vec3(-slope, 0, 1).normalized(), ratio=1 / math.hypot(1, slope))
        # Move the four saved vertices onto the two changed sections and adjust
        # the generator segment clocks, without welding any vertices together.
        for entry in model.entities:
            if isinstance(entry, a.PointEntity) and entry.location.z:
                p = entry.location
                entries[entry.index] = replace(entry, location=a.Vec3(p.x, p.y,
                    p.z + (.25 if p.z == 4. else -.25) * p.x))
        for edge in (e for e in model.entities if isinstance(e, a.EdgeEntity)):
            curve = entries[edge.curve.index]
            if isinstance(curve, a.StraightCurveEntity):
                points = []
                for ref in (edge.start_vertex, edge.end_vertex):
                    vertex = entries[ref.index]
                    assert isinstance(vertex, a.VertexEntity)
                    point = entries[vertex.point.index]
                    assert isinstance(point, a.PointEntity)
                    points.append(point.location)
                start, end = points
                entries[curve.index] = replace(curve, origin=start)
                entries[edge.index] = replace(edge, end_parameter=(end-start).magnitude)

        converter = a.CadQueryConverter(replace(model, entities=tuple(entries)), backend='occt')
        source = entries[0]
        assert isinstance(source, a.FaceEntity)
        return converter, entries, converter._face(source, _Placement(None, 1.))

    def test_step_area_and_all_source_vertices_survive_chart_seam(self):
        from OCP.BRep import BRep_Tool
        for alpha, beta in ((.2, 3.), (-.3, 2.1)):
            source = stepped_cylinder(alpha, beta)
            c = a.CadQueryConverter(source)
            face = c._face(source.entities[0], _Placement(None, 1.))
            expected = 2 * (4*(beta-alpha) + 6*(2*math.pi-beta+alpha))
            self.assertTrue(face.isValid())
            self.assertAlmostEqual(face.Area(), expected, delta=1e-6)
            self.assertEqual(len(c.periodic_seam_faces), 1)
            self.assertEqual(c.periodic_seam_faces[0]['source_edges'], 5)
            self.assertEqual(c.periodic_seam_faces[0]['seam_edges'], 1)
            self.assertEqual(source, source.to_native().to_model())
            for entry in source.entities:
                if isinstance(entry, a.PointEntity):
                    self.assertTrue(any(math.dist(v.toTuple(), (entry.location.x, entry.location.y,
                        entry.location.z)) < c.tolerance for v in face.Vertices()))
            self.assertTrue(all(BRep_Tool.Tolerance_s(e.wrapped) <= math.nextafter(c.tolerance, math.inf)
                                for e in face.Edges()))

    def test_translation_scale_and_loop_order_do_not_change_the_trim(self):
        source = stepped_cylinder()
        entries = list(source.entities)
        entries[0] = replace(entries[0], loop=R(3))
        entries[2] = replace(entries[2], next_loop=N)
        entries[3] = replace(entries[3], next_loop=R(2))
        transform = a.TransformEntity(raw(0, 'transform'),
            (1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5), 1, False, False, False)
        for model in (source, replace(source, entities=tuple(entries))):
            c = a.CadQueryConverter(model)
            face = c._face(model.entities[0], _Placement(transform, 2.))
            self.assertTrue(face.isValid())
            self.assertAlmostEqual(face.Area(), 8 * (4*2.8 + 6*(2*math.pi-2.8)), delta=1e-6)

    def test_face_sense_is_applied_once_when_the_chart_seam_repairs_a_reversed_face(self):
        # A reversed face (normal toward the axis) whose coedges all run in the reversed sense, as the
        # loop rule requires. The wire face needs a chart seam, so the seam repair runs on a face that
        # will be flipped afterwards; the repair must not change the face sense on its own.
        from OCP.TopAbs import TopAbs_REVERSED
        from ocp_helpers import face_normal_at
        for alpha, beta in ((.2, 3.), (-.3, 2.1)):
            for reversed_face in (False, True):
                source = stepped_cylinder(alpha, beta)
                if reversed_face:
                    source = with_reversed_sense(source)
                c = a.CadQueryConverter(source)
                with self.subTest(alpha=alpha, reversed_face=reversed_face):
                    face = c._face(source.entities[0], _Placement(None, 1.))
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(face.Area(), 2 * (4*(beta-alpha) + 6*(2*math.pi-beta+alpha)), delta=1e-6)
                    self.assertEqual(c.periodic_seam_faces[0]['seam_edges'], 1)
                    # z = 2 lies below both rims, so every angle is inside the face.
                    normal, _ = face_normal_at(face, location=(2., 0., 2.))
                    self.assertAlmostEqual(normal.x, -1. if reversed_face else 1., places=6)
                    self.assertEqual(face.wrapped.Orientation() == TopAbs_REVERSED, reversed_face)

    def test_mirrored_placement_keeps_its_previous_chart_seam_results(self):
        # Under a mirroring placement the face keeps the inside-test construction and the seam repair
        # does not restore senses: the reversed face is built toward the axis, the other is refused.
        from ocp_helpers import face_normal_at
        mirror = a.TransformEntity(raw(0, 'transform'),
            (-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5), 1, False, True, False)
        placement = _Placement(mirror, 2.)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            a.CadQueryConverter(stepped_cylinder())._face(stepped_cylinder().entities[0], placement)
        self.assertEqual(caught.exception.code, 'geometry.analytic_trim_mismatch')
        source = with_reversed_sense(stepped_cylinder())
        face = a.CadQueryConverter(source)._face(source.entities[0], placement)
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), 4 * 2 * (4*2.8 + 6*(2*math.pi-2.8)), delta=1e-5)
        origin, top = (placement.point(a.Vec3(0, 0, z)) for z in (0., 1.))
        axis = [t - o for t, o in zip(top, origin)]
        normal, point = face_normal_at(face)
        offset = [p - o for p, o in zip((point.x, point.y, point.z), origin)]
        along = sum(d * x for d, x in zip(offset, axis)) / sum(x * x for x in axis)
        radial = [d - along * x for d, x in zip(offset, axis)]
        self.assertLess(sum(n * r for n, r in zip((normal.x, normal.y, normal.z), radial)), 0.)

    def test_verifier_rejects_changed_trim_orientation_and_support(self):
        from OCP.BRep import BRep_Tool
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeEdge
        from OCP.Geom import Geom_CylindricalSurface
        from cq_acis._analytic_seams import cylinder_seam_face, _check_seam_boundaries
        source = stepped_cylinder()
        c = a.CadQueryConverter(source)
        p = _Placement(None, 1.)
        loops = tuple(source.entities[i] for i in (2, 3))
        geometry = c._cone_geometry(source.entities[0], source.entities[1], p)
        wires = [c._wire(loop, p, geometry) for loop in loops]
        boundaries = [(edge, BRep_Tool.Curve_s(edge.wrapped, 0., 0.),
                       *BRep_Tool.Range_s(edge.wrapped)) for wire in wires for edge in wire.Edges()]
        builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, True)
        builder.Add(wires[1].wrapped)
        result = cylinder_seam_face(c, source.entities[0], loops, wires, geometry, c.cq.Face(builder.Face()), p)
        edge, curve, first, last = boundaries[0]
        for lo, hi in ((first+.01, last), (first, last-.01)):
            trimmed = c.cq.Edge(BRepBuilderAPI_MakeEdge(curve, lo, hi).Edge())
            trimmed.wrapped.Orientation(edge.wrapped.Orientation())
            with self.assertRaisesRegex(ValueError, 'trim'):
                _check_seam_boundaries(c, result, geometry.surface, [(trimmed, curve, lo, hi), *boundaries[1:]])
        reversed_edge = c.cq.Edge(edge.wrapped.Reversed())
        with self.assertRaisesRegex(ValueError, 'reversed physical boundary'):
            _check_seam_boundaries(c, result, geometry.surface, [(reversed_edge, curve, first, last), *boundaries[1:]])
        wrong_surface = Geom_CylindricalSurface(geometry.surface.Position(), 2.01)
        with self.assertRaisesRegex(ValueError, 'support was changed'):
            _check_seam_boundaries(c, result, wrong_surface, boundaries)

    def test_off_surface_or_same_sense_boundaries_are_rejected(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from cq_acis._analytic_seams import cylinder_seam_face
        source = stepped_cylinder()
        c = a.CadQueryConverter(source)
        p = _Placement(None, 1.)
        loops = tuple(source.entities[i] for i in (2, 3))
        geometry = c._cone_geometry(source.entities[0], source.entities[1], p)
        wires = [c._wire(loop, p, geometry) for loop in loops]
        wires[1] = c.cq.Wire(wires[1].wrapped.Reversed())
        builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, True)
        builder.Add(wires[1].wrapped)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            cylinder_seam_face(c, source.entities[0], loops, wires, geometry, c.cq.Face(builder.Face()), p)
        self.assertEqual(caught.exception.code, 'geometry.boundary_orientation')
        entries = list(source.entities)
        curve = next(e for e in entries if isinstance(e, a.EllipseCurveEntity))
        entries[curve.index] = replace(curve, center=curve.center+a.Vec3(.01, 0, 0))
        with self.assertRaises(a.CadQueryConversionError):
            a.CadQueryConverter(replace(source, entities=tuple(entries)))._face(entries[0], p)
        entries = list(source.entities)
        point = next(e for e in entries if isinstance(e, a.PointEntity))
        entries[point.index] = replace(point, location=point.location+a.Vec3(.01, 0, 0))
        with self.assertRaises(a.CadQueryConversionError) as caught:
            a.CadQueryConverter(replace(source, entities=tuple(entries)))._face(entries[0], p)
        self.assertEqual(caught.exception.code, 'geometry.analytic_trim_mismatch')

    def test_unqualified_saved_chart_and_mirrored_traversal_are_rejected(self):
        source = stepped_cylinder()
        entries = list(source.entities)
        entries[1] = replace(entries[1], u_range=a.ParameterRange(0., 1.))
        with self.assertRaises(a.CadQueryConversionError):
            a.CadQueryConverter(replace(source, entities=tuple(entries)))._face(entries[0], _Placement(None, 1.))
        mirror = a.TransformEntity(raw(0, 'transform'),
            (-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5), 1, False, True, False)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            a.CadQueryConverter(source)._face(source.entities[0], _Placement(mirror, 2.))
        self.assertEqual(caught.exception.code, 'geometry.analytic_trim_mismatch')


class ShellClosureTests(unittest.TestCase):
    def converter(self):
        return a.CadQueryConverter(a.AcisModel(a.AcisMetadata(), ()), backend='occt')

    def test_closed_incidence_restores_flag_without_changing_geometry(self):
        c = self.converter()
        box = c.cq.Shape.cast(make_box(2, 3, 4))
        shell = box.Shells()[0]
        shell.wrapped.Closed(False)
        c._check_shell_closure(shell, 7, 0)
        self.assertTrue(shell.Closed())
        actual = c.cq.Solid.makeSolid(shell)
        self.assertTrue(actual.isValid())
        self.assertAlmostEqual(actual.Volume(), 24.)
        self.assertEqual(len(actual.Faces()), 6)
        self.assertFalse(c.shell_closure_checks[0]['flag_was_closed'])

    def test_open_shell_cannot_be_accepted_even_with_a_true_flag(self):
        c = self.converter()
        box = c.cq.Shape.cast(make_box(2, 3, 4))
        shell = c.cq.Shell.makeShell(box.Faces()[:-1])
        for flag in (False, True):
            shell.wrapped.Closed(flag)
            with self.assertRaises(a.CadQueryConversionError) as caught:
                c._check_shell_closure(shell, 7, 0)
            self.assertEqual(caught.exception.code, 'geometry.shell_open')
        self.assertEqual(c.shell_closure_checks, [])

    def test_reversed_face_is_rejected_despite_closed_edge_incidence(self):
        from OCP.BRep import BRep_Builder
        from OCP.TopoDS import TopoDS_Shell
        c = self.converter()
        box = c.cq.Shape.cast(make_box(2, 3, 4))
        shell = TopoDS_Shell()
        builder = BRep_Builder()
        builder.MakeShell(shell)
        for i, face in enumerate(box.Faces()):
            builder.Add(shell, face.wrapped.Reversed() if i == 0 else face.wrapped)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            c._check_shell_closure(c.cq.Shell(shell), 7, 0)
        self.assertEqual(caught.exception.code, 'geometry.shell_orientation')


if __name__ == '__main__':
    unittest.main()
