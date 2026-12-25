"""Healed cylinder bands whose chart seam runs through a vertex of a hole (synthetic geometry only).

The repair of a face bounded by stored fits puts the seam at the origin of the chart. A hole with a vertex there hangs
on the seam by that one vertex: the face is valid, but a tessellation can join the two sides of the seam at it. The
converter records such a face, and moves the seam clear of the hole only for a caller that asks for it.
"""
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis.cadquery import _Placement
from ocp_helpers import face_normal_at
from test_periodic_chart_seams import FaceModel, cylinder_surface, reversed_loops, window

R, N = a.EntityRef, a.NULL_REF
RADIUS, HEIGHT = 2., 6.


def stored_fit(m, point, tangent, segments=32):
    """A raw stored cubic fit of the closed curve ``point(t)``, 0 <= t <= 2 pi, with its derivative ``tangent(t)``."""
    step = 2 * math.pi / segments
    poles = [point(0.)]
    for k in range(segments):
        t0, t1 = k * step, (k + 1) * step
        p0, p1, d0, d1 = point(t0), point(t1), tangent(t0), tangent(t1)
        poles += [tuple(p + d * step / 3 for p, d in zip(p0, d0)), tuple(p - d * step / 3 for p, d in zip(p1, d1)), p1]
    knots = [value for k in range(segments + 1) for value in (k * step, 3)]
    fit = ('nubs', 3, 0, segments + 1, *knots, *[c for p in poles for c in p], 1e-3)
    values = (N, b'\x0b', b'\x0f', 'int_int_cur', 22220, 0, *fit,
              'null_surface', 'null_surface', 'nullbs', 'nullbs', b'\x10', b'\x0b', b'\x0b')
    i = m._reserve()
    m.entries[i] = a.RawEntity(i, 'intcurve-curve', N, None, values)
    return R(i)


def bore(m, start, half_width=.5, pieces=1, z=3.):
    """An oval hole, clockwise from its vertex at u = ``start``, the end of its width; its area is pi half_width r."""
    side = math.copysign(1, half_width)

    def u(t):
        return start + half_width * (1 - math.cos(t))

    def point(t):
        return RADIUS * math.cos(u(t)), RADIUS * math.sin(u(t)), z + side * math.sin(t)

    def tangent(t):
        rate = half_width * math.sin(t)
        return -RADIUS * math.sin(u(t)) * rate, RADIUS * math.cos(u(t)) * rate, side * math.cos(t)

    curve = stored_fit(m, point, tangent)
    cuts = [2 * math.pi * k / pieces for k in range(pieces + 1)]
    vertices = [m.vertex(*point(t)) for t in cuts[:-1]]
    m.loop([(curve, vertices[k], cuts[k], vertices[(k + 1) % pieces], cuts[k + 1], False) for k in range(pieces)])


def lens(m, z=2.):
    """A hole between z and z + sin u, 0 <= u <= pi, one corner at the origin of the chart; its area is 2 r."""
    p, q = m.vertex(RADIUS, 0, z), m.vertex(-RADIUS, 0, z)
    k = math.hypot(RADIUS, 1.)
    upper = m.ellipse(a.Vec3(0, 0, z), a.Vec3(0, -1 / k, RADIUS / k), a.Vec3(0, RADIUS, 1), RADIUS / k)
    m.loop([(upper, p, -math.pi / 2, q, math.pi / 2, False),
            (m.circle(z, RADIUS), p, 0., q, math.pi, True)])


def band(*holes, reversed_face=False):
    """A band whose two rims are stored fits with a vertex at u = 0, and the holes."""
    m = FaceModel(cylinder_surface(RADIUS))
    for z, reverse in ((0., False), (HEIGHT, True)):
        curve, v0, v1 = m.stored_fit_circle(z, RADIUS), m.vertex(RADIUS, 0, z), m.vertex(-RADIUS, 0, z)
        first, second = (curve, v0, 0., v1, math.pi, reverse), (curve, v1, math.pi, v0, 2 * math.pi, reverse)
        m.loop([second, first] if reverse else [first, second])
    for hole in holes:
        hole(m)
    if reversed_face:
        reversed_loops(m)
    return m.model(reversed_face)


BORE = math.pi * .5 * RADIUS
# name: (holes, their area)
PINCHED = {
    'lens': ((lens,), 2 * RADIUS),
    'bore of one closed edge': ((lambda m: bore(m, 0.),), BORE),
    'bore of three edges': ((lambda m: bore(m, 0., pieces=3),), BORE),
    'bore on the other side of the seam': ((lambda m: bore(m, 0., half_width=-.5),), BORE),
    'one of two holes': ((lambda m: bore(m, 2., z=4.5), lens), BORE + 2 * RADIUS),
}
CLEAR = {
    'no hole': (),
    'hole beside the seam': (lambda m: bore(m, .5),),
    'hole across the seam': (lambda m: window(m, lambda z: RADIUS, -.5, .35, 2., 4.),),
    # Its edges cross the seam at a vertex and between two vertices.
    'hole across the seam at a vertex': (lambda m: bore(m, -.5, pieces=4),),
}


class PinchedSeamTests(unittest.TestCase):
    def convert(self, model, **options):
        converter = a.CadQueryConverter(model, backend='occt', **options)
        return converter, converter._face(model.entities[0], _Placement(None, 1.))

    def seams(self, face):
        from OCP.BRep import BRep_Tool
        return [edge for edge in face.Edges() if BRep_Tool.IsClosed_s(edge.wrapped, face.wrapped)]

    def seam_distance(self, model, face):
        """The smallest distance of a source vertex from the seam."""
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.gp import gp_Pnt
        points = [e.location for e in model.entities if isinstance(e, a.PointEntity)]
        return min(BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(p.x, p.y, p.z)).Vertex(),
                                              seam.wrapped).Value() for p in points for seam in self.seams(face))

    def assert_band(self, face, holes_area, reversed_face):
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), 2 * math.pi * RADIUS * HEIGHT - holes_area, delta=5e-3)
        normal, _ = face_normal_at(face, location=(0., -RADIUS, 1.))
        self.assertAlmostEqual(normal.y, 1. if reversed_face else -1., places=3)

    def test_the_healed_face_is_kept_and_recorded(self):
        for name, (holes, area) in PINCHED.items():
            for reversed_face in (False, True):
                with self.subTest(name=name, reversed_face=reversed_face):
                    model = band(*holes, reversed_face=reversed_face)
                    converter, face = self.convert(model)
                    self.assert_band(face, area, reversed_face)
                    self.assertEqual(converter.pinched_seam_faces, [0])
                    self.assertEqual((len(converter.approximated_face_repairs), converter.periodic_seam_faces,
                                      converter.periodic_seam_refusals), (1, [], []))
                    self.assertLess(self.seam_distance(model, face), 1e-6)

    def test_a_caller_that_asks_for_it_gets_the_seam_clear_of_the_hole(self):
        for name, (holes, area) in PINCHED.items():
            for reversed_face in (False, True):
                with self.subTest(name=name, reversed_face=reversed_face):
                    model = band(*holes, reversed_face=reversed_face)
                    converter, face = self.convert(model, avoid_pinched_seams=True)
                    self.assert_band(face, area, reversed_face)
                    record, = converter.periodic_seam_faces
                    self.assertTrue(record['after_heal'])
                    self.assertEqual((record['face'], record['holes']), (0, len(holes)))
                    self.assertGreaterEqual(self.seam_distance(model, face), 100 * converter.tolerance)
                    # The repair is not in the result, so it is not reported as one.
                    self.assertEqual((converter.approximated_face_repairs, converter.pinched_seam_faces), ([], [0]))

    def test_another_face_is_not_recorded_and_not_changed(self):
        for name, holes in CLEAR.items():
            for avoid in (False, True):
                with self.subTest(name=name, avoid=avoid):
                    converter, face = self.convert(band(*holes), avoid_pinched_seams=avoid)
                    self.assertTrue(face.isValid())
                    self.assertEqual((converter.pinched_seam_faces, converter.periodic_seam_faces), ([], []))
                    self.assertEqual(len(converter.approximated_face_repairs), 1)

    def test_the_healed_face_stays_when_the_qualified_seam_refuses(self):
        model = band(lens)
        with mock.patch('cq_acis._analytic_seams._check_periodic_seam', side_effect=ValueError('forced')):
            converter, face = self.convert(model, avoid_pinched_seams=True)
        self.assert_band(face, 2 * RADIUS, False)
        self.assertLess(self.seam_distance(model, face), 1e-6)
        self.assertEqual((len(converter.approximated_face_repairs), converter.periodic_seam_faces), (1, []))
        refusal, = converter.periodic_seam_refusals
        self.assertIn('forced', refusal['reason'])

    def test_a_face_that_cannot_be_examined_is_kept_as_it_is(self):
        with mock.patch('OCP.BRepAdaptor.BRepAdaptor_Curve2d', side_effect=RuntimeError('forced')):
            converter, face = self.convert(band(lens), avoid_pinched_seams=True)
        self.assertTrue(face.isValid())
        self.assertEqual((converter.pinched_seam_faces, len(converter.approximated_face_repairs)), ([], 1))

    def test_the_answer_does_not_depend_on_where_the_boundary_starts(self):
        from OCP.BRep import BRep_Builder
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS, TopoDS_Wire
        from cq_acis._analytic_seams import seam_pinches_a_hole

        def started_at(converter, face, first):
            """The one-wire ``face`` with its edges listed from number ``first``; None past the last."""
            source, builder, edges = face.wrapped.Oriented(TopAbs_FORWARD), BRep_Builder(), []
            explorer = TopExp_Explorer(source, TopAbs_EDGE)
            while explorer.More():
                edges.append(explorer.Current())
                explorer.Next()
            if first >= len(edges):
                return None
            wire, turned = TopoDS_Wire(), TopoDS.Face_s(source.EmptyCopied())
            builder.MakeWire(wire)
            for edge in edges[first:] + edges[:first]:
                builder.Add(wire, edge)
            wire.Closed(True)
            builder.Add(turned, wire)
            return converter.cq.Face(turned)

        for holes, pinched in (((lens,), True), ((lambda m: bore(m, 0., pieces=3),), True), ((), False)):
            converter, face = self.convert(band(*holes))
            first = 0
            while (turned := started_at(converter, face, first)) is not None:
                with self.subTest(holes=len(holes), pinched=pinched, first=first):
                    self.assertEqual(seam_pinches_a_hole(turned), pinched)
                first += 1
            self.assertGreater(first, 4)

    def test_records_of_several_faces_keep_the_repairs_of_the_others(self):
        model = band(lens)
        converter = a.CadQueryConverter(model, backend='occt', avoid_pinched_seams=True)
        converter.approximated_face_repairs.append({'face': 7})
        converter._face(model.entities[0], _Placement(None, 1.))
        self.assertEqual(converter.approximated_face_repairs, [{'face': 7}])


if __name__ == '__main__':
    unittest.main()
