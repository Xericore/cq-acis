"""The outer branch of a spindle torus: a tube wider than its ring."""
import math
import unittest
from dataclasses import replace

import cq_acis as a

N = a.NULL_REF
R = a.EntityRef


def raw(index, name):
    return a.RawEntity(index, name, N, None)


def revolved(rims, faces):
    """A closed body of revolution about +Z from complete circles.

    ``rims`` holds ``(radius, height)`` of each circle; it runs counterclockwise
    seen from +Z. ``faces`` holds ``(make, reversed, loops)`` with ``loops`` a
    list of one-edge loops ``(rim, reversed)``.
    """
    entries = [a.BodyEntity(raw(0, 'body'), N, R(1), N, N),
               a.LumpEntity(raw(1, 'lump'), N, N, R(2), R(0)),
               None]
    rim_at = len(entries)
    for radius, height in rims:
        index = len(entries)
        entries.extend([
            a.EdgeEntity(raw(index, 'edge'), N, R(index + 2), 0., R(index + 2), 2 * math.pi, N, R(index + 1), False, None),
            a.EllipseCurveEntity(raw(index + 1, 'ellipse-curve'), N, a.Vec3(0, 0, height), a.Vec3(0, 0, 1),
                                 a.Vec3(radius, 0, 0), 1., None),
            a.VertexEntity(raw(index + 2, 'vertex'), N, R(index), R(index + 3)),
            a.PointEntity(raw(index + 3, 'point'), N, a.Vec3(radius, 0, height)),
        ])
    uses = {}
    face_at = []
    for make, reversed_face, loops in faces:
        face_index = len(entries)
        face_at.append(face_index)
        entries.extend([None, make(face_index + 1)])
        loop_indices = []
        for rim, sense in loops:
            loop_index = len(entries)
            loop_indices.append(loop_index)
            entries.extend([None, None])
            uses.setdefault(rim, []).append((loop_index + 1, sense, loop_index))
        for position, loop_index in enumerate(loop_indices):
            following = R(loop_indices[position + 1]) if position + 1 < len(loop_indices) else N
            entries[loop_index] = a.LoopEntity(raw(loop_index, 'loop'), N, following, R(loop_index + 1), R(face_index))
        entries[face_index] = (reversed_face, loop_indices[0])
    for rim, pair in uses.items():
        edge = rim_at + 4 * rim
        for position, (coedge, sense, loop_index) in enumerate(pair):
            partner = pair[1 - position][0] if len(pair) == 2 else None
            entries[coedge] = a.CoedgeEntity(raw(coedge, 'coedge'), N, R(coedge), R(coedge),
                                             R(partner) if partner is not None else N, R(edge), sense, R(loop_index), N)
        entries[edge] = replace(entries[edge], coedge=R(pair[0][0]))
    for position, face_index in enumerate(face_at):
        reversed_face, first_loop = entries[face_index]
        following = R(face_at[position + 1]) if position + 1 < len(face_at) else N
        entries[face_index] = a.FaceEntity(raw(face_index, 'face'), N, following, R(first_loop), R(2), N,
                                           R(face_index + 1), reversed_face, False, None)
    entries[2] = a.ShellEntity(raw(2, 'shell'), N, N, N, R(face_at[0]), N, R(1))
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entries))


def plane(height, normal):
    return lambda index: a.PlaneSurfaceEntity(raw(index, 'plane-surface'), N, a.Vec3(0, 0, height),
                                              a.Vec3(0, 0, normal), a.Vec3(1, 0, 0), False, None, None)


def torus(major, minor, *, reverse_v=False):
    return lambda index: a.TorusSurfaceEntity(raw(index, 'torus-surface'), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1),
                                              major, minor, a.Vec3(1, 0, 0), reverse_v, None, None)


def sphere(radius, *, reverse_v=False):
    return lambda index: a.SphereSurfaceEntity(raw(index, 'sphere-surface'), N, a.Vec3(0, 0, 0), radius,
                                               a.Vec3(0, 0, 1), a.Vec3(1, 0, 0), reverse_v, None, None)


def button(major=1., minor=3., *, inward=False, top=None, reverse_v=False):
    """A disc whose rim is rounded by a quarter of the tube: equator to the top latitude."""
    top = math.pi / 2 if top is None else top
    radius = major + minor * math.cos(top)
    rims = [(major + minor, 0.), (radius, minor * math.sin(top))]
    # Seen from outside the band runs along its lower rim and against its upper one.
    return revolved(rims, [
        (plane(0., -1), False, [(0, True)]),
        (torus(major, -minor if inward else minor, reverse_v=reverse_v), inward, [(0, False), (1, True)]),
        (plane(minor * math.sin(top), 1), False, [(1, False)]),
    ])


def dome(radius=5., height=3., *, reverse_v=False):
    """The part of a ball above the plane at ``height``: a disc and a cap."""
    rims = [(math.sqrt(radius ** 2 - height ** 2), height)]
    return revolved(rims, [
        (plane(height, -1), False, [(0, True)]),
        (sphere(radius, reverse_v=reverse_v), False, [(0, False)]),
    ])


def button_volume(major, minor, top=math.pi / 2):
    # Discs of radius major + minor*cos(v) stacked over the heights minor*sin(v).
    return math.pi * minor * (
        major ** 2 * math.sin(top)
        + major * minor * (top + math.sin(top) * math.cos(top))
        + minor ** 2 * (math.sin(top) - math.sin(top) ** 3 / 3))


class SpindleTorusTests(unittest.TestCase):
    def convert(self, model, backend='occt'):
        converter = a.CadQueryConverter(model, backend=backend)
        return converter, converter.convert_body(model.bodies()[0])

    def test_band_on_the_outer_branch_closes_a_solid(self):
        for major, minor in ((1., 3.), (2., 2.)):          # an apple and a horn torus
            for backend in ('occt', 'cadquery'):
                with self.subTest(major=major, minor=minor, backend=backend):
                    converter, shape = self.convert(button(major, minor), backend)
                    self.assertTrue(shape.isValid())
                    self.assertEqual(len(shape.Solids()), 1)
                    self.assertAlmostEqual(shape.Volume(), button_volume(major, minor), places=8)
                    record, = converter.spindle_torus_faces
                    self.assertAlmostEqual(record['latitude_limit'], math.acos(-major / minor), places=12)
                    self.assertAlmostEqual(record['latitudes'][0], 0., places=9)
                    self.assertAlmostEqual(record['latitudes'][1], math.pi / 2, places=9)

    def test_negative_tube_radius_only_reverses_the_surface_sense(self):
        converter, shape = self.convert(button(1., 3., inward=True))
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), button_volume(1., 3.), places=8)

    def test_the_chart_flag_does_not_choose_the_side_of_a_band(self):
        # `reverse_v` turns a parameter of the saved chart. The side a face
        # lies on follows from its loops and from the sign of the radius: a
        # band is the one between its two circles, not the rest of the tube.
        for major, minor in ((1., 3.), (2., 2.), (4., 1.)):   # apple, horn and ring
            for inward in (False, True):
                with self.subTest(major=major, minor=minor, inward=inward):
                    converter, shape = self.convert(button(major, minor, inward=inward, reverse_v=True))
                    self.assertTrue(shape.isValid())
                    self.assertEqual(len(shape.Solids()), 1)
                    self.assertAlmostEqual(shape.Volume(), button_volume(major, minor), places=8)

    def test_the_chart_flag_does_not_choose_the_side_of_a_sphere_cap(self):
        radius, height = 5., 3.
        cap = radius - height
        volume = math.pi * cap ** 2 * (3 * radius - cap) / 3
        for reverse_v in (False, True):
            with self.subTest(reverse_v=reverse_v):
                converter, shape = self.convert(dome(radius, height, reverse_v=reverse_v))
                self.assertTrue(shape.isValid())
                self.assertAlmostEqual(shape.Volume(), volume, places=8)

    def test_ring_torus_keeps_its_periodic_chart(self):
        converter, shape = self.convert(button(4., 1.))
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), button_volume(4., 1.), places=8)
        self.assertEqual(converter.spindle_torus_faces, [])

    def test_latitudes_beyond_the_axis_points_and_the_inner_branch_are_refused(self):
        # A band that would cross the latitude where the tube meets the axis.
        limit = math.acos(-1. / 3.)
        with self.assertRaises(a.CadQueryConversionError):
            self.convert(button(1., 3., top=limit + .2))
        # A negative major radius names the inner branch.
        with self.assertRaises(a.CadQueryConversionError) as caught:
            self.convert(button(-1., 3.))
        self.assertEqual(caught.exception.code, 'geometry.singular_torus_unsupported')

    def test_finished_face_is_held_to_its_band(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.Geom import Geom_ToroidalSurface
        from OCP.gp import gp_Ax3
        from cq_acis.cadquery import _Placement
        model = button(1., 3.)
        converter = a.CadQueryConverter(model, backend='occt')
        face = next(e for e in model.entities if isinstance(e, a.FaceEntity)
                    and isinstance(model.resolve(e.surface), a.TorusSurfaceEntity))
        chart = converter._closed_analytic_geometry(face, model.resolve(face.surface), _Placement(None, 1.))
        whole = Geom_ToroidalSurface(gp_Ax3(), 1., 3.)

        def patch(low, high):
            return converter.cq.Face(BRepBuilderAPI_MakeFace(whole, 0., 2 * math.pi, low, high, 1e-6).Face())

        converter._check_spindle_face(face, chart, patch(0., math.pi / 2))
        # The same two rims joined the other way round the tube.
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._check_spindle_face(face, chart, patch(math.pi / 2, 2 * math.pi))
        self.assertEqual(caught.exception.code, 'geometry.singular_torus_unsupported')
        with self.assertRaises(a.CadQueryConversionError):
            converter._check_spindle_face(face, chart, patch(-chart.latitude_limit - .1, 0.))


if __name__ == '__main__':
    unittest.main()
