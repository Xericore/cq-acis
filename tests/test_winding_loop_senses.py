"""Faces between two loops that wind around a periodic support, bounded by stored fits (synthetic geometry).

Such a face has no chart seam, so it reaches the general wire construction and the repair of faces bounded by
stored fits. Two winding loops bound two complementary bands; only the source coedge senses tell them apart
(the face lies to the left of each coedge seen from the face normal). Every loop has to keep its source sense,
in either face sense and whichever loop comes first, and a finished face whose boundary runs against a source
coedge is refused with ``geometry.boundary_sense_mismatch``.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis.cadquery import _Placement
from ocp_helpers import face_normal_at
from test_m4_geometry import raw, torus
from test_periodic_chart_seams import FaceModel, cylinder_surface, reversed_loops

N, R = a.NULL_REF, a.EntityRef
MAJOR, MINOR = 4., 1.
HALF_WIDTH = .4  # the torus band spans u in [-0.4, 0.4], across the chart seam at u = 0
RADIUS, HEIGHT = 2., 4.


def stored_fit_circle(m, center, x, y, radius, tolerance=1e-3):
    """A raw ``int_int_cur`` record with a stored cubic fit of the circle center + radius (x cos t + y sin t).

    Four Bezier quadrants, the parameter is the angle; not an exact curve, so the face counts as bounded by a
    stored fit.
    """
    kappa = 4 / 3 * math.tan(math.pi / 8)

    def at(c, s):
        return [center[i] + radius * (c * x[i] + s * y[i]) for i in range(3)]

    poles = []
    for k in range(4):
        a0, a1 = k * math.pi / 2, (k + 1) * math.pi / 2
        (c0, s0), (c1, s1) = (math.cos(a0), math.sin(a0)), (math.cos(a1), math.sin(a1))
        quadrant = [at(c0, s0), at(c0 - kappa * s0, s0 + kappa * c0), at(c1 + kappa * s1, s1 - kappa * c1),
                    at(c1, s1)]
        poles.extend(quadrant if k == 0 else quadrant[1:])
    knots = [value for k in range(5) for value in (k * math.pi / 2, 3)]
    fit = ('nubs', 3, 0, 5, *knots, *[c for p in poles for c in p], tolerance)
    values = (N, b'\x0b', b'\x0f', 'int_int_cur', 22220, 0, *fit,
              'null_surface', 'null_surface', 'nullbs', 'nullbs', b'\x10', b'\x0b', b'\x0b')
    i = m._reserve()
    m.entries[i] = a.RawEntity(i, 'intcurve-curve', N, None, values)
    return R(i)


def winding_loop(m, center, x, y, radius, reverse):
    """A loop of two edges on one stored-fit circle; ``reverse`` runs it against x -> y."""
    fit = stored_fit_circle(m, center, x, y, radius)
    v0 = m.vertex(*[center[i] + radius * x[i] for i in range(3)])
    v1 = m.vertex(*[center[i] - radius * x[i] for i in range(3)])
    first, second = (fit, v0, 0., v1, math.pi, reverse), (fit, v1, math.pi, v0, 2 * math.pi, reverse)
    m.loop([second, first] if reverse else [first, second])


def meridian_loop(m, angle, reverse):
    """The meridian circle at ``angle``; unreversed it runs down the outer side (normal along +u)."""
    radial = (math.cos(angle), math.sin(angle), 0.)
    winding_loop(m, tuple(MAJOR * c for c in radial), radial, (0., 0., -1.), MINOR, reverse)


def torus_band(reversed_face, upper_first):
    """The torus band between the meridians at -0.4 and +0.4, the side the source coedge senses select."""
    surface = torus(MINOR)
    m = FaceModel(surface)
    m.entries[1] = replace(surface, raw=raw(1, 'torus-surface'))
    loops = [(-HALF_WIDTH, False), (HALF_WIDTH, True)]
    for angle, reverse in (loops[::-1] if upper_first else loops):
        meridian_loop(m, angle, reverse)
    if reversed_face:
        reversed_loops(m)
    return m.model(reversed_face)


def cylinder_band(reversed_face, upper_first):
    """The cylinder band between stored-fit rims at z = 0 (counter-clockwise from +z) and z = 4."""
    m = FaceModel(cylinder_surface(RADIUS))
    rims = [(0., False), (HEIGHT, True)]
    for z, reverse in (rims[::-1] if upper_first else rims):
        winding_loop(m, (0., 0., z), (1., 0., 0.), (0., 1., 0.), RADIUS, reverse)
    if reversed_face:
        reversed_loops(m)
    return m.model(reversed_face)


def convert(model):
    converter = a.CadQueryConverter(model)
    return converter, converter._face(model.entities[0], _Placement(None, 1.))


def boundary_turns(face, axis_point, axis, select):
    """The sense of every boundary piece selected by ``select(midpoint)`` about ``axis`` through ``axis_point``.

    +1 when the piece, in the face's own boundary orientation, turns counter-clockwise seen from +axis.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_REVERSED
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Pnt, gp_Vec
    turns = []
    explorer = TopExp_Explorer(face.wrapped, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        explorer.Next()
        if BRep_Tool.Degenerated_s(edge) or BRep_Tool.IsClosed_s(edge, face.wrapped):
            continue
        curve = BRepAdaptor_Curve(edge)
        point, tangent = gp_Pnt(), gp_Vec()
        curve.D1(.5 * (curve.FirstParameter() + curve.LastParameter()), point, tangent)
        if edge.Orientation() == TopAbs_REVERSED:
            tangent.Reverse()
        p = [point.X() - axis_point[0], point.Y() - axis_point[1], point.Z() - axis_point[2]]
        if not select((point.X(), point.Y(), point.Z())):
            continue
        moment = (axis[0] * (p[1] * tangent.Z() - p[2] * tangent.Y())
                  + axis[1] * (p[2] * tangent.X() - p[0] * tangent.Z())
                  + axis[2] * (p[0] * tangent.Y() - p[1] * tangent.X()))
        turns.append(1 if moment > 0 else -1)
    return turns


class TorusBandSideTests(unittest.TestCase):
    def test_band_between_two_meridian_loops_is_built_on_the_source_side(self):
        band_area = 2 * HALF_WIDTH * (2 * math.pi * MINOR) * MAJOR  # Pappus: the tube over 0.8 rad of the spine
        for reversed_face in (False, True):
            for upper_first in (False, True):
                with self.subTest(reversed_face=reversed_face, upper_first=upper_first):
                    converter, face = convert(torus_band(reversed_face, upper_first))
                    self.assertTrue(face.isValid())
                    # The cubic fits lie within 1e-3 of the circles; the complement would be 137.8.
                    self.assertAlmostEqual(face.Area(), band_area, delta=.01)
                    normal, _ = face_normal_at(face, location=(MAJOR + MINOR, 0., 0.))
                    self.assertAlmostEqual(normal.x, -1. if reversed_face else 1., places=6)
                    # Each meridian keeps its source sense about the spine's tangent (+u): the unreversed
                    # meridian turns counter-clockwise about it.
                    sense = -1 if reversed_face else 1
                    for angle, expected in ((-HALF_WIDTH, sense), (HALF_WIDTH, -sense)):
                        side = math.copysign(1., angle)
                        turns = boundary_turns(face, (MAJOR * math.cos(angle), MAJOR * math.sin(angle), 0.),
                                               (-math.sin(angle), math.cos(angle), 0.),
                                               lambda p, side=side: p[1] * side > 0)
                        self.assertTrue(turns)
                        self.assertEqual(set(turns), {expected}, (angle, turns))


class CylinderBandSideTests(unittest.TestCase):
    def test_band_between_two_rims_keeps_both_source_senses(self):
        for reversed_face in (False, True):
            for upper_first in (False, True):
                with self.subTest(reversed_face=reversed_face, upper_first=upper_first):
                    converter, face = convert(cylinder_band(reversed_face, upper_first))
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(face.Area(), 2 * math.pi * RADIUS * HEIGHT, delta=.01)
                    normal, _ = face_normal_at(face, location=(RADIUS, 0., HEIGHT / 2))
                    self.assertAlmostEqual(normal.x, -1. if reversed_face else 1., places=6)
                    sense = -1 if reversed_face else 1
                    for z, expected in ((0., sense), (HEIGHT, -sense)):
                        turns = boundary_turns(face, (0., 0., 0.), (0., 0., 1.),
                                               lambda p, z=z: abs(p[2] - z) < .01)
                        self.assertTrue(turns)
                        self.assertEqual(set(turns), {expected}, (z, turns))


class BoundarySenseGateTests(unittest.TestCase):
    def assert_refused_when_the_finished_face_is_turned(self, model):
        converter = a.CadQueryConverter(model)
        heal = converter._heal_approximated_face

        def turned(face, result):
            return converter._reverse_face(heal(face, result))

        with mock.patch.object(converter, '_heal_approximated_face', side_effect=turned):
            with self.assertRaises(a.CadQueryConversionError) as caught:
                converter._face(model.entities[0], _Placement(None, 1.))
        self.assertEqual(caught.exception.code, 'geometry.boundary_sense_mismatch')

    def test_a_finished_face_running_against_its_source_coedges_is_refused(self):
        self.assert_refused_when_the_finished_face_is_turned(torus_band(False, False))
        self.assert_refused_when_the_finished_face_is_turned(cylinder_band(True, False))

    def test_correctly_built_faces_pass_the_gate(self):
        for build in (torus_band, cylinder_band):
            for reversed_face in (False, True):
                with self.subTest(build=build.__name__, reversed_face=reversed_face):
                    _, face = convert(build(reversed_face, False))
                    self.assertTrue(face.isValid())


MIRROR = a.TransformEntity(raw(0, 'transform'), (-1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0), 1, False, True, False)
PATCH_U, PATCH_V = (.2, .6), (.2, .6)


def torus_patch():
    """The patch u in [.2, .6] x v in [.2, .6] of the ring torus, one exact loop counter-clockwise in (u, v)."""
    surface = torus(MINOR)
    m = FaceModel(surface)
    m.entries[1] = replace(surface, raw=raw(1, 'torus-surface'))
    (u1, u2), (v1, v2) = PATCH_U, PATCH_V

    def p(u, v):
        rho = MAJOR + MINOR * math.cos(v)
        return m.vertex(rho * math.cos(u), rho * math.sin(u), MINOR * math.sin(v))

    def parallel(v):
        return m.ellipse(a.Vec3(0, 0, MINOR * math.sin(v)), a.Vec3(0, 0, 1),
                         a.Vec3(MAJOR + MINOR * math.cos(v), 0, 0), 1.)

    def meridian(u):
        return m.ellipse(a.Vec3(MAJOR * math.cos(u), MAJOR * math.sin(u), 0), a.Vec3(math.sin(u), -math.cos(u), 0),
                         a.Vec3(MINOR * math.cos(u), MINOR * math.sin(u), 0), 1.)

    p11, p21, p22, p12 = p(u1, v1), p(u2, v1), p(u2, v2), p(u1, v2)
    m.loop([(parallel(v1), p11, u1, p21, u2, False), (meridian(u2), p21, v1, p22, v2, False),
            (parallel(v2), p12, u1, p22, u2, True), (meridian(u1), p11, v1, p12, v2, True)])
    return m.model()


def cylinder_window():
    """The window u in [1, 2] x z in [2, 4] of the radius-2 cylinder as the outer boundary of the face."""
    from test_periodic_chart_seams import window
    m = FaceModel(cylinder_surface(RADIUS))
    window(m, lambda z: RADIUS, 1., 2., 2., 4., hole_sense=False)
    return m.model()


class MirroredPlacementTests(unittest.TestCase):
    """A mirroring body placement turns every loop sense against the surface normal; those faces keep the
    inside-test construction and are not judged by the boundary sense check."""

    def convert(self, model):
        converter = a.CadQueryConverter(model)
        return converter, converter._face(model.entities[0], _Placement(MIRROR, 1.))

    def test_single_loop_faces_keep_their_area(self):
        (u1, u2), (v1, v2) = PATCH_U, PATCH_V
        patch_area = MINOR * (MAJOR * (v2 - v1) + MINOR * (math.sin(v2) - math.sin(v1))) * (u2 - u1)
        for build, expected in ((torus_patch, patch_area), (cylinder_window, 4.)):
            with self.subTest(build=build.__name__):
                converter, face = self.convert(build())
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), expected, places=6)
                self.assertFalse(converter._loop_senses_kept)

    def test_cylinder_bands_are_built_and_not_refused(self):
        for reversed_face in (False, True):
            for upper_first in (False, True):
                with self.subTest(reversed_face=reversed_face, upper_first=upper_first):
                    converter, face = self.convert(cylinder_band(reversed_face, upper_first))
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(face.Area(), 2 * math.pi * RADIUS * HEIGHT, delta=.01)
                    self.assertFalse(converter._loop_senses_kept)

    def test_torus_bands_keep_the_inside_test_construction(self):
        band_area = 2 * HALF_WIDTH * (2 * math.pi * MINOR) * MAJOR
        complement = 4 * math.pi ** 2 * MAJOR * MINOR - band_area
        for reversed_face in (False, True):
            for upper_first in (False, True):
                with self.subTest(reversed_face=reversed_face, upper_first=upper_first):
                    converter, face = self.convert(torus_band(reversed_face, upper_first))
                    self.assertTrue(face.isValid())
                    # The inside test picks one of the two bands; the source senses are not applied here.
                    self.assertTrue(any(abs(face.Area() - area) < .05 for area in (band_area, complement)),
                                    face.Area())
                    self.assertFalse(converter._loop_senses_kept)


if __name__ == '__main__':
    unittest.main()
