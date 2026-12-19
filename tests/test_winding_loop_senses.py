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


if __name__ == '__main__':
    unittest.main()
