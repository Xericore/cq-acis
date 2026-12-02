"""A sphere face whose boundary winds around the chart's pole gets a qualified chart.

Measured: a 37.5 mm sphere less a cap of half-angle 34 degrees, bounded by one loop of two half circles around the
source pole. On the default chart the loop crosses the seam and the face has no seam edge (BRepCheck: unorientable).
A face on the cap side of such a boundary is rebuilt on the same sphere with its pole axis perpendicular to the cap
and the seam on the far side (no pole, no seam); a face on the other side, larger than a hemisphere, keeps the pole
axis through the removed cap, so it carries the opposite pole and a seam. Only the parametrisation changes.
"""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from test_m4_topology import model, raw

N = a.NULL_REF
R = a.EntityRef
RADIUS = 37.5
HALF = math.radians(34.4)
PLACEMENT = _Placement(None, 1.0)


def _unit(v):
    m = math.sqrt(sum(c * c for c in v))
    return tuple(c / m for c in v)


def _cross(p, q):
    return (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])


def cap(axis=(0., 0., 1.), major=(1., 0., 0.), half=HALF, counterclockwise=True, face_reversed=False):
    """face 0 on sphere 1 (centre 0, pole +z, u along +x) bounded by loop 2: two arcs (edges 5, 6) of the circle at
    polar angle ``half`` about ``axis``, split at vertices 7 and 8 (a quarter and three quarters of a turn from
    ``major``). ``counterclockwise`` runs the loop counter-clockwise about ``axis``."""
    d, e1 = _unit(axis), _unit(major)
    normal = d if counterclockwise else tuple(-c for c in d)
    e2 = _cross(normal, e1)
    h, r = RADIUS * math.cos(half), RADIUS * math.sin(half)
    centre = tuple(h * c for c in d)

    def at(t):
        return a.Vec3(*(centre[i] + r * (math.cos(t) * e1[i] + math.sin(t) * e2[i]) for i in range(3)))
    t0, t1 = math.pi / 2, 3 * math.pi / 2
    return model([
        a.FaceEntity(raw(0, "face"), N, N, R(2), N, N, R(1), face_reversed, False, None),
        a.SphereSurfaceEntity(raw(1, "sphere-surface"), N, a.Vec3(0, 0, 0), RADIUS, a.Vec3(0, 0, 1),
                              a.Vec3(1, 0, 0), False, None, None),
        a.LoopEntity(raw(2, "loop"), N, N, R(3), R(0)),
        a.CoedgeEntity(raw(3, "coedge"), N, R(4), R(4), N, R(5), False, R(2), N),
        a.CoedgeEntity(raw(4, "coedge"), N, R(3), R(3), N, R(6), False, R(2), N),
        a.EdgeEntity(raw(5, "edge"), N, R(7), t0, R(8), t1, R(3), R(9), False, "unknown"),
        a.EdgeEntity(raw(6, "edge"), N, R(8), t1, R(7), t0 + 2 * math.pi, R(4), R(9), False, "unknown"),
        a.VertexEntity(raw(7, "vertex"), N, R(5), R(10)),
        a.VertexEntity(raw(8, "vertex"), N, R(5), R(11)),
        a.EllipseCurveEntity(raw(9, "ellipse-curve"), N, a.Vec3(*centre), a.Vec3(*normal), a.Vec3(*(r * c for c in e1)),
                             1.0, None),
        a.PointEntity(raw(10, "point"), N, at(t0)),
        a.PointEntity(raw(11, "point"), N, at(t1)),
    ])


def cap_area(half=HALF):
    return 2 * math.pi * RADIUS ** 2 * (1 - math.cos(half))


def all_edges(face):
    """Every distinct edge, degenerated ones included (cadquery's Edges() leaves those out)."""
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    edges = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(face.wrapped, TopAbs_EDGE, edges)
    return [TopoDS.Edge_s(edges.FindKey(i)) for i in range(1, edges.Extent() + 1)]


def normal_at(face, point):
    from OCP.BRepGProp import BRepGProp_Face
    from OCP.BRep import BRep_Tool
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
    from OCP.gp import gp_Pnt, gp_Vec
    projection = GeomAPI_ProjectPointOnSurf(gp_Pnt(*point), BRep_Tool.Surface_s(face.wrapped))
    u, v = projection.LowerDistanceParameters()
    p, n = gp_Pnt(), gp_Vec()
    BRepGProp_Face(face.wrapped).Normal(u, v, p, n)
    return _unit((n.X(), n.Y(), n.Z()))


class SphereChartTests(unittest.TestCase):
    def build(self, source, placement=PLACEMENT):
        converter = a.CadQueryConverter(source)
        try:
            return converter, converter._face(source.entities[0], placement)
        except a.CadQueryConversionError as error:
            raise AssertionError(f"{error}; chart refusals {converter.sphere_chart_refusals}") from error

    def assert_plain_cap(self, face, outward):
        from OCP.BRep import BRep_Tool
        self.assertTrue(face.isValid())
        self.assertEqual(len(face.Wires()), 1)
        edges = all_edges(face)
        self.assertEqual(len(edges), 2)  # the two source arcs: no chart seam, no degenerated pole edge
        for edge in edges:
            self.assertFalse(BRep_Tool.Degenerated_s(edge))
            self.assertFalse(BRep_Tool.IsClosed_s(edge, face.wrapped))
        self.assertAlmostEqual(face.Area(), cap_area(), delta=1e-6 * cap_area())
        top = normal_at(face, (0., 0., RADIUS))
        self.assertGreater(top[2] * (1 if outward else -1), 1 - 1e-9)

    def test_an_outward_cap_around_the_pole_gets_a_chart_without_pole_or_seam(self):
        converter, face = self.build(cap())
        self.assert_plain_cap(face, outward=True)
        record, = converter.sphere_chart_faces
        self.assertEqual((record["face"], record["kind"], record["edges"]), (0, "cap", [5, 6]))
        self.assertAlmostEqual(record["boundary_half_angle_deg"], math.degrees(HALF), delta=1e-6)
        self.assertEqual(converter.sphere_chart_refusals, [])

    def test_an_inward_cap_keeps_its_sense(self):
        converter, face = self.build(cap(counterclockwise=False, face_reversed=True))
        self.assert_plain_cap(face, outward=False)
        self.assertEqual(len(converter.sphere_chart_faces), 1)

    def assert_cap_complement(self, face, outward):
        from OCP.BRep import BRep_Tool
        self.assertTrue(face.isValid())
        edges = all_edges(face)
        degenerated = [e for e in edges if BRep_Tool.Degenerated_s(e)]
        seams = [e for e in edges if not BRep_Tool.Degenerated_s(e) and BRep_Tool.IsClosed_s(e, face.wrapped)]
        self.assertEqual(len(degenerated), 1)  # the pole opposite the removed cap
        self.assertEqual(len(seams), 1)  # through the loop's first vertex: no source edge is split
        self.assertEqual(len(edges), 4)
        complement = 4 * math.pi * RADIUS ** 2 - cap_area()
        self.assertAlmostEqual(face.Area(), complement, delta=1e-6 * complement)
        bottom = normal_at(face, (0., 0., -RADIUS))
        self.assertGreater(bottom[2] * (-1 if outward else 1), 1 - 1e-9)

    def test_the_outward_complement_of_a_cap_keeps_one_pole_and_a_seam(self):
        # A clockwise loop on an outward face bounds everything but the cap.
        converter, face = self.build(cap(counterclockwise=False))
        self.assert_cap_complement(face, outward=True)
        record, = converter.sphere_chart_faces
        self.assertEqual((record["face"], record["kind"]), (0, "cap_complement"))
        self.assertEqual(converter.sphere_chart_refusals, [])

    def test_an_inward_complement_keeps_its_sense(self):
        converter, face = self.build(cap(counterclockwise=True, face_reversed=True))
        self.assert_cap_complement(face, outward=False)
        self.assertEqual([r["kind"] for r in converter.sphere_chart_faces], ["cap_complement"])

    def test_a_boundary_wider_than_the_chart_margin_is_refused_on_either_side(self):
        for counterclockwise in (True, False):
            with self.subTest(counterclockwise=counterclockwise):
                converter = a.CadQueryConverter(source := cap(half=math.radians(85.), counterclockwise=counterclockwise))
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter._face(source.entities[0], PLACEMENT)
                self.assertEqual(caught.exception.code, "geometry.face_invalid")
                refusal, = converter.sphere_chart_refusals
                self.assertIn("limit 80", refusal["reason"])

    def test_a_mirrored_placement_is_refused(self):
        mirror = a.TransformEntity(raw(0, "transform"), (-1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0), 1, False, True, False)
        converter = a.CadQueryConverter(source := cap())
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._face(source.entities[0], _Placement(mirror, 1.))
        self.assertEqual(caught.exception.code, "geometry.face_invalid")
        self.assertEqual(converter.sphere_chart_faces, [])
        self.assertEqual([r["reason"] for r in converter.sphere_chart_refusals], ["mirrored placement"])

    def test_a_cap_the_default_chart_already_builds_is_not_touched(self):
        # Around +y the cap holds neither the pole (+z) nor the seam (u = 0, the +x half plane).
        converter, face = self.build(cap(axis=(0., 1., 0.), major=(0., 0., 1.)))
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), cap_area(), delta=1e-6 * cap_area())
        self.assertEqual((converter.sphere_chart_faces, converter.sphere_chart_refusals), ([], []))


if __name__ == "__main__":
    unittest.main()
