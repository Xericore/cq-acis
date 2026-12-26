"""A sphere face whose boundary winds around the chart's pole gets a qualified chart.

Measured: a 37.5 mm sphere less a cap of half-angle 34 degrees, bounded by one loop of two half circles around the
source pole. On the default chart the loop crosses the seam and the face has no seam edge (BRepCheck: unorientable).
A face on the cap side of such a boundary is rebuilt on the same sphere with its pole axis perpendicular to the cap
and the seam on the far side (no pole, no seam); a face on the other side, larger than a hemisphere, keeps the pole
axis through the removed cap, so it carries the opposite pole and a seam. Only the parametrisation changes.

A boundary that reaches farther than 80 degrees from its mean direction, such as that of a quarter sphere between two half
circles, gets a chart whose distance to the boundary is measured.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis import _sphere_charts as charts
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


X, Y, Z = (1., 0., 0.), (0., 1., 0.), (0., 0., 1.)


def _neg(v):
    return tuple(-c for c in v)


def _dot(p, q):
    return sum(i * j for i, j in zip(p, q))


def at(longitude, latitude=0.):
    """The unit vector at a longitude from +x and a latitude towards +z, in degrees."""
    u, v = math.radians(longitude), math.radians(latitude)
    return (math.cos(u) * math.cos(v), math.sin(u) * math.cos(v), math.sin(v))


def patch(arcs, pole=Z, u=X, inward=False, flag=False, negative=False, radius=RADIUS):
    """face 0 on sphere 1 bounded by loop 2, whose edges are the circle arcs ``(start, point on the way)``; each ends where
    the next one starts. Seen from outside the ball the face lies to the left of the arcs. ``inward`` turns its normal
    to the centre, by the sense of the face or, with ``negative``, by a negative radius. ``flag`` is the chart flag."""
    corners = [_unit(start) for start, _ in arcs]
    arcs = [(p, _unit(middle), q) for p, (_, middle), q in zip(corners, arcs, corners[1:] + corners[:1])]
    if inward:  # the face lies to the left seen from its own normal
        arcs = [(q, middle, p) for p, middle, q in reversed(arcs)]
    count = len(arcs)
    edge = [3 + count + i for i in range(count)]
    vertex, curve, point = ([edge[-1] + 1 + k * count + i for i in range(count)] for k in range(3))
    coedges, edges, vertices, curves, points = [], [], [], [], []
    for i, (p, middle, q) in enumerate(arcs):
        after = (i + 1) % count
        normal = _unit(_cross(tuple(b - c for b, c in zip(middle, p)), tuple(b - c for b, c in zip(q, middle))))
        centre = tuple(_dot(normal, p) * c for c in normal)
        major = tuple(b - c for b, c in zip(p, centre))
        end = math.atan2(_dot(_cross(major, tuple(b - c for b, c in zip(q, centre))), normal),
                         _dot(major, tuple(b - c for b, c in zip(q, centre)))) % (2 * math.pi)
        coedges.append(a.CoedgeEntity(raw(3 + i, "coedge"), N, R(3 + after), R(3 + (i - 1) % count), N, R(edge[i]), False,
                                      R(2), N))
        edges.append(a.EdgeEntity(raw(edge[i], "edge"), N, R(vertex[i]), 0., R(vertex[after]), end, R(3 + i),
                                  R(curve[i]), False, "unknown"))
        vertices.append(a.VertexEntity(raw(vertex[i], "vertex"), N, R(edge[i]), R(point[i])))
        curves.append(a.EllipseCurveEntity(raw(curve[i], "ellipse-curve"), N, a.Vec3(*(radius * c for c in centre)),
                                           a.Vec3(*normal), a.Vec3(*(radius * c for c in major)), 1.0, None))
        points.append(a.PointEntity(raw(point[i], "point"), N, a.Vec3(*(radius * c for c in p))))
    return model([
        a.FaceEntity(raw(0, "face"), N, N, R(2), N, N, R(1), inward and not negative, False, None),
        a.SphereSurfaceEntity(raw(1, "sphere-surface"), N, a.Vec3(0, 0, 0), -radius if negative else radius,
                              a.Vec3(*pole), a.Vec3(*u), flag, None, None),
        a.LoopEntity(raw(2, "loop"), N, N, R(3), R(0)), *coedges, *edges, *vertices, *curves, *points])


def rest(arcs):
    """The arcs of the rest of the sphere: the same boundary the other way round."""
    corners = [start for start, _ in arcs]
    return [(corners[(i + 1) % len(arcs)], arcs[i][1]) for i in reversed(range(len(arcs)))]


def lune(opening):
    """Two half circles from pole +z to -z and back, ``opening`` degrees apart, around +x. Area: opening / 360 of the
    sphere."""
    return [(Z, at(-opening / 2)), (_neg(Z), at(opening / 2))]


def lune_area(opening, radius=RADIUS):
    return 2 * math.radians(opening) * radius ** 2


def ball_seam(latitude=40.):
    """The seam of a tennis ball: a face along the half equator through +x, the rest along the half meridian through -x.
    At 45 degrees both are the same; below that the face is the smaller one, and the mean direction is +x."""
    c, s = math.cos(math.radians(latitude)), math.sin(math.radians(latitude))
    return [((0, c, s), (c, 0, s)), ((0, -c, s), (-s, -c, 0)), ((0, -c, -s), (c, 0, -s)), ((0, c, -s), (-s, c, 0))]


def ball_seam_area(latitude=40.):
    # Half a zone between two latitudes, and two half caps.
    c, s = math.cos(math.radians(latitude)), math.sin(math.radians(latitude))
    return 2 * math.pi * RADIUS ** 2 * (1 + s - c)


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

    def assert_patch(self, face, area, count, inside, outward=True, tolerance=1e-7):
        """One valid wire of ``count`` edges without pole or seam, of that area, that holds ``inside`` with that side."""
        from OCP.BRep import BRep_Tool
        from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
        from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
        from OCP.TopAbs import TopAbs_IN, TopAbs_OUT
        from OCP.gp import gp_Pnt, gp_Pnt2d
        self.assertTrue(face.isValid())
        self.assertEqual(len(face.Wires()), 1)
        edges = [e for e in all_edges(face) if not BRep_Tool.Degenerated_s(e)]
        self.assertEqual(len(edges), count)
        self.assertFalse(any(BRep_Tool.IsClosed_s(e, face.wrapped) for e in edges))
        self.assertAlmostEqual(face.Area(), area, delta=tolerance * area)
        for direction, state in ((inside, TopAbs_IN), (_neg(inside), TopAbs_OUT)):
            point = gp_Pnt(*(RADIUS * c for c in direction))
            nearest = GeomAPI_ProjectPointOnSurf(point, BRep_Tool.Surface_s(face.wrapped))
            point = gp_Pnt2d(*nearest.LowerDistanceParameters())
            self.assertEqual(BRepTopAdaptor_FClass2d(face.wrapped, 1e-9).Perform(point), state)
        self.assertGreater(_dot(normal_at(face, tuple(RADIUS * c for c in inside)), inside) * (1 if outward else -1),
                           1 - 1e-9)

    def assert_refused(self, source, reason):
        converter = a.CadQueryConverter(source)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._face(source.entities[0], PLACEMENT)
        self.assertEqual(caught.exception.code, "geometry.face_invalid")
        self.assertEqual(converter.sphere_chart_faces, [])
        refusal, = converter.sphere_chart_refusals
        self.assertIn(reason, refusal["reason"])
        return refusal["reason"]

    def test_a_quarter_sphere_between_two_half_circles_gets_a_measured_chart(self):
        for inward in (False, True):
            for negative in ((False, True) if inward else (False,)):
                with self.subTest(inward=inward, negative=negative):
                    converter, face = self.build(patch(lune(90), pole=X, u=Y, inward=inward, negative=negative))
                    self.assert_patch(face, lune_area(90), 2, X, outward=not inward)
                    record, = converter.sphere_chart_faces
                    self.assertEqual((record["face"], record["kind"], record["edges"]), (0, "patch", [5, 6]))
                    self.assertAlmostEqual(record["boundary_half_angle_deg"], 90., delta=1e-6)
                    self.assertAlmostEqual(record["loop_area_mm2"], lune_area(90), delta=1e-9 * lune_area(90))
                    # 45 degrees are free; the bound holds between the samples as well, so it is a little lower.
                    self.assertTrue(44. < record["clearance_deg"] <= 45. + 1e-9, record["clearance_deg"])
                    self.assertEqual(converter.sphere_chart_refusals, [])

    def test_a_quarter_sphere_is_the_same_face_wherever_the_source_pole_lies(self):
        side = at(45)
        poles = {"corner": (Z, X), "corner, seam outside": (Z, _neg(X)), "corner, seam on an edge": (Z, side),
                 "inside": (X, Y), "inside off the middle": (at(20, 30), _unit(_cross(at(20, 30), Z))),
                 "outside": (_neg(X), Y), "outside, beside": (Y, X)}
        for name, (pole, u) in poles.items():
            for inward in (False, True):
                with self.subTest(pole=name, inward=inward):
                    _, face = self.build(patch(lune(90), pole=pole, u=u, inward=inward))
                    self.assert_patch(face, lune_area(90), 2, X, outward=not inward)

    def test_a_source_pole_inside_an_edge_is_refused_before_this_fallback(self):
        converter = a.CadQueryConverter(source := patch(lune(90), pole=at(45), u=Z))
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._face(source.entities[0], PLACEMENT)
        self.assertEqual(caught.exception.code, "geometry.pcurve_connection")
        self.assertEqual((converter.sphere_chart_faces, converter.sphere_chart_refusals), ([], []))

    def test_other_openings_are_built_while_a_chart_keeps_ten_degrees(self):
        for opening in (10, 60, 120, 155):
            with self.subTest(opening=opening):
                converter, face = self.build(patch(lune(opening), pole=X, u=Y))
                self.assert_patch(face, lune_area(opening), 2, X)
                record, = converter.sphere_chart_faces
                self.assertGreaterEqual(record["clearance_deg"], 10.)
        for opening in (161, 170, 190, 270):  # 9.5 and 5 degrees are left; from 180 on the face has to carry a pole
            for pole, u in ((X, Y), (_neg(X), Y)) if opening > 180 else ((X, Y), (at(75), Z)):
                with self.subTest(opening=opening, pole=pole):
                    self.assert_refused(patch(lune(opening), pole=pole, u=u), "10 degrees off the boundary")

    def test_the_clearance_holds_between_the_samples(self):
        # With one piece per edge the only samples are the corners, 90 degrees from a seam that crosses both edges.
        source = patch(lune(170), pole=X, u=Y)
        with mock.patch.object(charts, "_PIECES_PER_EDGE", 4):
            self.assert_refused(source, "10 degrees off the boundary")
        points = [a.Vec3(*Z), a.Vec3(*_neg(Z))]
        bound = charts._clearance(points, [math.pi, math.pi], a.Vec3(*Y), a.Vec3(*X))
        self.assertLessEqual(bound, 1e-12)  # each point is 90 degrees off, but half a turn lies between them

    def test_a_coarse_model_tolerance_widens_the_area_bound(self):
        # The UV curves follow the source curves only within the tolerance of the model, so the area differs by more than
        # the accuracy of the integral.
        source = patch(lune(90), pole=X, u=Y)
        source = replace(source, metadata=replace(source.metadata, resabs=1e-2))
        converter, face = self.build(source)
        self.assert_patch(face, lune_area(90), 2, X, tolerance=1e-3)
        record, = converter.sphere_chart_faces
        self.assertGreater(abs(record["area_mm2"] - record["loop_area_mm2"]), 1e-8 * record["loop_area_mm2"])

    def test_three_and_more_edges_are_built(self):
        triangle = [(Z, at(-45, 50)), (at(-45), at(-45, -50)), (_neg(Z), at(45))]
        # A strip that reaches 100 degrees from its middle: two rims 25 degrees off a great circle, and two ends.
        strip = [(at(-100, -25), at(0, -25)), (at(100, -25), at(100, 0)), (at(100, 25), at(0, 25)),
                 (at(-100, 25), at(-100, 0))]
        strip_area = math.radians(200) * 2 * math.sin(math.radians(25)) * RADIUS ** 2
        for name, arcs, area in (("three", triangle, lune_area(90)), ("four", strip, strip_area)):
            for inward in (False, True):
                with self.subTest(edges=name, inward=inward):
                    converter, face = self.build(patch(arcs, pole=X, u=Y, inward=inward))
                    self.assert_patch(face, area, len(arcs), X, outward=not inward)
                    self.assertEqual([r["kind"] for r in converter.sphere_chart_faces], ["patch"])

    def test_an_octant_stays_within_the_margin(self):
        octant = [(X, at(45)), (Y, at(90, 45)), (Z, at(0, 45))]
        middle = _unit((1., 1., 1.))
        converter, face = self.build(patch(octant, pole=middle, u=_unit((1., -1., 0.))))
        self.assert_patch(face, math.pi / 2 * RADIUS ** 2, 3, middle)
        record, = converter.sphere_chart_faces
        self.assertEqual(record["kind"], "cap")
        self.assertNotIn("clearance_deg", record)

    def test_both_sides_of_a_boundary_that_halves_the_sphere(self):
        # Neither the size nor, at 45 degrees, the area tells the two sides apart.
        for latitude in (40., 44.9999):
            part, sphere = ball_seam_area(latitude), 4 * math.pi * RADIUS ** 2
            for inward in (False, True):
                for arcs, area, inside, pole in ((ball_seam(latitude), part, X, X),
                                                 (rest(ball_seam(latitude)), sphere - part, _neg(X), _neg(X))):
                    with self.subTest(latitude=latitude, inside=inside, inward=inward):
                        converter, face = self.build(patch(arcs, pole=pole, u=Y, inward=inward))
                        self.assert_patch(face, area, 4, inside, outward=not inward)
                        self.assertEqual([r["kind"] for r in converter.sphere_chart_faces], ["patch"])

    def test_the_chart_flag_has_no_part_in_the_side(self):
        # The flag turns a parameter of the saved chart only, so the face is the one without it.
        ring = [(at(0, 55), at(90, 55)), (at(180, 55), at(270, 55))]
        size = 2 * math.pi * RADIUS ** 2 * (1 - math.sin(math.radians(55)))
        cases = {"cap": (ring, size, Z, X), "patch": (lune(90), lune_area(90), X, Y)}
        for name, (arcs, area, inside, u) in cases.items():
            for inward in (False, True):
                with self.subTest(kind=name, inward=inward):
                    converter, face = self.build(patch(arcs, pole=inside, u=u, inward=inward, flag=True))
                    self.assert_patch(face, area, 2, inside, outward=not inward)
                    self.assertEqual([r["kind"] for r in converter.sphere_chart_faces], [name])
        for inward in (False, True):
            with self.subTest(kind="cap_complement", inward=inward):
                converter, face = self.build(patch(rest(ring), inward=inward, flag=True))
                self.assertAlmostEqual(face.Area(), 4 * math.pi * RADIUS ** 2 - size, delta=1e-6 * size)
                bottom = normal_at(face, (0., 0., -RADIUS))
                self.assertGreater(bottom[2] * (1 if inward else -1), 1 - 1e-9)
                self.assertEqual([r["kind"] for r in converter.sphere_chart_faces], ["cap_complement"])

    def test_a_boundary_that_runs_round_twice_is_refused(self):
        corners = [at(144 * k, 4) for k in range(5)]  # a five-pointed star around +z
        star = [(p, _unit(tuple(b + c for b, c in zip(p, q)))) for p, q in zip(corners, corners[1:] + corners[:1])]
        self.assert_refused(patch(star), "runs 2 times around its mean direction")

    def test_a_boundary_through_its_mean_direction_is_refused(self):
        # Down the half circle through +x and back in an S that crosses it there.
        loop = [(Z, X), (_neg(Z), at(-30, -45)), (X, at(30, 45))]
        self.assert_refused(patch(loop, pole=Y, u=X), "runs through its mean direction")

    def test_a_mean_direction_beside_the_boundary_is_refused(self):
        # Most of a narrow zone around +z: the mean direction of its boundary lies in the hollow.
        zone = [(at(-150, 2), at(0, 2)), (at(150, 2), at(150, 6)), (at(150, 10), at(0, 10)), (at(-150, 10), at(-150, 6))]
        self.assert_refused(patch(zone, pole=at(0, 6), u=Y), "runs 0 times around its mean direction")

    def test_a_touching_boundary_that_leaves_its_mean_direction_outside_is_refused(self):
        # The second side of the quarter sphere comes over to the middle of the first one.
        touch = at(-45)
        loop = [(Z, touch), (_neg(Z), at(20, -45)), (touch, at(20, 45))]
        self.assert_refused(patch(loop, pole=at(-10, 45), u=at(80)), "runs 0 times around its mean direction")

    def test_the_turns_of_a_boundary_are_counted_or_refused(self):
        def ring(count, turns, polar):
            points = [a.Vec3(*at(360 * turns * k / count, 90 - polar)) for k in range(count)]
            return points, [2 * math.pi * abs(turns) * math.sin(math.radians(polar)) / count] * count
        axis = a.Vec3(*Z)
        for turns in (1, -1, 2):
            self.assertEqual(charts._turns(*ring(90, turns, 85), axis), turns)
        for name, points, lengths in (("far apart", *ring(3, 1, 85)), ("close to the axis", *ring(8, 1, .1)[:1],
                                                                       [.01] * 8),
                                      ("close to the opposite point", *ring(8, 1, 179.9)[:1], [.01] * 8)):
            with self.subTest(name), self.assertRaisesRegex(charts._Refused, "runs through its mean direction"):
                charts._turns(points, lengths, axis)

    def spans(self, source):
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        converter = a.CadQueryConverter(source)
        edges = [converter._edge(c, PLACEMENT).wrapped for c in source.entities if isinstance(c, a.CoedgeEntity)]
        return [(c, c.FirstParameter(), c.LastParameter()) for c in map(BRepAdaptor_Curve, edges)]

    def test_the_enclosed_area_converges_or_is_refused_near_the_axis(self):
        spans, zero = self.spans(patch(lune(90))), a.Vec3(0, 0, 0)
        for longitude in (0, 40, 44.999, 46, 90, 120):  # any axis gives the area to the left, also one outside the face
            with self.subTest(longitude=longitude):
                area = charts._enclosed_area(spans, zero, a.Vec3(*at(longitude)), RADIUS)
                self.assertAlmostEqual(area, lune_area(90), delta=1e-8 * lune_area(90))
        with self.assertRaisesRegex(charts._Refused, "does not converge"):
            charts._enclosed_area(spans, zero, a.Vec3(*at(135.001)), RADIUS)

    def test_another_face_on_the_same_boundary_is_not_accepted(self):
        half = 2 * math.pi * RADIUS ** 2
        source, other = (patch(arcs, pole=pole, u=Y) for arcs, pole in ((ball_seam(44.9999), X),
                                                                       (rest(ball_seam(44.9999)), _neg(X))))
        spans, zero = self.spans(source), a.Vec3(0, 0, 0)

        def check(face, inward=False, expected=half):
            return charts._check_patch(face, spans, zero, RADIUS, inward, expected, 1e-5 * half)
        converter, right = self.build(source)
        self.assertAlmostEqual(check(right), half, delta=1e-5 * half)
        complement = self.build(other)[1]
        cases = {"the other side": (complement, "to the left of its source edges"),
                 "the other side, turned": (converter._reverse_face(complement), "to the left of its source edges"),
                 "the right side, turned": (converter._reverse_face(right), "looks to the other side")}
        for name, (face, reason) in cases.items():
            with self.subTest(name), self.assertRaisesRegex(charts._Refused, reason):
                check(face)
        with self.assertRaisesRegex(charts._Refused, "is not that of the source loop"):
            check(right, expected=half * 1.001)

    def test_a_proof_that_fails_keeps_the_first_refusal(self):
        cases = {"_turns": (lambda *_: -1, "10 degrees off the boundary"),
                 "_enclosed_area": (lambda *_: 1., "is not that of the source loop")}
        for name, (wrong, reason) in cases.items():
            with self.subTest(name), mock.patch.object(charts, name, wrong):
                self.assert_refused(patch(lune(90), pole=X, u=Y), reason)
        # The other half of a tennis ball has a chart of its own: only the proof of the built face is left.
        with mock.patch.object(charts, "_turns", lambda *_: -1):
            self.assert_refused(patch(ball_seam(), pole=X, u=Y), "")

    def test_running_out_of_memory_is_no_refusal(self):
        for source in (patch(lune(90), pole=X, u=Y), cap()):
            converter = a.CadQueryConverter(source)
            with mock.patch.object(converter, "_inline_curve", side_effect=MemoryError), self.assertRaises(MemoryError):
                charts.sphere_face_on_qualified_chart(converter, source.entities[0], source.entities[1],
                                                      (source.entities[2],), PLACEMENT, None)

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
