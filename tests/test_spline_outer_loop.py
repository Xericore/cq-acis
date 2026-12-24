"""A B-spline face whose first source loop is a hole (synthetic geometry).

ACIS does not promise that a face lists its outer loop first. The kernel's face
builder takes the first wire as the outer one: a hole given first is turned
into an outer boundary and every other loop follows it, so the face comes out
inside out and invalid. The converter then finds the one loop that runs against
all the others and builds the face from it; the kernel's validity check proves
that it holds them.
"""
from types import SimpleNamespace
import unittest
from unittest import mock

import cq_acis as a
from cq_acis.cadquery import _Placement
from ocp_helpers import face_normal_at
from test_m4_topology import model, raw
from test_spline_knot_period import PERIOD, ring_surface, uv_box

N = a.NULL_REF
R = a.EntityRef
WIDTH, HEIGHT = 20., 30.  # mm; the patch is (WIDTH u, HEIGHT v, 0) over the unit square


def rectangle(u0, v0, u1, v1):
    """Counter-clockwise in the chart: an outer loop of a face that is not reversed."""
    return [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]


def hole(*box):
    return rectangle(*box)[::-1]


def source(loops, *, face_reversed=False, surface_reversed=False, bounded=False):
    """One planar B-spline face with straight UV polygons as loops, in the given order.

    The polygons are those of a face on the natural side of its surface. The
    face lies to the left of its coedges seen from its own normal, so a face
    that looks the other way lists every loop in the opposite direction.
    """
    saved = a.ParameterRange(0., 1.) if bounded else None
    surface = a.BSplineSurfaceEntity(
        raw(1, "spline-surface"), N, 1, 1, (0., 1.), (0., 1.), (2, 2), (2, 2), 2, 2,
        (a.Vec3(0, 0, 0), a.Vec3(WIDTH, 0, 0), a.Vec3(0, HEIGHT, 0), a.Vec3(WIDTH, HEIGHT, 0)),
        (1., 1., 1., 1.), surface_reversed, saved, saved, 0.)
    entries = [None, surface]
    starts = []
    for points in loops:
        if face_reversed != surface_reversed:
            points = points[::-1]
        first, count = len(entries), len(points)
        starts.append(first)
        entries.append(None)

        def base(i):
            return first + 1 + 5 * (i % count)

        for i, (u, v) in enumerate(points):
            point = a.Vec3(WIDTH * u, HEIGHT * v, 0)
            u, v = points[(i + 1) % count]
            end, at = a.Vec3(WIDTH * u, HEIGHT * v, 0), base(i)
            entries.extend([
                a.CoedgeEntity(raw(at, "coedge"), N, R(base(i + 1)), R(base(i - 1)), N, R(at + 1), False, R(first), N),
                a.EdgeEntity(raw(at + 1, "edge"), N, R(at + 2), 0., R(base(i + 1) + 2), 1., R(at), R(at + 4),
                             False, None),
                a.VertexEntity(raw(at + 2, "vertex"), N, R(at + 1), R(at + 3)),
                a.PointEntity(raw(at + 3, "point"), N, point),
                a.StraightCurveEntity(raw(at + 4, "straight-curve"), N, point, end - point, None)])
    for first, following in zip(starts, starts[1:] + [None]):
        entries[first] = a.LoopEntity(raw(first, "loop"), N, N if following is None else R(following), R(first + 1),
                                      R(0))
    entries[0] = a.FaceEntity(raw(0, "face"), N, N, R(starts[0]), N, N, R(1), face_reversed, False, None)
    return model(entries)


OUTER = rectangle(.1, .1, .9, .9)
HOLES = [hole(.2, .2, .3, .3), hole(.5, .2, .8, .4), hole(.2, .6, .7, .8)]
AREA = WIDTH * HEIGHT * (.64 - .01 - .06 - .10)


def convert(entities, placement=None, prepare=None):
    converter = a.CadQueryConverter(entities, backend="occt")
    if prepare is not None:
        prepare(converter)
    return converter, converter._face(converter.model.entities[0], placement or _Placement(None, 1.))


def loop_indices(entities):
    return [entity.index for entity in entities.entities if isinstance(entity, a.LoopEntity)]


def polygon_wire(surface, points):
    """A closed UV polygon on ``surface`` with 3D curves; two points make one segment that closes around the surface."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
    from OCP.BRepLib import BRepLib
    from OCP.GCE2d import GCE2d_MakeSegment
    from OCP.gp import gp_Pnt2d

    builder = BRepBuilderAPI_MakeWire()
    ends = points[1:] + points[:1] if len(points) > 2 else points[1:]
    for start, end in zip(points, ends):
        segment = GCE2d_MakeSegment(gp_Pnt2d(*start), gp_Pnt2d(*end)).Value()
        builder.Add(BRepBuilderAPI_MakeEdge(segment, surface, segment.FirstParameter(),
                                            segment.LastParameter()).Edge())
    wire = builder.Wire()
    BRepLib.BuildCurves3d_s(wire)
    return SimpleNamespace(wrapped=wire)


def convert_on_ring(loops, *, exchanged=False, fitted=False):
    """The face of UV polygons on a ring that is periodic in u, or in v when ``exchanged``."""
    surface = ring_surface()
    if exchanged:
        surface.ExchangeUV()
    entities = source([OUTER] * len(loops))  # Only its face and loop records are used.
    points = dict(zip(loop_indices(entities), loops))

    def prepare(converter):
        converter._bspline_geometry = lambda *_: surface
        converter._wire = lambda loop, placement, geometry: polygon_wire(surface, points[loop.index])
        if fitted:
            converter._approximation_tolerances[1] = 1e-6

    return convert(entities, prepare=prepare)


class SplineOuterLoopTests(unittest.TestCase):
    def assert_refused(self, build, *args, **kwargs):
        with self.assertRaises(a.CadQueryConversionError) as caught:
            build(*args, **kwargs)
        self.assertEqual(caught.exception.code, "geometry.face_invalid")

    def test_the_outer_loop_may_stand_at_any_position(self):
        for position in range(4):
            with self.subTest(position=position):
                loops = [*HOLES[:position], OUTER, *HOLES[position:]]
                converter, face = convert(source(loops, bounded=True))
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), AREA, places=9)
                self.assertEqual(len(face.Wires()), 4)
                self.assertEqual([(record["outer_loop"], record["position"]) for record in converter.reordered_loop_faces],
                                 [(loop_indices(converter.model)[position], position)] if position else [])
                # The records of the face and of its trims are there once.
                self.assertEqual(len(converter.bounded_surface_faces), 1)
                self.assertEqual((len(converter.pcurve_checks), converter.pcurve_count), (16, 16))

    def test_the_face_lies_on_the_side_of_its_source_sense(self):
        for face_reversed in (False, True):
            for surface_reversed in (False, True):
                for loops in ([OUTER, *HOLES], [*HOLES, OUTER]):
                    with self.subTest(face=face_reversed, surface=surface_reversed, hole_first=loops[0] is not OUTER):
                        _, face = convert(source(loops, face_reversed=face_reversed, surface_reversed=surface_reversed))
                        self.assertTrue(face.isValid())
                        self.assertAlmostEqual(face.Area(), AREA, places=9)
                        self.assertAlmostEqual(face_normal_at(face)[0].z, -1. if face_reversed != surface_reversed else 1.,
                                               places=12)

    def test_loops_that_run_against_the_source_sense_stay_refused(self):
        # The outer loop of a natural face must be counterclockwise: these say the material is outside it.
        self.assert_refused(convert, source([loop[::-1] for loop in (HOLES[0], OUTER)]))

    def test_a_mirroring_placement_stays_refused(self):
        mirror = a.TransformEntity(raw(0, "transform"), (-1., 0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0.), 1.,
                                   False, True, False)
        for face_reversed in (False, True):
            with self.subTest(face_reversed=face_reversed):
                self.assert_refused(convert, source([HOLES[0], OUTER], face_reversed=face_reversed),
                                    _Placement(mirror, 1.))

    def test_a_loop_that_is_not_a_hole_of_one_outer_loop_stays_refused(self):
        corner = [(.1, .1), (.9, .1), (.9, .4), (.4, .4), (.4, .9), (.1, .9)]  # An L: its box is wider than itself.
        inside = hole(.2, .2, .3, .3)
        cases = {
            "inside the box of the outer loop, outside the loop": [hole(.6, .6, .8, .8), corner],
            "one of two holes outside the loop": [inside, hole(.6, .6, .8, .8), corner],
            "outside the box": [hole(.92, .2, .98, .3), OUTER],
            "crosses the outer loop": [hole(.8, .2, .95, .4), OUTER],
            "crosses the outer loop inside its box": [hole(.3, .3, .6, .6), corner],
            "touches an outer edge": [[(.1, .5), (.3, .6), (.3, .4)], OUTER],
            "touches an outer vertex from outside": [hole(.4, .4, .6, .6), corner],
            "shares a part of an outer edge": [hole(.1, .3, .3, .5), OUTER],
            "two holes cross": [hole(.2, .2, .5, .5), hole(.4, .4, .7, .7), OUTER],
            "two holes touch in a vertex": [hole(.2, .2, .4, .4), hole(.4, .4, .6, .6), OUTER],
            "two holes share an edge": [hole(.2, .2, .4, .4), hole(.4, .2, .6, .4), OUTER],
            "a hole in a hole": [hole(.2, .2, .7, .7), hole(.3, .3, .4, .4), OUTER],
            "a hole twice": [hole(.2, .2, .7, .7), hole(.2, .2, .7, .7), OUTER],
            "an island in a hole": [hole(.2, .2, .7, .7), rectangle(.3, .3, .4, .4), OUTER],
            "two outer loops": [inside, rectangle(.1, .1, .4, .4), rectangle(.5, .5, .9, .9)],
            "only holes": [inside, hole(.5, .5, .8, .8)],
        }
        for name, loops in cases.items():
            with self.subTest(name):
                self.assert_refused(convert, source(loops))
        convert(source([inside, corner]))  # The same outer loop with a hole that is inside it.

    def test_a_refused_face_leaves_no_record_of_a_reordering(self):
        # An outer loop is found by its sense, but the hole crosses it: only the validity check refuses the face.
        converter = a.CadQueryConverter(source([hole(.8, .2, .95, .4), OUTER]), backend="occt")
        self.assert_refused(converter._face, converter.model.entities[0], _Placement(None, 1.))
        self.assertEqual(converter.reordered_loop_faces, [])

    def test_a_face_the_repair_of_fitted_faces_builds_is_not_reordered(self):
        fitted = source([HOLES[0], OUTER])
        _, repaired = convert(source([OUTER, HOLES[0]]))

        def prepare(converter):
            converter._approximation_tolerances[1] = 1e-6
            converter._heal_approximated_face = lambda face, result: repaired

        converter, face = convert(fitted, prepare=prepare)
        self.assertIs(face, repaired)
        self.assertEqual(converter.reordered_loop_faces, [])

        rims = [[(0., .5), (PERIOD, .5)], [(PERIOD, 3.5), (0., 3.5)]]
        converter, face = convert_on_ring(rims, fitted=True)
        self.assertTrue(face.isValid())
        self.assertEqual((len(converter.approximated_face_repairs), converter.reordered_loop_faces), (1, []))

    def test_edges_a_failed_repair_changed_are_not_used(self):
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Vec2d

        def spoil(face, result):
            explorer = TopExp_Explorer(result.wrapped, TopAbs_EDGE)
            while explorer.More():
                edge = TopoDS.Edge_s(explorer.Current())
                explorer.Next()
                first, last = BRep_Tool.Range_s(edge)
                BRep_Tool.CurveOnSurface_s(edge, result.wrapped, first, last).Translate(gp_Vec2d(.05, 0.))
                BRep_Builder().UpdateEdge(edge, .5)
            return result

        def prepare(converter):
            converter._approximation_tolerances[1] = 1e-6
            converter._heal_approximated_face = mock.Mock(side_effect=spoil)

        converter, face = convert(source([*HOLES, OUTER]), prepare=prepare)
        converter._heal_approximated_face.assert_called_once()
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), AREA, places=9)
        for low_high, expected in zip(uv_box(face), (.1, .9, .1, .9)):
            self.assertAlmostEqual(low_high, expected, places=9)
        self.assertTrue(all(BRep_Tool.Tolerance_s(edge.wrapped) < 1e-5 for edge in face.Edges()))
        self.assertEqual(len(converter.reordered_loop_faces), 1)

    def test_a_periodic_support_keeps_its_loops_in_one_period(self):
        outer, inner = rectangle(5., .5, 11., 3.5), hole(7., 1., 9., 2.)  # Both cross the period boundary at 8.
        _, first = convert_on_ring([outer, inner])
        converter, face = convert_on_ring([inner, outer])
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), first.Area(), places=9)
        self.assertEqual((len(converter.reordered_loop_faces), converter.knot_period_faces), (1, []))

        # The same face a whole period away is moved into the knot interval once.
        converter, face = convert_on_ring([hole(3. - PERIOD, 1., 4. - PERIOD, 2.), rectangle(2. - PERIOD, .5, 6. - PERIOD, 3.5)])
        self.assertTrue(face.isValid())
        for value, expected in zip(uv_box(face), (2., 6., .5, 3.5)):
            self.assertAlmostEqual(value, expected, places=9)
        self.assertEqual((len(converter.reordered_loop_faces), len(converter.knot_period_faces)), (1, 1))

    def test_undecided_loops_on_a_periodic_support_stay_refused(self):
        outer, inner = rectangle(5., .5, 11., 3.5), hole(6., 1., 7., 2.)
        lower, upper = [(0., .5), (PERIOD, .5)], [(PERIOD, 3.5), (0., 3.5)]
        cases = {
            "hole a whole period away": [hole(6. - PERIOD, 1., 7. - PERIOD, 2.), outer],
            "outer loop wider than a period": [inner, rectangle(1., .5, 10., 3.5)],
            "two rims and a hole": [inner, lower, upper],
        }
        for name, loops in cases.items():
            for exchanged in (False, True):
                with self.subTest(name, exchanged=exchanged):
                    if exchanged:  # The same loops with u and v exchanged; the exchange turns every loop around.
                        loops = [[(v, u) for u, v in loop][::-1] for loop in loops]
                    self.assert_refused(convert_on_ring, loops, exchanged=exchanged)


if __name__ == "__main__":
    unittest.main()
