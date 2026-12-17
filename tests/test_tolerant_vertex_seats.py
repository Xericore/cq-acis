"""Analytic edges ending at a tolerant vertex that saves its own tolerance.

A tolerant vertex of the ASM 22300 profile saves the scalars (-1, -1, tol): its incident edges may end anywhere within
``tol`` of its saved point. The measured case: four such vertices (tol 5.86e-5 mm, resabs 1e-6 mm), twelve ordinary
straight edges whose saved ends lie 4.86e-5 mm on either side of the saved points, so no two incident curve ends
meet within the model resolution. Each end is accepted and seated on the saved point only within that vertex's own
tolerance; edge tolerances never enter, and every other profile keeps the model resolution.
"""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from ocp_helpers import edge_length
from test_m4_topology import model, raw

N = a.NULL_REF
R = a.EntityRef
GAP = 4.8554195e-05
OWN = 5.8554195e-05
PLACEMENT = _Placement(None, 1.0)
VERSION = 22300  # the profile whose vertices save (-1, -1, tol); its records carry no trailing extension field


def tolerant_end(gap=GAP, scalars=(-1., -1., OWN), flag=0):
    """coedge 0 -> edge 1 on line 2 (origin 0, +x, saved 0..10) from vertex 3 at the origin to tolerant vertex 4,
    whose saved point 6 lies ``gap`` off the line's end (perpendicular, as measured)."""
    return model([
        a.CoedgeEntity(raw(0, "coedge"), N, R(0), R(0), N, R(1), False, N, N),
        a.EdgeEntity(raw(1, "edge"), N, R(3), 0.0, R(4), 10.0, R(0), R(2), False, "unknown"),
        a.StraightCurveEntity(raw(2, "straight-curve"), N, a.Vec3(0, 0, 0), a.Vec3(1, 0, 0), None),
        a.VertexEntity(raw(3, "vertex"), N, R(1), R(5)),
        raw(4, "tvertex-vertex", (N, R(1), flag, R(6), *scalars)),
        a.PointEntity(raw(5, "point"), N, a.Vec3(0, 0, 0)),
        a.PointEntity(raw(6, "point"), N, a.Vec3(10, gap, 0)),
    ], VERSION)


def tolerant_triangle(gap=GAP, scalars=(-1., -1., OWN)):
    """loop 0 of lines A->B, B->C, C->A. A is a tolerant vertex at the origin; the saved line A->B starts at
    (0, gap, 0) and C->A ends at (-gap, 0, 0), so the two curve ends at A are sqrt(2) * gap apart."""
    return model([
        a.LoopEntity(raw(0, "loop"), N, N, R(1), N),
        a.CoedgeEntity(raw(1, "coedge"), N, R(2), R(3), N, R(4), False, R(0), N),
        a.CoedgeEntity(raw(2, "coedge"), N, R(3), R(1), N, R(5), False, R(0), N),
        a.CoedgeEntity(raw(3, "coedge"), N, R(1), R(2), N, R(6), False, R(0), N),
        a.EdgeEntity(raw(4, "edge"), N, R(7), 0.0, R(8), 1.0, R(1), R(10), False, "unknown"),
        a.EdgeEntity(raw(5, "edge"), N, R(8), 0.0, R(9), 1.0, R(2), R(11), False, "unknown"),
        a.EdgeEntity(raw(6, "edge"), N, R(9), 0.0, R(7), 1.0, R(3), R(12), False, "unknown"),
        raw(7, "tvertex-vertex", (N, R(4), 0, R(13), *scalars)),
        a.VertexEntity(raw(8, "vertex"), N, R(4), R(14)),
        a.VertexEntity(raw(9, "vertex"), N, R(5), R(15)),
        a.StraightCurveEntity(raw(10, "straight-curve"), N, a.Vec3(0, gap, 0), a.Vec3(10, -gap, 0), None),
        a.StraightCurveEntity(raw(11, "straight-curve"), N, a.Vec3(10, 0, 0), a.Vec3(-10, 10, 0), None),
        a.StraightCurveEntity(raw(12, "straight-curve"), N, a.Vec3(0, 10, 0), a.Vec3(-gap, -10, 0), None),
        a.PointEntity(raw(13, "point"), N, a.Vec3(0, 0, 0)),
        a.PointEntity(raw(14, "point"), N, a.Vec3(10, 0, 0)),
        a.PointEntity(raw(15, "point"), N, a.Vec3(0, 10, 0)),
    ], VERSION)


def tolerant_arc(miss_rad, scalars=(-1., -1., OWN)):
    """loop 0 of two half circles (radius 10 about z) between tolerant vertex 6 (+x) and vertex 7 (-x); edge 3
    starts ``miss_rad`` late, so its arc misses vertex 6 by about 10 * miss_rad."""
    return model([
        a.LoopEntity(raw(0, "loop"), N, N, R(1), N),
        a.CoedgeEntity(raw(1, "coedge"), N, R(2), R(2), N, R(3), False, R(0), N),
        a.CoedgeEntity(raw(2, "coedge"), N, R(1), R(1), N, R(4), False, R(0), N),
        a.EdgeEntity(raw(3, "edge"), N, R(6), miss_rad, R(7), math.pi, R(1), R(5), False, "unknown"),
        a.EdgeEntity(raw(4, "edge"), N, R(7), math.pi, R(6), 2 * math.pi, R(2), R(5), False, "unknown"),
        a.EllipseCurveEntity(raw(5, "ellipse-curve"), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), a.Vec3(10, 0, 0), 1.0,
                             None),
        raw(6, "tvertex-vertex", (N, R(3), 0, R(8), *scalars)),
        a.VertexEntity(raw(7, "vertex"), N, R(3), R(9)),
        a.PointEntity(raw(8, "point"), N, a.Vec3(10, 0, 0)),
        a.PointEntity(raw(9, "point"), N, a.Vec3(-10, 0, 0)),
    ], VERSION)


def tolerant_tedge(gap):
    """A TEDGE (saved edge tolerance 1.0) on the unit-radius circle, ending at two tolerant vertices of the
    (-1, -1, OWN) profile; the start vertex's saved point is moved ``gap`` off the curve."""
    curve = a.EllipseCurveEntity(raw(0, "ellipse-curve"), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), a.Vec3(2, 0, 0),
                                 1., None)
    first, last = 0., math.pi / 2
    start, end = curve.evaluate(first), curve.evaluate(last)
    return model([
        curve,
        raw(1, "tedge-edge", (N, R(2), first, R(4), last, R(6), R(0), b"\x0b", "tangent", 1.0, 22300)),
        raw(2, "tvertex-vertex", (N, R(1), 0, R(3), -1., -1., OWN)),
        a.PointEntity(raw(3, "point"), N, a.Vec3(start.x, start.y + gap, start.z)),
        raw(4, "tvertex-vertex", (N, R(1), 0, R(5), -1., -1., OWN)),
        a.PointEntity(raw(5, "point"), N, end),
        raw(6, "tcoedge-coedge", (N, R(6), R(6), N, R(1), b"\x0b", R(7), 0, N, first, last, N, 0, "null_curve", 0)),
        a.LoopEntity(raw(7, "loop"), N, N, R(6), N),
    ], VERSION)


def corner(shape, point):
    vertices = [v for v in shape.Vertices() if (a.Vec3(*v.Center().toTuple()) - point).magnitude < 1e-3]
    assert len(vertices) == 1, vertices
    return vertices[0]


class OwnToleranceSeatTests(unittest.TestCase):
    def edge(self, source):
        converter = a.CadQueryConverter(source, backend='occt')
        return converter, converter._edge(source.entities[0], PLACEMENT)

    def test_a_line_end_within_its_vertex_own_tolerance_is_seated_on_the_saved_point(self):
        from OCP.BRep import BRep_Tool
        for flag in (0, 1):  # both flags occur with this scalar profile
            with self.subTest(flag=flag):
                converter, shape = self.edge(tolerant_end(flag=flag))
                saved = a.Vec3(10, GAP, 0)
                vertex = corner(shape, saved)
                self.assertEqual(vertex.Center().toTuple(), (10.0, GAP, 0.0))
                tolerance = BRep_Tool.Tolerance_s(vertex.wrapped)
                self.assertGreaterEqual(tolerance, GAP)
                self.assertLessEqual(tolerance, OWN)
                seat, = converter.edge_vertex_seats
                self.assertEqual((seat["edge"], seat["vertex"]), (1, 4))
                self.assertAlmostEqual(seat["gap_mm"], GAP, delta=1e-15)
                self.assertEqual(seat["bound_mm"], OWN)
                self.assertEqual(seat["point_mm"], [10.0, GAP, 0.0])
                self.assertLessEqual(seat["gap_mm"], seat["tolerance_mm"])
                self.assertLessEqual(seat["tolerance_mm"], seat["bound_mm"])
                boundary, = converter.tolerant_boundaries
                self.assertEqual(boundary["vertex_bounds_mm"], {4: OWN})
                self.assertAlmostEqual(boundary["max_endpoint_deviation_mm"], GAP, delta=1e-15)
                # The saved line itself is unchanged: it still runs from the origin along +x for 10 mm.
                self.assertAlmostEqual(edge_length(shape), 10.0, places=12)

    def test_lines_meeting_at_the_vertex_from_both_sides_close_their_loop(self):
        source = tolerant_triangle()
        converter = a.CadQueryConverter(source)
        wire = converter._wire(source.entities[0], PLACEMENT)
        self.assertTrue(wire.IsClosed() and wire.isValid())
        self.assertEqual(sorted((s["edge"], s["vertex"]) for s in converter.edge_vertex_seats), [(4, 7), (6, 7)])
        self.assertEqual(corner(wire, a.Vec3(0, 0, 0)).Center().toTuple(), (0.0, 0.0, 0.0))

    def test_an_arc_end_within_its_vertex_own_tolerance_closes_its_loop(self):
        source = tolerant_arc(4e-6)  # 4e-5 mm off the tolerant vertex
        converter = a.CadQueryConverter(source)
        wire = converter._wire(source.entities[0], PLACEMENT)
        self.assertTrue(wire.IsClosed() and wire.isValid())
        self.assertEqual([(s["edge"], s["vertex"]) for s in converter.edge_vertex_seats], [(3, 6)])

    def test_a_gap_beyond_the_vertex_own_tolerance_is_refused(self):
        for gap in (OWN * (1 + 1e-6), 2 * OWN):
            with self.subTest(gap=gap):
                converter = a.CadQueryConverter(tolerant_end(gap=gap))
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter._edge(converter.model.entities[0], PLACEMENT)
                self.assertEqual(caught.exception.code, "geometry.tolerant_endpoint_mismatch")
                self.assertEqual(converter.edge_vertex_seats, [])

    def test_other_saved_scalar_profiles_keep_the_model_resolution(self):
        for scalars, code in (((-1., 1e-5, OWN), "geometry.tolerant_endpoint_mismatch"),
                              ((0., -1., OWN), "geometry.tolerant_endpoint_mismatch"),
                              # the decoder refuses non-finite scalars before any bound is read
                              ((-1., -1., math.nan), "geometry.tolerant_topology_unsupported"),
                              ((-1., -1., math.inf), "geometry.tolerant_topology_unsupported")):
            with self.subTest(scalars=scalars):
                converter = a.CadQueryConverter(tolerant_end(scalars=scalars))
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter._edge(converter.model.entities[0], PLACEMENT)
                self.assertEqual(caught.exception.code, code)
                self.assertEqual(converter.edge_vertex_seats, [])

    def test_a_tolerance_within_the_model_resolution_keeps_the_resolution_seat(self):
        converter, shape = self.edge(tolerant_end(gap=4e-7, scalars=(-1., -1., 5e-7)))
        seat, = converter.edge_vertex_seats
        self.assertNotIn("bound_mm", seat)  # the existing resolution seat, unchanged
        self.assertLessEqual(seat["tolerance_mm"], converter.tolerance)
        boundary, = converter.tolerant_boundaries
        self.assertNotIn("vertex_bounds_mm", boundary)

    def test_a_tedge_never_takes_its_vertex_or_edge_tolerance(self):
        # Gap 4.86e-5 mm: inside the vertices' own tolerance and far inside the TEDGE's saved 1.0; still refused
        # (the tolerant coedge's layout is refused before any bound is read).
        source = tolerant_tedge(GAP)
        converter = a.CadQueryConverter(source)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            coedge, = converter._coedges(source.entities[7])
            converter._edge(coedge, PLACEMENT)
        self.assertIn(caught.exception.code, ("geometry.tolerant_endpoint_mismatch",
                                              "geometry.tolerant_topology_unsupported"))
        self.assertFalse(any("bound_mm" in s for s in converter.edge_vertex_seats))


if __name__ == "__main__":
    unittest.main()
