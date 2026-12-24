"""Chart seams of bands whose holes together cover the full turn (synthetic geometry only).

No generator misses every hole of such a cylinder or cone band. The seam then crosses holes: it has one piece more
for each of them, and a crossed hole becomes part of the outer wire. It keeps clear of every source vertex and of the
turning points of every hole, and it must cross a hole exactly twice.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis import _analytic_seams as seams
from cq_acis.cadquery import _Placement, _STORED_FIT_MARGIN
from test_m4_geometry import raw
from test_periodic_chart_seams import (FaceModel, R, N, SeamChecks, cone_surface, cylinder_surface, full_rim,
                                       reversed_loops, window)

TAU = 2 * math.pi
RADIUS = 2.
# (u from, u to, z from, z to). LOW and HIGH together cover the turn. The widest gap between the vertices of both and
# the rim vertices at u = 0 is the one from the end of HIGH to its start, inside LOW alone.
LOW, HIGH = (-.2, 3.3, 1., 2.), (3., 6.3, 3., 4.)
MIDDLE = (6.3 - TAU + 3.) / 2


def straight(z):
    return RADIUS


def opening(z):
    return 4. + .75 * z


def band(holes, height=6., surface=None, radius_at=straight):
    m = FaceModel(surface or cylinder_surface(RADIUS))
    full_rim(m, 0., radius_at(0.), False)
    full_rim(m, height, radius_at(height), True)
    for hole in holes:
        window(m, radius_at, *hole)
    return m


def band_area(holes, height=6.):
    return RADIUS * (TAU * height - sum((u2 - u1) * (z2 - z1) for u1, u2, z1, z2 in holes))


def stepped_hole(m, points):
    """A hole through the points (u, z), joined by circle arcs and generators; clockwise in (u, z)."""
    vertices = [m.vertex(RADIUS * math.cos(u), RADIUS * math.sin(u), z) for u, z in points]
    uses = []
    for i, ((u0, z0), (u1, z1)) in enumerate(zip(points, points[1:] + points[:1])):
        start, end = vertices[i], vertices[(i + 1) % len(points)]
        if u0 == u1:
            line, length = m.line(start, end)
            uses.append((line, start, 0., end, length, False))
        elif u1 > u0:
            uses.append((m.circle(z0, RADIUS), start, u0, end, u1, False))
        else:
            uses.append((m.circle(z0, RADIUS), end, u1, start, u0, True))
    m.loop(uses)


def oval_hole(m, u, z, half_u, half_z, begin=-math.pi / 2, segments=128):
    """A smooth hole with one vertex: the cubic Hermite spline of an ellipse of the chart, within 1e-7."""
    def at(t):
        angle = u + half_u * math.cos(t)
        x, y, turn = RADIUS * math.cos(angle), RADIUS * math.sin(angle), -half_u * math.sin(t)
        return a.Vec3(x, y, z - half_z * math.sin(t)), a.Vec3(-y * turn, x * turn, -half_z * math.cos(t))
    step = TAU / segments
    knots = [begin + step * k for k in range(segments + 1)]
    points = [at(t) for t in knots]
    points[-1] = points[0]
    poles = [points[0][0]]
    for (p, dp), (q, dq) in zip(points, points[1:]):
        poles.extend((p + dp * (step / 3), q - dq * (step / 3)))
    poles.append(points[-1][0])
    i = m._reserve()
    m.entries[i] = a.BSplineCurveEntity(raw(i, 'intcurve-curve'), N, 3, tuple(knots),
                                        (4, *[2] * (segments - 1), 4), tuple(poles), (1.,) * len(poles), None, 0.)
    p = points[0][0]
    v = m.vertex(p.x, p.y, p.z)
    m.loop([(R(i), v, knots[0], v, knots[-1], False)])


class CrossingChecks(SeamChecks):
    def assert_crossing(self, c, model, face, area, holes, crossed, seam_length, **options):
        """The face has the area, and its boundary is the source trims in full plus the pieces of the seam."""
        from OCP.BRep import BRep_Tool
        from OCP.Geom import Geom_Line
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        self.assert_qualified_seam(c, model, face, area, holes, crossed=crossed, **options)
        record = c.periodic_seam_faces[-1]
        self.assertEqual(record['holes_on_the_seam'], crossed)
        self.assertAlmostEqual(record['source_loop_area_mm2'], area, delta=1e-5)
        pieces, trims = [], []
        explorer = TopExp_Explorer(face.wrapped, TopAbs_EDGE)
        while explorer.More():
            edge = TopoDS.Edge_s(explorer.Current())
            explorer.Next()
            (pieces if BRep_Tool.IsClosed_s(edge, face.wrapped) else trims).append(edge)
        self.assertEqual(len(pieces), 2 * (1 + crossed))
        length = 0.
        for piece in pieces:
            self.assertIsInstance(BRep_Tool.Curve_s(piece, 0., 0.), Geom_Line)
            uses = [other.Orientation() for other in pieces if other.IsSame(piece)]
            self.assertEqual(len(uses), 2)
            self.assertNotEqual(*uses)
            first, last = BRep_Tool.Range_s(piece)
            length += (last - first) / 2
        self.assertAlmostEqual(length, seam_length, delta=1e-5)
        # Every source edge keeps its own 3D curve and its whole trim.
        edges = [e for e in model.entities if isinstance(e, a.EdgeEntity)]
        curves = []
        for trim in trims:
            curve = BRep_Tool.Curve_s(trim, 0., 0.)
            first, last = BRep_Tool.Range_s(trim)
            known = next((item for item in curves if item[0] == curve), None)
            if known is None:
                curves.append([curve, last - first])
            else:
                known[1] += last - first
        self.assertEqual(sorted(round(total, 8) for _, total in curves),
                         sorted(round(e.end_parameter - e.start_parameter, 8) for e in edges))

    def convert_unhealed(self, model):
        c = a.CadQueryConverter(model, backend='occt')
        with mock.patch.object(c, '_heal_approximated_face', side_effect=lambda face, result: result):
            return c, c._face(model.entities[0], _Placement(None, 1.))


class CrossingSeamTests(CrossingChecks):
    def test_two_holes_that_cover_the_turn_in_both_face_senses(self):
        for reversed_face in (False, True):
            with self.subTest(reversed_face=reversed_face):
                m = band([LOW, HIGH])
                if reversed_face:
                    reversed_loops(m)
                model = m.model(reversed_face)
                c, face = self.convert(model)
                self.assert_crossing(c, model, face, band_area([LOW, HIGH]), 2, 1, 5.,
                                     radial_sign=-1. if reversed_face else 1.,
                                     normal_at=((0., RADIUS, 5.), (0., 1., 0.)))
                record, = c.periodic_seam_faces
                self.assertAlmostEqual(record['seam_parameter'], MIDDLE, delta=1e-9)
                self.assertEqual(record['loops_reversed_to_chart_sense'], reversed_face)

    def test_the_order_of_the_loops_does_not_matter(self):
        m = band([LOW, HIGH])
        m.loops.reverse()
        model = m.model()
        c, face = self.convert(model)
        self.assert_crossing(c, model, face, band_area([LOW, HIGH]), 2, 1, 5.,
                             normal_at=((0., RADIUS, 5.), (0., 1., 0.)))

    def test_a_cone_in_every_sense(self):
        for cos, reversed_face in ((.8, False), (.8, True), (-.8, False), (-.8, True)):
            with self.subTest(cos=cos, reversed_face=reversed_face):
                slope = .75 if cos > 0 else -.5
                sin = .6 if cos > 0 else .5 / math.hypot(1., .5)
                size = .8 if cos > 0 else 1. / math.hypot(1., .5)

                def radius_at(z):
                    return 4. + slope * z

                def strip(du, z1, z2):
                    return du * (radius_at(z1) + radius_at(z2)) / 2 * (z2 - z1) / size

                surface = replace(cone_surface(), sin_half_angle=sin, cos_half_angle=math.copysign(size, cos))
                m = band([LOW, HIGH], 5., surface, radius_at)
                if reversed_face:
                    reversed_loops(m)
                model = m.model(reversed_face)
                c, face = self.convert(model)
                area = strip(TAU, 0., 5.) - strip(3.5, 1., 2.) - strip(3.3, 3., 4.)
                sign = (1. if cos > 0 else -1.) * (-1. if reversed_face else 1.)
                self.assert_crossing(c, model, face, area, 2, 1, 4. / size, radial_sign=sign,
                                     normal_at=((0., radius_at(4.5), 4.5), (0., size, -slope * size)))
                self.assertEqual(c.periodic_seam_faces[-1]['surface'], 'cone')

    def test_the_seam_crosses_two_of_three_and_of_four_holes(self):
        third, fourth = (-.1, 3.2, 5., 6.), (4., 4.5, 5., 6.)
        for holes in ([LOW, HIGH, third], [LOW, HIGH, third, fourth]):
            with self.subTest(holes=len(holes)):
                model = band(holes, 8.).model()
                c, face = self.convert(model)
                self.assert_crossing(c, model, face, band_area(holes, 8.), len(holes), 2, 6.)

    def test_a_hole_wider_than_half_a_turn_is_crossed(self):
        holes = [(-.2, 5.3, 1., 2.), (5.1, 6.3, 3., 4.)]
        model = band(holes).model()
        c, face = self.convert(model)
        self.assert_crossing(c, model, face, band_area(holes), 2, 1, 5.)

    def test_a_smooth_hole_is_crossed_away_from_its_turning_points(self):
        # The middle of the widest gap between vertices is the left turning point of the oval, which has no vertex.
        left, right = (6.3 - TAU + 2.98) / 2, 2.98
        middle, half = (left + right) / 2, (right - left) / 2
        m = band([LOW, HIGH], 8.)
        oval_hole(m, middle, 6., half, .5, begin=0.)
        c, face = self.convert(m.model())
        record, = c.periodic_seam_faces
        self.assertAlmostEqual(record['seam_parameter'], (3.3 - .2 + TAU) / 2, delta=1e-9)
        self.assertEqual((record['holes'], record['holes_on_the_seam'], record['seam_edges']), (3, 1, 2))
        self.assertAlmostEqual(record['area_mm2'], band_area([LOW, HIGH], 8.) - RADIUS * math.pi * half * .5, delta=1e-5)
        # An oval so wide that the seam does cross it.
        m = band([LOW, HIGH], 8.)
        oval_hole(m, MIDDLE, 6., 1.45, .5, begin=0.)
        c, face = self.convert(m.model())
        record, = c.periodic_seam_faces
        self.assertEqual((record['holes'], record['holes_on_the_seam'], record['seam_edges']), (3, 2, 3))
        self.assertAlmostEqual(record['area_mm2'], band_area([LOW, HIGH], 8.) - RADIUS * math.pi * .725, delta=1e-5)

    def test_a_band_bounded_by_stored_fits_is_seamed_after_the_heal(self):
        # The seam comes to lie at u = 1.2: beside a knot of the fits (every quarter turn) any seam is refused.
        holes = [LOW, (2.4, 6.3, 3., 4.), (4., 5., 4.5, 5.5)]
        for reversed_face in (False, True):
            with self.subTest(reversed_face=reversed_face):
                m = FaceModel(cylinder_surface(RADIUS))
                for z, reverse in ((0., False), (6., True)):
                    fit = m.stored_fit_circle(z, RADIUS)
                    v, w = m.vertex(RADIUS, 0, z), m.vertex(-RADIUS, 0, z)
                    uses = [(fit, v, 0., w, math.pi, reverse), (fit, w, math.pi, v, TAU, reverse)]
                    m.loop(uses[::-1] if reverse else uses)
                for hole in holes:
                    window(m, straight, *hole)
                if reversed_face:
                    reversed_loops(m)
                model = m.model(reversed_face)
                c, face = self.convert_unhealed(model)
                self.assertTrue(c.periodic_seam_faces[-1]['after_heal'])
                self.assert_crossing(c, model, face, band_area(holes), 3, 1, 5.,
                                     radial_sign=-1. if reversed_face else 1.,
                                     normal_at=((0., RADIUS, 5.), (0., 1., 0.)),
                                     edge_limit=c.tolerance + _STORED_FIT_MARGIN * 1e-3 + 1e-9)


class CrossingRefusalTests(CrossingChecks):
    def test_a_hole_every_generator_of_the_gap_meets_four_times_is_refused(self):
        m = band([(3., 6.5, 8., 9.), (4.5, 5., 10., 11.)], 12.)
        stepped_hole(m, [(.2, 1.), (.2, 6.), (3.2, 6.), (3.2, 4.), (.3, 4.), (.3, 3.), (3.2, 3.), (3.2, 1.)])
        self.assert_refused(m.model(), 'a hole meets the seam parameter more than twice')

    def test_no_clearance_beside_the_turning_points_is_refused(self):
        def ovals():
            m = band([LOW, HIGH], 8.)
            oval_hole(m, 1.5, 6., 1., .5)
            oval_hole(m, 4.69, 6., 1., .5)
            return m.model()
        c, _ = self.convert(ovals())
        self.assertEqual(len(c.periodic_seam_faces), 1)
        # A clearance of 0.55 rad: only the turning points of the ovals, which have no vertex, close the last gaps.
        with mock.patch.object(seams, '_SEAM_CLEARANCE_FACTOR', 1.1e6):
            self.assert_refused(ovals(), 'no seam parameter clear of every source vertex and hole')

    def test_holes_that_touch_are_refused(self):
        along = band([LOW, (3., 6.3, 2., 3.)])
        self.assert_refused(along.model(), 'two boundary loops touch')
        point = band([LOW, HIGH], 6.)
        oval_hole(point, 1., 2.4, .3, .4, begin=math.pi / 2 + 1.)
        self.assert_refused(point.model(), 'two boundary loops touch')

    def test_a_face_whose_area_is_not_that_of_the_source_loops_is_refused(self):
        measure = seams._source_loop_area
        for factor in (1 - 2e-7, 1 + 2e-7, -1.):
            with self.subTest(factor=factor), \
                    mock.patch.object(seams, '_source_loop_area', side_effect=lambda *x: factor * measure(*x)):
                self.assert_refused(band([LOW, HIGH]).model(), 'area')

    def test_another_number_of_seam_pieces_or_wires_is_refused(self):
        check = seams._check_periodic_seam
        for pieces, holes, reason in ((-1, 0, 'chart seam'), (1, 0, 'chart seam'), (0, -1, 'wires'), (0, 1, 'wires')):
            def miscounted(converter, result, surface, sources, natural, count, *rest, crossed):
                return check(converter, result, surface, sources, natural, count + holes, *rest,
                             crossed=crossed + pieces)
            with self.subTest(pieces=pieces, holes=holes), \
                    mock.patch.object(seams, '_check_periodic_seam', miscounted):
                self.assert_refused(band([LOW, HIGH]).model(), reason)

    def test_every_piece_of_the_seam_must_have_the_source_precision(self):
        settle = seams._settle_seam_piece
        for left_out in (0, 1):
            calls = []

            def settle_others(*args):
                calls.append(args)
                if len(calls) - 1 != left_out:
                    settle(*args)
            with self.subTest(left_out=left_out), mock.patch.object(seams, '_settle_seam_piece', settle_others):
                self.assert_refused(band([LOW, HIGH]).model(), 'seam verification')
                self.assertEqual(len(calls), 2)

    def test_the_clearance_is_that_of_every_piece(self):
        # The vertices next to the seam lie beside its upper piece, then beside its lower one.
        for low, high in (((1., 2.), (3., 4.)), ((3., 4.), (1., 2.))):
            with self.subTest(low=low):
                c, _ = self.convert(band([(*LOW[:2], *low), (*HIGH[:2], *high)]).model())
                record, = c.periodic_seam_faces
                self.assertAlmostEqual(record['min_vertex_seam_distance_mm'],
                                       2 * RADIUS * math.sin((3. - MIDDLE) / 2), delta=1e-9)

    def test_a_mirrored_placement_is_refused(self):
        c, face, placement, loops, geometry, wires = self.periodic_inputs(band([LOW, HIGH]).model())
        with mock.patch.object(_Placement, 'orientation_sign', new=-1.):
            self.assertIsNone(seams.periodic_seam_face(c, face, loops, wires, geometry, placement))
        self.assertEqual(c.periodic_seam_faces, [])
        self.assertEqual([r['reason'] for r in c.periodic_seam_refusals], ['mirrored placement'])


class FreeGeneratorTests(CrossingChecks):
    def test_a_band_with_a_free_generator_keeps_its_seam_and_its_record(self):
        model = band([(1., 2., 2., 4.), (1.5, 3., 4.5, 5.)]).model()
        with mock.patch.object(seams, '_check_boundary_contacts', side_effect=AssertionError('checked')), \
                mock.patch.object(seams, '_source_loop_area', create=True, side_effect=AssertionError('measured')):
            c, face = self.convert(model)
        self.assert_qualified_seam(c, model, face, RADIUS * (TAU * 6 - 2. - .75), 2)
        record, = c.periodic_seam_faces
        self.assertAlmostEqual(record['seam_parameter'], (3. + TAU) / 2, delta=1e-12)
        self.assertEqual(list(record), [
            'face', 'loops', 'edges', 'method', 'after_heal', 'source_edges', 'physical_edges', 'seam_edges',
            'max_deviation_mm', 'tolerance_mm', 'min_vertex_seam_distance_mm', 'area_mm2', 'source_limits_mm',
            'surface', 'holes', 'seam_parameter', 'seam_clearance_mm', 'loops_reversed_to_chart_sense', 'uv_curves'])
        self.assertEqual((record['source_edges'], record['physical_edges'], record['seam_edges']), (10, 12, 1))


class SourceLoopAreaTests(CrossingChecks):
    """The area comes from the 3D source curves alone; it is compared with values worked out by hand."""

    def sources(self, model):
        from OCP.BRep import BRep_Tool
        _, _, _, _, geometry, wires = self.periodic_inputs(model)
        found = []
        for wire in wires:
            for edge in wire.Edges():
                first, last = BRep_Tool.Range_s(edge.wrapped)
                found.append(dict(curve=BRep_Tool.Curve_s(edge.wrapped, 0., 0.), first=first, last=last,
                                  orientation=edge.wrapped.Orientation()))
        return found, geometry.surface

    def test_a_cylinder_and_a_cone(self):
        cases = [(band([LOW, HIGH]).model(), band_area([LOW, HIGH])),
                 (band([LOW], 4., cone_surface(), opening).model(),
                  math.pi * (4. + 7.) * 5. - 3.5 * (4.75 + 5.5) / 2 * 1.25)]
        for model, area in cases:
            sources, surface = self.sources(model)
            self.assertAlmostEqual(seams._source_loop_area(sources, surface, True), area, delta=1e-10 * area)
            self.assertAlmostEqual(seams._source_loop_area(sources, surface, False), -area, delta=1e-10 * area)

    def test_a_spline_boundary(self):
        m = band([])
        oval_hole(m, 1., 3., .7, 1.5)
        sources, surface = self.sources(m.model())
        area = RADIUS * (TAU * 6. - math.pi * .7 * 1.5)
        self.assertAlmostEqual(seams._source_loop_area(sources, surface, True), area, delta=1e-6)


if __name__ == '__main__':
    unittest.main()
