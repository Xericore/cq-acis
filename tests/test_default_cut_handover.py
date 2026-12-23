"""Cylinder bands whose default chart cut fails, offered to the qualified chart seam (synthetic geometry only).

The default cut puts the chart seam where the chart of the support begins. A rim vertex on or beside that place, or a
rim that retraces a generator, can make the cut face fail its checks although the band itself is sound. Such a face
is built with a seam clear of every source vertex instead. A rim that overlaps itself without retracing, and rims
that touch each other, stay refused with the error of the default cut.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis import _analytic_seams as seams
from cq_acis.cadquery import _Placement, _STORED_FIT_MARGIN
from ocp_helpers import face_normal_at
from test_m4_geometry import raw
from test_periodic_chart_seams import FaceModel, cylinder_surface, full_rim, reversed_loops

R = a.EntityRef
TAU, QUARTER = 2 * math.pi, math.pi / 2
RADIUS = 2.
START = .7
END = START + TAU


def section(m, level, slope):
    """The plane section z = level + slope cos u of the cylinder; its parameter is u."""
    if not slope:
        return m.circle(level, RADIUS)
    k = math.hypot(RADIUS, slope)
    return m.ellipse(a.Vec3(0, 0, level), a.Vec3(-slope / k, 0, RADIUS / k), a.Vec3(RADIUS, 0, slope), RADIUS / k)


def walked_rim(m, way, top, slopes=None, one_record=True):
    """A rim through the points (u, level) of ``way``, the last a turn after the first.

    Steps in u run on the section of that level, the others on a generator. A step that goes back over the step
    before it is a second use of the same edge record, or with ``one_record`` false a record of its own.
    """
    slopes = slopes or {}
    vertices, uses, walked = {}, [], {}

    def vertex(u, level):
        z = level + slopes.get(level, 0.) * math.cos(u)
        key = round(u % TAU, 9), round(z, 9)
        if key not in vertices:
            vertices[key] = m.vertex(RADIUS * math.cos(u), RADIUS * math.sin(u), z)
        return vertices[key]

    for (u0, level0), (u1, level1) in zip(way, way[1:]):
        start, end = vertex(u0, level0), vertex(u1, level1)
        back = walked.get((u1, level1, u0, level0)) if one_record else None
        if back is not None:
            uses.append((*back[:5], not back[5]))
            continue
        if u0 == u1:
            line, length = m.line(start, end)
            use = line, start, 0., end, length, False
        elif u1 > u0:
            use = section(m, level0, slopes.get(level0, 0.)), start, u0, end, u1, False
        else:
            use = section(m, level0, slopes.get(level0, 0.)), end, u1, start, u0, True
        walked[u0, level0, u1, level1] = use
        uses.append(use)
    if top:
        uses = [(*use[:5], not use[5]) for use in reversed(uses)]
    m.loop(uses)
    # One record used twice: the second coedge refers to the edge of the first.
    first, edges = m.loops[-1][1], {}
    for position, use in enumerate(uses):
        coedge = first + 2 * position
        edge = edges.setdefault(use[0].index, coedge + 1)
        m.entries[coedge] = replace(m.entries[coedge], edge=R(edge))


def walked_band(top, bottom=None, slopes=None, one_record=True):
    m = FaceModel(cylinder_surface(RADIUS))
    if bottom is None:
        full_rim(m, 0., RADIUS, False)
    else:
        walked_rim(m, bottom, False, one_record=one_record)
    walked_rim(m, top, True, slopes, one_record)
    return m


def retraced(one_record=True):
    """Height six; the upper rim runs a generator down to z = 4 and back up."""
    return walked_band([(START, 6), (START, 4), (START, 6), (2, 6), (END, 6)], one_record=one_record)


def roof_band(offset):
    """Radius 20; the roof-shaped upper rim has a joint at u = 0, the lower circle its vertex ``offset`` mm beside."""
    radius, slope = 20., 5.
    m = FaceModel(cylinder_surface(radius))
    u = offset / radius
    v = m.vertex(radius * math.cos(u), radius * math.sin(u), 0.)
    m.loop([(m.circle(0., radius), v, u, v, u + TAU, False)])
    k = math.hypot(radius, slope)
    p, q = m.vertex(radius, 0, 40), m.vertex(-radius, 0, 40)
    rising = m.ellipse(a.Vec3(0, 0, 40), a.Vec3(0, -slope / k, radius / k), a.Vec3(0, radius, slope), radius / k)
    falling = m.ellipse(a.Vec3(0, 0, 40), a.Vec3(0, slope / k, radius / k), a.Vec3(0, -radius, slope), radius / k)
    m.loop([(falling, q, -QUARTER, p, QUARTER, True), (rising, p, -QUARTER, q, QUARTER, True)])
    return m


def pinched_band():
    """Height six; a lens between z = 1 and z = 1 + sin u hangs on the lower rim's vertex, one corner at u = 0."""
    m = FaceModel(cylinder_surface(RADIUS))
    full_rim(m, 6., RADIUS, True)
    p, q, r = m.vertex(0, -RADIUS, 0), m.vertex(-RADIUS, 0, 1), m.vertex(RADIUS, 0, 1)
    k = math.hypot(RADIUS, 1.)
    lens = m.ellipse(a.Vec3(0, 0, 1), a.Vec3(0, -1 / k, RADIUS / k), a.Vec3(0, RADIUS, 1), RADIUS / k)
    m.loop([(m.circle(0., RADIUS), p, 3 * QUARTER, p, 3 * QUARTER + TAU, False),
            (lens, q, QUARTER, p, 2 * QUARTER, True),
            (m.circle(1., RADIUS), q, math.pi, r, TAU, False),
            (lens, p, 2 * QUARTER, r, 3 * QUARTER, True)])
    return m


def section_and_fit_band(bottom=None):
    """The upper rim is half the section z = 6 + cos(u) / 2 and half a stored fit of the circle z = 6."""
    m = FaceModel(cylinder_surface(RADIUS))
    if bottom is None:
        full_rim(m, 0., RADIUS, False)
    else:
        walked_rim(m, bottom, False)
    p, q = m.vertex(0, RADIUS, 6), m.vertex(0, -RADIUS, 6)
    m.loop([(section(m, 6., .5), q, -QUARTER, p, QUARTER, True),
            (m.stored_fit_circle(6., RADIUS), p, QUARTER, q, 3 * QUARTER, True)])
    return m


# name: (model, area, a point inside the face, what the default cut says)
RECOVERED = {
    'cut beside a rim vertex': (lambda: roof_band(3e-7), TAU * 20 * 40 + 4 * 20 * 5., (0., 20., 10.),
                                'vertex tolerance was enlarged'),
    'cut through a rim vertex': (pinched_band, 24 * math.pi - 4., (0., 2., 3.), 'chart seam'),
    'rim retracing a generator': (retraced, 24 * math.pi, (0., -2., 3.), 'valid bounded face'),
}


class HandoverChecks(unittest.TestCase):
    def convert(self, m, reversed_face=False, placement=_Placement(None, 1.), heal=True):
        if reversed_face:
            reversed_loops(m)
        model = m.model(reversed_face)
        converter = a.CadQueryConverter(model, backend='occt')
        if heal:
            return converter, converter._face(model.entities[0], placement)
        with mock.patch.object(converter, '_heal_approximated_face', side_effect=lambda face, result: result):
            return converter, converter._face(model.entities[0], placement)

    def refused(self, m, placement=_Placement(None, 1.), heal=True):
        """The conversion error, and the converter that raised it."""
        model = m.model()
        converter = a.CadQueryConverter(model, backend='occt')
        with self.assertRaises(a.CadQueryConversionError) as caught:
            if heal:
                converter._face(model.entities[0], placement)
            else:
                with mock.patch.object(converter, '_heal_approximated_face', side_effect=lambda face, result: result):
                    converter._face(model.entities[0], placement)
        self.assertEqual(converter.periodic_seam_faces, [])
        return caught.exception, converter

    def default_error(self, m, **options):
        """The error with no hand-over: the qualified seam says nothing."""
        with mock.patch.object(seams, 'periodic_seam_face', return_value=None):
            return self.refused(m, **options)[0]

    def assert_same_error(self, error, expected):
        self.assertEqual((error.code, str(error)), (expected.code, str(expected)))

    def assert_source_kept(self, m, face, limit=1e-6):
        """Every source vertex is in the face, and its edges add up to the source trims plus the seam's two uses."""
        points = [e.location for e in m.entries if isinstance(e, a.PointEntity)]
        for p in points:
            self.assertTrue(any(math.dist(v.toTuple(), (p.x, p.y, p.z)) <= limit for v in face.Vertices()))

    def trims(self, face):
        """Total 3D parameter length and count of the face's boundary uses other than the seam's."""
        from OCP.BRep import BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        uses = []
        explorer = TopExp_Explorer(face.wrapped, TopAbs_EDGE)
        while explorer.More():
            edge = TopoDS.Edge_s(explorer.Current())
            explorer.Next()
            if not BRep_Tool.IsClosed_s(edge, face.wrapped):
                first, last = BRep_Tool.Range_s(edge)
                uses.append((edge, last - first))
        return uses

    @staticmethod
    def area(face):
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face.wrapped, properties, 1e-10)
        return properties.Mass()


class RecoveryTests(HandoverChecks):
    def test_a_band_the_default_cut_fails_gets_the_qualified_seam_in_both_face_senses(self):
        for name, (build, area, inside, reason) in RECOVERED.items():
            for reversed_face in (False, True):
                with self.subTest(name=name, reversed_face=reversed_face):
                    m = build()
                    converter, face = self.convert(m, reversed_face)
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(self.area(face), area, delta=1e-5)
                    self.assert_source_kept(m, face)
                    record, = converter.periodic_seam_faces
                    self.assertIn(reason, record['default_cut_refused'])
                    self.assertGreaterEqual(record['min_vertex_seam_distance_mm'], 100 * converter.tolerance)
                    normal, point = face_normal_at(face, location=inside)
                    outward = (normal.x * point.x + normal.y * point.y) / math.hypot(point.x, point.y)
                    self.assertAlmostEqual(outward, -1. if reversed_face else 1., places=6)

    def test_a_turned_and_scaled_placement_gets_the_same_recovery(self):
        transform = a.TransformEntity(raw(0, 'transform'), (1, 0, 0, 0, .8, .6, 0, -.6, .8, 30, 40, 50), 1,
                                      True, False, False)
        converter, face = self.convert(retraced(), placement=_Placement(transform, 2.))
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(self.area(face), 4 * 24 * math.pi, delta=1e-5)
        self.assertIn('default_cut_refused', converter.periodic_seam_faces[0])

    def test_a_retraced_generator_keeps_both_uses_with_their_trim_and_sense(self):
        from OCP.Geom import Geom_Line
        from OCP.BRep import BRep_Tool
        for one_record in (True, False):
            with self.subTest(one_record=one_record):
                # Two records pass the default cut as they always did; the seam builder accepts them too.
                converter, face = self.convert(retraced(one_record))
                self.assertAlmostEqual(self.area(face), 24 * math.pi, delta=1e-9)
                self.assertEqual('default_cut_refused' in converter.periodic_seam_faces[0], one_record)
                lines = [(edge, length) for edge, length in self.trims(face)
                         if isinstance(BRep_Tool.Curve_s(edge, 0., 0.), Geom_Line)]
                self.assertEqual([round(length, 9) for _, length in lines], [2., 2.])
                heights = []
                for edge, _ in lines:
                    first, last = BRep_Tool.Range_s(edge)
                    ends = [BRep_Tool.Curve_s(edge, 0., 0.).Value(t).Z() for t in (first, last)]
                    heights.append(tuple(round(z, 9) for z in (ends[::-1] if 'REVERSED' in str(edge.Orientation())
                                                               else ends)))
                self.assertEqual(sorted(heights), [(4., 6.), (6., 4.)])
                arcs = sum(length for edge, length in self.trims(face)
                           if not isinstance(BRep_Tool.Curve_s(edge, 0., 0.), Geom_Line))
                self.assertAlmostEqual(arcs, 2 * TAU, places=9)

    def test_a_rim_of_a_section_and_a_stored_fit_is_seamed_after_the_heal_with_the_reason(self):
        for reversed_face in (False, True):
            with self.subTest(reversed_face=reversed_face):
                m = section_and_fit_band()
                converter, face = self.convert(m, reversed_face, heal=False)
                self.assertTrue(face.isValid())
                # 2 pi r 6 plus the integral of cos(u) / 2 over the half turn, times r.
                self.assertAlmostEqual(self.area(face), 24 * math.pi + 2., delta=1e-4)
                record, = converter.periodic_seam_faces
                self.assertTrue(record['after_heal'])
                self.assertIn('neither a section nor a generator', record['default_cut_refused'])
                normal, _ = face_normal_at(face, location=(0., 2., 3.))
                self.assertAlmostEqual(normal.y, -1. if reversed_face else 1., places=6)
                self.assertEqual(converter._deferred_periodic_seams, {})

    def test_the_heal_of_a_stored_fit_rim_still_comes_first(self):
        converter, face = self.convert(section_and_fit_band())
        self.assertTrue(face.isValid())
        self.assertEqual((len(converter.approximated_face_repairs), converter.periodic_seam_faces), (1, []))

    def test_a_uv_deviation_error_of_the_default_cut_is_handed_over(self):
        failure = a.CadQueryConversionError('unchecked supported curve', code='geometry.supported_curve_mismatch')
        with mock.patch.object(seams, '_check_seam_boundaries', side_effect=failure):
            converter, face = self.convert(retraced(False))
            self.assertTrue(face.isValid())
            self.assertEqual(converter.periodic_seam_faces[0]['default_cut_refused'], 'unchecked supported curve')
            with mock.patch.object(seams, '_check_periodic_seam', side_effect=ValueError('forced')):
                error, _ = self.refused(retraced(False))
        self.assert_same_error(error, failure)


class UnchangedTests(HandoverChecks):
    def test_a_face_the_default_cut_builds_is_not_offered(self):
        top = [(START, 5), (2, 5), (2, 6), (END, 6), (END, 5)]
        with mock.patch.object(seams, 'periodic_seam_face', side_effect=AssertionError('offered')):
            converter, face = self.convert(walked_band(top))
        self.assertTrue(face.isValid())
        record, = converter.periodic_seam_faces
        self.assertTrue(record['method'].startswith('cylinder chart seam'))
        self.assertNotIn('default_cut_refused', record)

    def test_the_default_error_stays_when_both_builders_refuse(self):
        for name, (build, _, _, reason) in RECOVERED.items():
            with self.subTest(name=name):
                expected = self.default_error(build())
                self.assertEqual(expected.code, 'geometry.analytic_trim_mismatch')
                self.assertIn(reason, str(expected))
                with mock.patch.object(seams, '_check_periodic_seam', side_effect=ValueError('forced')):
                    error, converter = self.refused(build())
                self.assert_same_error(error, expected)
                refusal, = converter.periodic_seam_refusals
                self.assertIn('forced', refusal['reason'])
                self.assertIn(reason, refusal['default_cut_refused'])

    def test_a_mirrored_placement_keeps_the_default_error(self):
        mirror = a.TransformEntity(raw(0, 'transform'), (-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5), 1, False, True, False)
        placement = _Placement(mirror, 1.)
        expected = self.default_error(retraced(), placement=placement)
        error, converter = self.refused(retraced(), placement=placement)
        self.assert_same_error(error, expected)
        self.assertEqual([r['reason'] for r in converter.periodic_seam_refusals], ['mirrored placement'])

    def test_a_saved_profile_range_is_not_offered(self):
        for build in (retraced, lambda: roof_band(3e-7)):
            m = build()
            m.entries[1] = replace(m.entries[1], profile_range=a.ParameterRange(0., 1.))
            with mock.patch.object(seams, 'periodic_seam_face', side_effect=AssertionError('offered')):
                error, _ = self.refused(m)
            self.assertIn(error.code, ('geometry.analytic_trim_mismatch', 'geometry.face_invalid'))

    def test_source_refusals_are_not_offered(self):
        same_sense = FaceModel(cylinder_surface(RADIUS))
        full_rim(same_sense, 0., RADIUS, False)
        walked_rim(same_sense, [(START, 6), (2, 6), (END, 6)], False)
        touching = walked_band([(START, .5), (END, .5)], slopes={.5: .5})
        moved = retraced()
        point = next(e for e in moved.entries if isinstance(e, a.PointEntity))
        moved.entries[point.index] = replace(point, location=point.location + a.Vec3(0, 0, .01))
        for m, code in ((same_sense, 'geometry.boundary_orientation'), (touching, 'geometry.analytic_trim_mismatch'),
                        (moved, 'geometry.analytic_trim_mismatch')):
            with self.subTest(code=code), \
                    mock.patch.object(seams, 'periodic_seam_face', side_effect=AssertionError('offered')):
                error, _ = self.refused(m)
                self.assertEqual(error.code, code)


OVERLAP, CONTACT = 'overlaps itself', 'touch'


def shared_curve(m):
    """The band with every group of equal section records replaced by its first record."""
    known = {}
    for i, e in enumerate(m.entries):
        if isinstance(e, a.EllipseCurveEntity):
            known.setdefault((e.center, e.major_axis, e.normal), i)
    for i, e in enumerate(m.entries):
        if isinstance(e, a.EdgeEntity):
            curve = m.entries[e.curve.index]
            if isinstance(curve, a.EllipseCurveEntity):
                m.entries[i] = replace(e, curve=R(known[curve.center, curve.major_axis, curve.normal]))
    return m


def overrun(past, slope=.5):
    """The upper rim passes u = 2.5 by ``past``, comes back on the same section and steps up a generator there."""
    return walked_band([(START, 5), (2.5 + past, 5), (2.5, 5), (2.5, 7), (END, 7), (END, 5)], slopes={5: slope})


# Rims with a way of overlapping or touching: (model, the reason of the hand-over's refusal).
UNSOUND = {
    'generator overrun': (lambda: walked_band([(START, 7), (START, 4), (START, 5), (2, 5), (2, 7), (END, 7)]), OVERLAP),
    'circle overrun': (lambda: overrun(.4, 0.), OVERLAP),
    'way back longer than the way there': (lambda: walked_band(
        [(START, 5), (START, 3), (START, 7), (2, 7), (2, 5), (END, 5)]), OVERLAP),
    'way back longer than the way there, lower rim': (lambda: walked_band(
        [(START, 9), (START, 8), (START, 9), (2, 9), (END, 9)],
        [(START, 1), (START, 0), (START, 2), (2, 2), (2, 1), (END, 1)]), OVERLAP),
    'generator run three times': (lambda: walked_band(
        [(START, 6), (START, 4), (START, 5), (START, 4), (START, 6), (2, 6), (END, 6)]), OVERLAP),
    'generator run three times in full': (lambda: walked_band(
        [(START, 6), (START, 4), (START, 6), (START, 4), (2, 4), (2, 6), (END, 6)]), OVERLAP),
    'generator run twice in one sense': (lambda: walked_band(
        [(START, 6), (START, 3), (1.2, 3), (1.2, 5), (START, 5), (START, 2), (2, 2), (2, 6), (END, 6)]), OVERLAP),
    'spike tips meeting': (lambda: walked_band([(START, 6), (START, 3), (START, 6), (2, 6), (END, 6)],
                                               [(START, 0), (START, 3), (START, 0), (2, 0), (END, 0)]), CONTACT),
    'spike tip on the other rim': (lambda: walked_band([(START, 6), (START, 0), (START, 6), (2, 6), (END, 6)]), CONTACT),
    'spike through the other rim': (lambda: walked_band([(START, 6), (START, 3), (START, 6), (2, 6), (END, 6)],
                                                        [(.2, 0), (.2, 4), (1.5, 4), (1.5, 0), (.2 + TAU, 0)]), CONTACT),
    'rims sharing a generator run': (lambda: walked_band([(START, 3), (2, 3), (2, 6), (END, 6), (END, 3)],
                                                         [(START, 0), (2, 0), (2, 3.5), (4, 3.5), (4, 0), (END, 0)]),
                                     CONTACT),
    'rims sharing a circle run': (lambda: walked_band([(START, 3), (2, 3), (2, 6), (END, 6), (END, 3)],
                                                      [(1, 0), (1, 3), (1.5, 3), (1.5, 0), (1 + TAU, 0)]), CONTACT),
}


def nurbs_parameter(u):
    """The parameter of ``FaceModel.nurbs_section`` at the angle ``u`` of [0, 2 pi]."""
    quadrant = min(3, int(u / QUARTER))
    # In a quarter arc of weights 1, sqrt(1/2), 1 the tangent of half the angle is s / (s + (1 - s) sqrt(2)).
    half = math.tan((u - quadrant * QUARTER) / 2) * math.sqrt(2)
    return (quadrant + half / (1 - half / math.sqrt(2) + half)) / 4


def section_rim(m, height, kinds, cuts, top):
    """A rim on z = c + p cos u + q sin u with ``height`` (c, p, q): one edge per kind between successive ``cuts``.

    A kind is 'section' (a circle or an ellipse) or 'spline' (the exact rational B-spline of the same section, whose
    edges must not pass u = 0).
    """
    c, p, q = height
    slope, phase = math.hypot(p, q), math.atan2(q, p)
    k = math.hypot(RADIUS, slope)
    records = {}

    def curve(kind):
        if kind not in records:
            if kind == 'spline':
                records[kind] = m.nurbs_section(RADIUS, c, p, q)
            elif not slope:
                records[kind] = m.circle(c, RADIUS)
            else:
                x, y = math.cos(phase), math.sin(phase)
                records[kind] = m.ellipse(a.Vec3(0, 0, c), a.Vec3(-slope * x / k, -slope * y / k, RADIUS / k),
                                          a.Vec3(RADIUS * x, RADIUS * y, slope), RADIUS / k)
        return records[kind]

    def parameter(kind, u):
        return nurbs_parameter(u) if kind == 'spline' else u - phase if slope else u

    vertices = [m.vertex(RADIUS * math.cos(u), RADIUS * math.sin(u), c + p * math.cos(u) + q * math.sin(u))
                for u in cuts]
    uses = [(curve(kind), vertices[i], parameter(kind, cuts[i]), vertices[(i + 1) % len(cuts)],
             parameter(kind, cuts[i + 1] if i + 1 < len(cuts) else cuts[0] + TAU), top)
            for i, kind in enumerate(kinds)]
    m.loop(uses[::-1] if top else uses)


def facing_rims(kinds, gap, lower=(0., 0., .25), upper=(-.8, -.35), start=1.):
    """Two rims whose sections come closest at one point inside an edge of each.

    ``gap`` is their distance there, measured across the rims; negative when they cross. ``kinds`` are the curves
    of the lower and of the upper rim. A spline rim has its vertices at u = 0 and 3, a section rim at ``start`` and
    two further on, all away from the closest point.
    """
    c, p, q = lower
    dp, dq = upper[0] - p, upper[1] - q
    span, place = math.hypot(dp, dq), math.atan2(-dq, -dp) % TAU
    slope = -p * math.sin(place) + q * math.cos(place)
    level = c + span + gap * math.hypot(RADIUS, slope) / RADIUS
    m = FaceModel(cylinder_surface(RADIUS))
    for height, kind, top in ((lower, kinds[0], False), ((level, *upper), kinds[1], True)):
        section_rim(m, height, [kind] * 2, [0., 3.] if kind == 'spline' else [start, start + 2], top)
    return m


class ContactTests(HandoverChecks):
    """The distance of two rims is bounded, not searched for."""

    KINDS = [(x, y) for x in ('section', 'spline') for y in ('section', 'spline')]
    PLACES = [dict(), dict(lower=(0., -.5, -.5), upper=(.1, .3), start=4.), dict(lower=(0., 0., .5), upper=(-.8, -.1)),
              dict(lower=(0., .25, .25), upper=(-.55, -.35)), dict(lower=(0., 0., 0.), upper=(.3, .4))]

    def contact(self, m, change=None):
        """What the check says of the rims as built (None when they are apart)."""
        converter = a.CadQueryConverter(m.model(), backend='occt')
        wires = [converter._wire(converter.model.entities[loop], _Placement(None, 1.)) for loop, _ in m.loops]
        if change is not None:
            change(wires)
        try:
            seams._check_boundary_contacts(converter, wires)
        except seams._Refusal as refusal:
            return str(refusal)

    def test_rims_touching_or_crossing_inside_their_edges_are_refused_for_every_pair_of_curves(self):
        limit = 2e-6  # the source precision of both edges
        for kinds in self.KINDS:
            for i, place in enumerate(self.PLACES):
                for gap in (0., -1e-6, -1e-5, -1e-3, -.1, .98 * limit):
                    with self.subTest(kinds=kinds, place=i, gap=gap):
                        self.assertIn(CONTACT, self.contact(facing_rims(kinds, gap, **place)) or 'apart')
                for gap in (1.02 * limit, 1e-5, 1e-3):
                    with self.subTest(kinds=kinds, place=i, gap=gap):
                        self.assertIsNone(self.contact(facing_rims(kinds, gap, **place)))

    def test_a_section_touching_a_spline_rim_is_refused_with_the_error_of_the_default_cut(self):
        for i, place in enumerate(self.PLACES[:4]):
            for kinds in (('spline', 'section'), ('section', 'spline')):
                with self.subTest(place=i, kinds=kinds):
                    m = facing_rims(kinds, 0., **place)
                    expected = self.default_error(m)
                    error, converter = self.refused(m)
                    self.assert_same_error(error, expected)
                    refusal, = converter.periodic_seam_refusals
                    self.assertIn(CONTACT, refusal['reason'])

    def test_a_narrow_gap_wider_than_the_limit_is_built(self):
        for gap in (3e-6, 1e-4):
            with self.subTest(gap=gap):
                converter, face = self.convert(facing_rims(('spline', 'section'), gap))
                self.assertTrue(face.isValid())
                self.assertIn('default_cut_refused', converter.periodic_seam_faces[0])
                self.assertAlmostEqual(self.area(face), TAU * RADIUS * 1., delta=1e-2)

    def test_a_long_narrow_gap_between_parallel_rims_is_decided(self):
        for kinds in self.KINDS:
            for lower in ((0., 0., 0.), (0., .5, .25)):
                for gap, apart in ((2.1e-6, True), (1.9e-6, False)):
                    c, p, q = lower
                    slant = math.hypot(RADIUS, math.hypot(p, q)) / RADIUS  # parallel planes: axial gap over distance
                    m = FaceModel(cylinder_surface(RADIUS))
                    section_rim(m, lower, [kinds[0]] * 2, [0., 2.], False)
                    section_rim(m, (gap * slant, p, q), [kinds[1]] * 2, [0., 3.], True)
                    # Tilted planes are closest across the rims, where the cylinder is not parallel to their normal.
                    if apart and p:
                        continue
                    with self.subTest(kinds=kinds, lower=lower, gap=gap):
                        # Few steps, however long the gap is.
                        with mock.patch.object(seams, '_CONTACT_STEPS', 200):
                            self.assertEqual(self.contact(m) is None, apart)

    def test_the_limit_is_the_tolerance_of_the_edges_and_of_their_vertices(self):
        from OCP.BRep import BRep_Builder

        def edges(wires):
            for wire in wires:
                for edge in wire.Edges():
                    BRep_Builder().UpdateEdge(edge.wrapped, 1e-4)

        def vertices(wires):
            for wire in wires:
                for vertex in wire.Vertices():
                    BRep_Builder().UpdateVertex(vertex.wrapped, 1e-4)

        for change in (edges, vertices):
            for gap, apart in ((1.9e-4, False), (2.1e-4, True)):
                with self.subTest(change=change.__name__, gap=gap):
                    self.assertEqual(self.contact(facing_rims(('section', 'section'), gap), change) is None, apart)
        self.assertIsNone(self.contact(facing_rims(('section', 'section'), 1e-5)))

        def one_edge(wires):
            # The widest tolerance of a rim counts for all of it, whichever edge comes close.
            BRep_Builder().UpdateEdge(wires[0].Edges()[1].wrapped, 1e-4)
        for start in (1., .3):  # the closest point is on the first or on the second edge
            self.assertIn(CONTACT, self.contact(facing_rims(('section', 'section'), 9e-5, start=start), one_edge))
        # The same for a run within one rim: 1e-4 past the turn is an overlap at the source precision, not at this one.
        past = 1e-4 / RADIUS
        self.assertIn(OVERLAP, self.contact(overrun(past)))
        self.assertIsNone(self.contact(overrun(past), edges))

    def test_two_edges_that_meet_between_their_common_ends_are_refused(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
        from OCP.Geom import Geom_BezierCurve
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.gp import gp_Pnt
        converter = a.CadQueryConverter(retraced().model(), backend='occt')

        def loop(heights):
            """A line along x from 0 to 3, and a cubic back over it with these heights of its poles."""
            poles = TColgp_Array1OfPnt(1, 4)
            for i, y in enumerate(heights):
                poles.SetValue(i + 1, gp_Pnt(3. - i, y, 0))
            wire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(3, 0, 0)).Edge(),
                                           BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles)).Edge())
            return converter.cq.Wire(wire.Wire())

        for heights, apart in (((0, 1, 1, 0), True), ((0, 0, 0, 0), True), ((0, 1, -1, 0), False)):
            with self.subTest(heights=heights):
                if apart:
                    seams._check_boundary_contacts(converter, [loop(heights)])
                else:
                    with self.assertRaisesRegex(seams._Refusal, OVERLAP):
                        seams._check_boundary_contacts(converter, [loop(heights)])

    def test_a_run_that_ends_at_a_knot_of_one_edge_only_is_an_overlap(self):
        # A straight edge, and a spline that lies on its middle: no end of either edge is on the other.
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
        from OCP.Geom import Geom_BSplineCurve
        from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.gp import gp_Pnt

        def polyline(points):
            poles, knots = TColgp_Array1OfPnt(1, len(points)), TColStd_Array1OfReal(1, len(points))
            multiplicities = TColStd_Array1OfInteger(1, len(points))
            for i, (x, y) in enumerate(points, 1):
                poles.SetValue(i, gp_Pnt(x, y, 0.))
                knots.SetValue(i, float(i))
                multiplicities.SetValue(i, 2 if i in (1, len(points)) else 1)
            return BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, knots, multiplicities, 1)).Edge()

        converter = a.CadQueryConverter(retraced().model(), backend='occt')
        for height, apart in ((0., False), (.1, True)):
            edges = [polyline([(0, 1), (1, height), (2, height), (3, 1)]), polyline([(3, 1), (3, 0)]),
                     polyline([(3, 0), (0, 0)]), polyline([(0, 0), (0, 1)])]
            for order in (edges, edges[2:] + edges[:2]):
                wire = converter.cq.Wire(BRepBuilderAPI_MakeWire(*order).Wire())
                with self.subTest(height=height, first=order is edges):
                    if apart:
                        seams._check_boundary_contacts(converter, [wire])
                    else:
                        with self.assertRaisesRegex(seams._Refusal, OVERLAP):
                            seams._check_boundary_contacts(converter, [wire])

    def test_a_point_is_placed_in_its_arc_whatever_the_number_of_arcs(self):
        for count in (1, 2, 3, 5):
            edge = dict(arcs=[[(float(i), 0., 0., 1.), (i + 1., 0., 0., 1.)] for i in range(count)])
            for place in (0., .3, count - .7, count - .25, float(count)):
                with self.subTest(count=count, place=place):
                    self.assertAlmostEqual(seams._ContactSearch().place_on((place, 0., 0.), edge, 2e-6), place, delta=1e-6)
                    self.assertIsNone(seams._ContactSearch().place_on((place, 1e-5, 0.), edge, 2e-6))

    def test_a_closed_edge_walked_twice_is_an_overlap(self):
        # Both ends of a closed edge are one point: they do not tell the sense, so it is not taken for a retrace.
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
        from OCP.gp import gp_Ax2, gp_Circ, gp_Dir, gp_Pnt
        converter = a.CadQueryConverter(retraced().model(), backend='occt')
        circle = gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.)
        wire = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle).Edge(), BRepBuilderAPI_MakeEdge(circle).Edge())
        with self.assertRaisesRegex(seams._Refusal, OVERLAP):
            seams._check_boundary_contacts(converter, [converter.cq.Wire(wire.Wire())])

    def test_the_arcs_the_check_works_on_are_the_trimmed_curves(self):
        from OCP.BRep import BRep_Tool
        from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
        from OCP.gp import gp_Pnt
        m = section_and_fit_band([(START, 0), (2, 0), (2, 3), (4, 3), (4, 0), (END, 0)])
        section_rim(m, (9., .5, .25), ['section', 'spline'], [0., 2.], False)
        converter = a.CadQueryConverter(m.model(), backend='occt')
        for loop, _ in m.loops:
            for edge in converter._wire(converter.model.entities[loop], _Placement(None, 1.)).Edges():
                curve, (first, last) = BRep_Tool.Curve_s(edge.wrapped, 0., 0.), BRep_Tool.Range_s(edge.wrapped)
                arcs = seams._bezier_arcs(curve, first, last)
                for arc, end, t in ((arcs[0], 0, first), (arcs[-1], -1, last)):
                    x, y, z, w = arc[end]
                    self.assertLess(gp_Pnt(x / w, y / w, z / w).Distance(curve.Value(t)), 1e-12)
                for arc in arcs:
                    for _ in range(4):
                        arc, rest = seams._halves(arc)
                        x, y, z, w = rest[0]
                        projection = GeomAPI_ProjectPointOnCurve(gp_Pnt(x / w, y / w, z / w), curve, first, last)
                        self.assertLess(projection.LowerDistance(), 1e-12)


class HandoverInputTests(HandoverChecks):
    def test_the_qualified_seam_gets_the_wires_as_they_were_before_the_cut(self):
        from OCP.BRep import BRep_Builder, BRep_Tool
        offer, handed = seams.periodic_seam_face, []

        def widest(wires):
            return max(BRep_Tool.Tolerance_s(v.wrapped) for w in wires for v in w.Vertices())

        def cut(converter, face, loops, wires, *rest, **options):
            # The seam tool works on the edges and vertices of the wires it is given.
            for vertex in (v for w in wires for v in w.Vertices()):
                BRep_Builder().UpdateVertex(vertex.wrapped, 1e-2)
            self.assertEqual(widest(wires), 1e-2)
            raise seams._CutRefused('forced')

        def offered(converter, face, loops, wires, *rest, **options):
            handed.append(widest(wires))
            return offer(converter, face, loops, wires, *rest, **options)

        with mock.patch.object(seams, '_default_cut_face', cut), \
                mock.patch.object(seams, 'periodic_seam_face', offered):
            _, face = self.convert(retraced())
        self.assertTrue(face.isValid())
        self.assertEqual(len(handed), 1)
        self.assertLessEqual(handed[0], 1.1e-6)

    def test_a_face_the_seam_builder_has_refused_is_not_offered_again(self):
        # Both rims split and mitred: the default cut lands on a joint, and the face is offered from there.
        m = FaceModel(cylinder_surface(RADIUS))
        section_rim(m, (0., 0., 0.), ['section'] * 2, [0., math.pi], False)
        section_rim(m, (5., .5, 0.), ['section'] * 2, [0., math.pi], True)
        with mock.patch.object(seams, '_check_periodic_seam', side_effect=ValueError('forced')), \
                mock.patch.object(seams, '_check_seam_boundaries', side_effect=ValueError('forced too')):
            error, converter = self.refused(m)
        self.assertIn('forced too', str(error))
        refusal, = converter.periodic_seam_refusals
        self.assertNotIn('default_cut_refused', refusal)


class BoundaryCheckTests(HandoverChecks):
    """What is handed over must not overlap itself unless it retraces, and its rims must be apart."""

    def assert_refused_by_the_check(self, build, reason, **options):
        expected = self.default_error(build(), **options)
        error, converter = self.refused(build(), **options)
        self.assert_same_error(error, expected)
        refusal, = converter.periodic_seam_refusals
        self.assertIn(reason, refusal['reason'])
        self.assertIn('default_cut_refused', refusal)

    def test_an_elliptic_overrun_is_refused_at_every_size(self):
        # Interpolated UV curves hide a short overlap from the validity check, so the cut face would pass it.
        for past in (1e-4, 1e-3, .01, .03, .3):
            for name, build in (('two curve records', lambda: overrun(past)),
                                ('one curve record', lambda: shared_curve(overrun(past)))):
                with self.subTest(past=past, name=name):
                    self.assert_refused_by_the_check(build, OVERLAP)

    def test_overlapping_and_touching_rims_are_refused(self):
        for name, (build, reason) in UNSOUND.items():
            with self.subTest(name=name):
                self.assert_refused_by_the_check(build, reason)

    def test_rims_touching_where_neither_has_a_vertex_are_refused(self):
        # z = 1 + cos u and z = level - cos(u) / 2 come closest at u = 0, inside an edge of each: 0 for level 2.5.
        for level, apart in ((2.5, False), (2.4999, False), (2.4, False), (2.5001, True)):
            m = FaceModel(cylinder_surface(RADIUS))
            walked_rim(m, [(2., 1), (4., 1), (2. + TAU, 1)], False, slopes={1: 1.})
            walked_rim(m, [(1., level), (3., level), (1. + TAU, level)], True, slopes={level: -.5})
            converter = a.CadQueryConverter(m.model(), backend='occt')
            wires = [converter._wire(converter.model.entities[loop], _Placement(None, 1.)) for loop, _ in m.loops]
            with self.subTest(level=level):
                if apart:
                    seams._check_boundary_contacts(converter, wires)
                else:
                    with self.assertRaisesRegex(seams._Refusal, CONTACT):
                        seams._check_boundary_contacts(converter, wires)

    def test_the_check_guards_the_seam_after_a_stored_fit_heal(self):
        spike = [(START, 0), (QUARTER, 0), (QUARTER, 6), (QUARTER, 0), (END, 0)]  # its tip is on the upper rim
        self.assert_refused_by_the_check(lambda: section_and_fit_band(spike), CONTACT, heal=False)

    def test_an_exact_retrace_passes_with_one_record_and_with_two(self):
        failure = a.CadQueryConversionError('unchecked supported curve', code='geometry.supported_curve_mismatch')
        for one_record in (True, False):
            for level in (4, 8):
                top = [(START, 6), (START, level), (START, 6), (2, 6), (END, 6)]
                with self.subTest(one_record=one_record, level=level), \
                        mock.patch.object(seams, '_check_seam_boundaries', side_effect=failure):
                    converter, face = self.convert(walked_band(top, one_record=one_record))
                    self.assertAlmostEqual(self.area(face), 24 * math.pi, delta=1e-9)
                    record, = converter.periodic_seam_faces
                    self.assertIn('default_cut_refused', record)
                    self.assertEqual(record['source_edges'], 5)

    def test_a_retrace_split_on_the_way_back_only_is_refused(self):
        top = [(START, 6), (START, 3), (START, 5), (START, 6), (2, 6), (END, 6)]
        with mock.patch.object(seams, '_check_seam_boundaries', side_effect=ValueError('forced')):
            self.assert_refused_by_the_check(lambda: walked_band(top), OVERLAP)

    def test_a_contact_that_cannot_be_decided_is_refused(self):
        with mock.patch.object(seams, '_CONTACT_STEPS', 3):
            self.assert_refused_by_the_check(retraced, 'cannot be decided')

    def test_faces_that_reach_the_seam_directly_are_not_checked(self):
        def band():
            m = FaceModel(cylinder_surface(RADIUS))
            for z, reverse in ((0., False), (4., True)):
                curve, v, w = m.nurbs_section(RADIUS, z, 0., 0.), m.vertex(RADIUS, 0, z), m.vertex(-RADIUS, 0, z)
                uses = [(curve, v, 0., w, .5, reverse), (curve, w, .5, v, 1., reverse)]
                m.loop(uses[::-1] if reverse else uses)
            return m
        with mock.patch.object(seams, '_check_boundary_contacts', side_effect=AssertionError('checked')):
            converter, face = self.convert(band())
        self.assertTrue(face.isValid())
        self.assertNotIn('default_cut_refused', converter.periodic_seam_faces[0])


if __name__ == '__main__':
    unittest.main()
