"""Cylinder bands with a cutout that touches a rim in one vertex (synthetic geometry only).

The source stores such a cutout in the loop of the rim. Where the two are tangent, OCCT's wire check picks the next edge
between angles of exactly 0 and pi, so the seamed face is refused although its boundary is right. The rim and the cutout
then get a wire of their own each, and the cutout is a hole that the chart seam has to miss.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis import _analytic_seams as seams, _touching_wires as touching
from cq_acis.cadquery import _Placement
from test_default_cut_handover import HandoverChecks, RADIUS, TAU
from test_m4_geometry import raw
from test_periodic_chart_seams import FaceModel, cone_surface, cylinder_surface, full_rim, reversed_loops, window

HEIGHT, SLOPE, LEVEL, HALF = 6., 1., 3., .95
CUTOUT = RADIUS * ((HEIGHT - SLOPE - LEVEL) * 2 * HALF + 4 * SLOPE * math.sin(HALF))
BAND = TAU * RADIUS * HEIGHT
# The composition of the seam can part the face at a crossing before the check is reached.
CROSSING = 'the closed parts of a loop cross each other', 'the seam composition gave 2 faces'


def oblique(m, u, level, slope):
    """The plane section z = level + slope cos(t) of the cylinder, t the angle from ``u``."""
    k = math.hypot(RADIUS, slope)
    c, s = math.cos(u), math.sin(u)
    return m.ellipse(a.Vec3(0, 0, level), a.Vec3(-slope * c / k, -slope * s / k, RADIUS / k),
                     a.Vec3(RADIUS * c, RADIUS * s, slope), RADIUS / k)


def at(m, u, z):
    return m.vertex(RADIUS * math.cos(u), RADIUS * math.sin(u), z)


def cutout(m, contact, u, height=HEIGHT, half=HALF):
    """The uses of a cutout below ``contact`` at (u, height), walked clockwise in (u, z). Its top is tangent to the rim
    there."""
    top, bottom = oblique(m, u, height - SLOPE, SLOPE), oblique(m, u, LEVEL, -SLOPE)
    high, low = height - SLOPE + SLOPE * math.cos(half), LEVEL - SLOPE * math.cos(half)
    right, below = at(m, u + half, high), at(m, u + half, low)
    beside, left = at(m, u - half, low), at(m, u - half, high)
    down, length = m.line(right, below)
    up, _ = m.line(beside, left)
    return [(top, contact, 0., right, half, False), (down, right, 0., below, length, False),
            (bottom, beside, -half, below, half, True), (up, beside, 0., left, length, False),
            (top, left, -half, contact, 0., False)]


def touched_rim(m, u, first=0, height=HEIGHT, split=None, **shape):
    """The upper rim with its vertex at ``u`` and the cutout below it, in one loop that starts at its edge ``first``."""
    contact, circle = at(m, u, height), m.circle(height, RADIUS)
    if split is None:
        rim = [(circle, contact, u, contact, u + TAU, True)]
    else:
        other = at(m, split, height)
        rim = [(circle, other, split, contact, u + TAU, True), (circle, contact, u, other, split, True)]
    uses = [*rim, *cutout(m, contact, u, height, **shape)]
    m.loop(uses[first:] + uses[:first])


def band(u, lower_split=False, **options):
    m = FaceModel(cylinder_surface(RADIUS))
    if lower_split:  # Two arcs that meet at u = 0, where the default cut runs.
        circle, p, q = m.circle(0., RADIUS), at(m, 0., 0.), at(m, math.pi, 0.)
        m.loop([(circle, p, 0., q, math.pi, False), (circle, q, math.pi, p, TAU, False)])
    else:
        full_rim(m, 0., RADIUS, False)
    touched_rim(m, u, **options)
    return m


def two_crests(rise, drop=2.):
    """A cutout below the rim with two crests: the first touches the rim, the second ends ``rise`` above it."""
    m = FaceModel(cylinder_surface(RADIUS))
    full_rim(m, 0., RADIUS, False)
    contact = at(m, 1., HEIGHT)
    one, two = oblique(m, 1., HEIGHT - SLOPE, SLOPE), oblique(m, 2., HEIGHT - SLOPE + rise, SLOPE)
    # The sections cross where cos(u - 1) - cos(u - 2) = rise.
    middle = 1.5 - math.asin(rise / (2 * math.sin(.5)))
    dip = at(m, middle, HEIGHT - SLOPE + SLOPE * math.cos(middle - 1.))
    high_r, high_l = HEIGHT - SLOPE + rise + SLOPE * math.cos(.6), HEIGHT - SLOPE + SLOPE * math.cos(.6)
    right, left = at(m, 2.6, high_r), at(m, .4, high_l)
    below, beside = at(m, 2.6, drop), at(m, .4, drop)
    down, d = m.line(right, below)
    up, h = m.line(beside, left)
    m.loop([(m.circle(HEIGHT, RADIUS), contact, 1., contact, 1. + TAU, True),
            (one, contact, 0., dip, middle - 1., False), (two, dip, middle - 2., right, .6, False),
            (down, right, 0., below, d, False), (m.circle(drop, RADIUS), beside, .4, below, 2.6, True),
            (up, beside, 0., left, h, False), (one, left, -.6, contact, 0., False)])
    return m


def start_at(m, first, loop=-1):
    """The same model with the loop stored from its coedge number ``first``."""
    index, coedge = m.loops[loop]
    for _ in range(first):
        coedge = m.entries[coedge].next_coedge.index
    m.loops[loop] = index, coedge
    return m


def two_cutouts(apart):
    """Two equal cutouts whose contacts with the rim lie ``apart``; they cross each other below twice ``HALF``."""
    m = FaceModel(cylinder_surface(RADIUS))
    full_rim(m, 0., RADIUS, False)
    p, q, circle = at(m, 1., HEIGHT), at(m, 1. + apart, HEIGHT), m.circle(HEIGHT, RADIUS)
    m.loop([(circle, p, 1., q, 1. + apart, True), *cutout(m, p, 1.),
            (circle, q, 1. + apart, p, 1. + TAU, True), *cutout(m, q, 1. + apart)])
    return m


def with_spur(m, contact, u, uses):
    """The loop ``uses`` from ``contact`` at (u, HEIGHT) that first walks a generator up and back on one edge record."""
    tip = at(m, u, HEIGHT + 1.)
    line, length = m.line(contact, tip)
    m.loop([(line, contact, 0., tip, length, False), (line, contact, 0., tip, length, True), *uses])
    first = m.loops[-1][1]
    m.entries[first + 2] = replace(m.entries[first + 2], edge=a.EntityRef(first + 1))


def radius(z):
    return 4. + .75 * z


def on_cone(u, z):
    return a.Vec3(radius(z) * math.cos(u), radius(z) * math.sin(u), z)


def cone_section(m, u, top, slope=.5):
    """The plane section z = top + slope (x - radius(top)) of the cone, x towards ``u``: tangent to the circle z = top.

    The curve, and z and the curve parameter as functions of the angle from ``u``.
    """
    def level(t):
        return (top + slope * (4. * math.cos(t) - radius(top))) / (1. - .75 * slope * math.cos(t))
    high, low = on_cone(u, top), on_cone(u + math.pi, level(math.pi))
    center, major = (high + low) * .5, (high - low) * .5
    minor = math.sqrt(radius(center.z) ** 2 - center.x ** 2 - center.y ** 2)
    k = math.hypot(slope, 1.)
    curve = m.ellipse(center, a.Vec3(-slope * math.cos(u) / k, -slope * math.sin(u) / k, 1. / k), major,
                      minor / major.magnitude)
    return curve, level, lambda t: math.asin(radius(level(t)) * math.sin(t) / minor)


def cone_band(u, half=.8, slope=.5):
    """A cone band of height six with a cutout from z = 2 up to a plane section that is tangent to the upper rim.

    The model, and the area of its face.
    """
    m = FaceModel(cone_surface())
    full_rim(m, 0., radius(0.), False)
    section, level, parameter = cone_section(m, u, HEIGHT, slope)
    angle, high, top = parameter(half), level(half), on_cone(u, HEIGHT)
    contact = m.vertex(top.x, top.y, top.z)
    corner = {}
    for key in ((-1, 2.), (-1, high), (1, 2.), (1, high)):
        p = on_cone(u + key[0] * half, key[1])
        corner[key] = m.vertex(p.x, p.y, p.z)
    down, length = m.line(corner[1, high], corner[1, 2.])
    up, _ = m.line(corner[-1, 2.], corner[-1, high])
    m.loop([(m.circle(HEIGHT, radius(HEIGHT)), contact, u, contact, u + TAU, True),
            (section, contact, 0., corner[1, high], angle, False),
            (down, corner[1, high], 0., corner[1, 2.], length, False),
            (m.circle(2., radius(2.)), corner[-1, 2.], u - half, corner[1, 2.], u + half, True),
            (up, corner[-1, 2.], 0., corner[-1, high], length, False),
            (section, corner[-1, high], -angle, contact, 0., False)])

    def swept(z):  # the integral of the radius over z, along the slant
        return (4. * z + .375 * z * z) / .8
    steps = 2000
    removed = sum(swept(level(half * (2 * i + 1) / steps - half)) - swept(2.) for i in range(steps)) * 2 * half / steps
    return m, TAU * swept(HEIGHT) - removed


def cone_two_crests(rise):
    """``two_crests`` on the cone."""
    m = FaceModel(cone_surface())
    full_rim(m, 0., radius(0.), False)
    (one, z1, t1), (two, z2, t2) = cone_section(m, 1., HEIGHT), cone_section(m, 2., HEIGHT + rise)
    low, high = 0., 1.
    for _ in range(80):  # where the two sections cross
        middle = (low + high) / 2
        low, high = (middle, high) if z1(middle) > z2(middle - 1.) else (low, middle)

    def vertex(u, z):
        p = on_cone(u, z)
        return m.vertex(p.x, p.y, p.z)
    contact, dip = vertex(1., HEIGHT), vertex(1. + middle, z1(middle))
    right, below, beside, left = vertex(2.6, z2(.6)), vertex(2.6, 2.), vertex(.4, 2.), vertex(.4, z1(-.6))
    down, d = m.line(right, below)
    up, e = m.line(beside, left)
    m.loop([(m.circle(HEIGHT, radius(HEIGHT)), contact, 1., contact, 1. + TAU, True),
            (one, contact, 0., dip, t1(middle), False), (two, dip, t2(middle - 1.), right, t2(.6), False),
            (down, right, 0., below, d, False), (m.circle(2., radius(2.)), beside, .4, below, 2.6, True),
            (up, beside, 0., left, e, False), (one, left, t1(-.6), contact, 0., False)])
    return m


def tongue(u):
    """The lobe walked the other way: material that hangs on the band by one point, not a hole."""
    m = FaceModel(cylinder_surface(RADIUS))
    full_rim(m, 0., RADIUS, False)
    contact = at(m, u, HEIGHT)
    uses = [(*use[:5], not use[5]) for use in reversed(cutout(m, contact, u))]
    m.loop([(m.circle(HEIGHT, RADIUS), contact, u, contact, u + TAU, True), *uses])
    return m


class TouchingCutoutTests(HandoverChecks):
    def qualified(self, m, reversed_face=False, **options):
        """The conversion when the default cut fails, as rounding decides on real faces."""
        with mock.patch.object(seams, '_default_cut_face', side_effect=seams._CutRefused('not tried')):
            return self.convert(m, reversed_face, **options)

    def unqualified(self, m, *reasons):
        with mock.patch.object(seams, '_default_cut_face', side_effect=seams._CutRefused('not tried')):
            error, c = self.refused(m)
        self.assertEqual(error.code, 'geometry.face_invalid')
        refusal = str(c.periodic_seam_refusals[-1])
        self.assertTrue(any(reason in refusal for reason in reasons), refusal)

    def assert_band(self, m, c, face, area, holes=1, points=1):
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(self.area(face), area, delta=1e-5)
        self.assertEqual(len(face.Wires()), 1 + holes)
        (record,) = c.periodic_seam_faces
        self.assertEqual((record['holes'], record['seam_edges'], len(record['contact_points'])), (holes, 1, points))
        self.assertAlmostEqual(record['source_loop_area_mm2'], area, delta=1e-5)
        self.assertGreaterEqual(record['min_vertex_seam_distance_mm'], record['seam_clearance_mm'])
        self.assertEqual(c.periodic_seam_refusals, [])
        self.assert_source_kept(m, face)
        edges = [e for e in m.entries if isinstance(e, a.EdgeEntity)]
        self.assertAlmostEqual(sum(length for _, length in self.trims(face)),
                               sum(e.end_parameter - e.start_parameter for e in edges), delta=1e-9)

    def test_a_tangent_cutout_is_a_hole_wherever_it_touches_and_whichever_edge_is_first(self):
        # At u = 0 the default cut runs through the contact and the cutout, elsewhere it misses both.
        for u in (0., .4, 1.3, math.pi, 5.):
            for first in range(6):
                for reversed_face in (False, True):
                    with self.subTest(u=u, first=first, reversed_face=reversed_face):
                        # Whatever the default cut makes of it, the face is right.
                        c, face = self.convert(band(u, first=first), reversed_face)
                        self.assertTrue(face.isValid())
                        self.assertAlmostEqual(self.area(face), BAND - CUTOUT, delta=1e-5)
                        m = band(u, first=first)
                        c, face = self.qualified(m, reversed_face)
                        self.assert_band(m, c, face, BAND - CUTOUT)
                        (point,) = c.periodic_seam_faces[0]['contact_points']
                        self.assertLess(math.dist(point, (RADIUS * math.cos(u), RADIUS * math.sin(u), HEIGHT)), 1e-6)

    def test_a_rim_of_two_arcs_and_a_turned_placement(self):
        m = band(1.3, split=4.)
        c, face = self.qualified(m)
        self.assert_band(m, c, face, BAND - CUTOUT)
        transform = a.TransformEntity(raw(0, 'transform'), (1, 0, 0, 0, .8, .6, 0, -.6, .8, 30, 40, 50), 1.5,
                                      True, False, False)
        c, face = self.convert(band(1.3), placement=_Placement(transform, 1.))
        self.assertAlmostEqual(self.area(face), 2.25 * (BAND - CUTOUT), delta=1e-4)

    def test_cutouts_at_both_rims(self):
        m = FaceModel(cylinder_surface(RADIUS))
        touched_rim(m, 1.)
        # The lower rim runs the other way round; its cutout is the upper one turned over about the x axis.
        contact, circle = at(m, 3.5, 0.), m.circle(0., RADIUS)
        top, bottom = oblique(m, 3.5, 2., .5), oblique(m, 3.5, .5, -.5)
        ends = {(s, z): at(m, 3.5 + s * .6, v) for s in (-1, 1)
                for z, v in (('high', 2. + .5 * math.cos(.6)), ('low', .5 - .5 * math.cos(.6)))}
        up, length = m.line(ends[-1, 'low'], ends[-1, 'high'])
        down, _ = m.line(ends[1, 'high'], ends[1, 'low'])
        m.loop([(circle, contact, 3.5, contact, 3.5 + TAU, False),
                (bottom, ends[-1, 'low'], -.6, contact, 0., True),
                (up, ends[-1, 'low'], 0., ends[-1, 'high'], length, False),
                (top, ends[-1, 'high'], -.6, ends[1, 'high'], .6, False),
                (down, ends[1, 'high'], 0., ends[1, 'low'], length, False),
                (bottom, contact, 0., ends[1, 'low'], .6, True)])
        c, face = self.qualified(m)
        lower = RADIUS * (1.5 * 1.2 + 2 * math.sin(.6))
        self.assert_band(m, c, face, BAND - CUTOUT - lower, holes=2, points=2)

    def test_the_seam_misses_a_cutout_wider_than_every_gap_between_vertices(self):
        # The largest gap between vertices lies inside the cutout: only as a hole is it known to be in the way.
        m = band(0., half=1.4)
        window(m, lambda z: RADIUS, 1.6, 2.6, 1., 2.)
        window(m, lambda z: RADIUS, 2.8, 4.6, 1., 2.)
        c, face = self.convert(m)
        area = RADIUS * (2. * 2.8 + 4 * math.sin(1.4))
        self.assert_band(m, c, face, BAND - area - RADIUS * 2.8, holes=3)

    def test_two_holes_that_touch_each_other(self):
        m = FaceModel(cylinder_surface(RADIUS))
        full_rim(m, 0., RADIUS, False)
        full_rim(m, 8., RADIUS, True)
        # The lower cutout as before; above it a hole whose bottom is the circle's level at the contact.
        contact = at(m, 1.3, HEIGHT)
        bottom, top = oblique(m, 1.3, HEIGHT + .5, -.5), m.circle(7.5, RADIUS)
        z = HEIGHT + .5 - .5 * math.cos(.5)
        low = {s: at(m, 1.3 + s * .5, z) for s in (-1, 1)}
        high = {s: at(m, 1.3 + s * .5, 7.5) for s in (-1, 1)}
        up, length = m.line(low[-1], high[-1])
        down, _ = m.line(high[1], low[1])
        upper = [(bottom, low[-1], -.5, contact, 0., True), (up, low[-1], 0., high[-1], length, False),
                 (top, high[-1], .8, high[1], 1.8, False), (down, high[1], 0., low[1], length, False),
                 (bottom, contact, 0., low[1], .5, True)]
        m.loop([*cutout(m, contact, 1.3), *upper])
        c, face = self.convert(m)
        above = RADIUS * ((7.5 - HEIGHT - .5) * 1. + math.sin(.5))
        self.assertAlmostEqual(self.area(face), TAU * RADIUS * 8. - CUTOUT - above, delta=1e-5)

    def test_the_seam_crosses_another_hole_when_no_generator_is_free(self):
        for u in (0., 1., 2.2):
            with self.subTest(u=u):
                m = band(u, half=1.5)
                window(m, lambda z: RADIUS, u + 1., u + 6.2, .5, 1.)
                c, face = self.convert(m)
                self.assertTrue(face.isValid())
                area = BAND - RADIUS * (4 * 1.5 + 4 * math.sin(1.5)) - RADIUS * 5.2 * .5
                self.assertAlmostEqual(self.area(face), area, delta=1e-5)
                (record,) = c.periodic_seam_faces
                self.assertEqual((record['holes'], record['holes_on_the_seam'], record['seam_edges'],
                                  len(record['contact_points'])), (2, 1, 2, 1))

    def test_two_cutouts_at_one_rim(self):
        m = two_cutouts(2.5)
        c, face = self.qualified(m)
        self.assert_band(m, c, face, BAND - 2 * CUTOUT, holes=2, points=2)

    def test_a_cutout_that_touches_a_cone_rim(self):
        for u in (0., 1.3, 4.):
            for reversed_face in (False, True):
                with self.subTest(u=u, reversed_face=reversed_face):
                    m, area = cone_band(u)
                    c, face = self.convert(m, reversed_face)
                    self.assert_band(m, c, face, area)
                    self.assertEqual(c.periodic_seam_faces[0]['surface'], 'cone')

    def test_the_closed_parts_are_tried_after_a_default_cut_on_a_vertex_has_failed(self):
        m = band(.4, lower_split=True, split=TAU)
        c, face = self.convert(m)
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(self.area(face), BAND - CUTOUT, delta=1e-5)
        (record,) = c.periodic_seam_faces
        self.assertEqual(len(record['contact_points']), 1)
        self.assertIn('chart seam', record['default_cut_refused'])

    # ------------------------------------------------------------------ what must stay refused or stay as it was

    def test_a_valid_default_cut_goes_before_the_closed_parts(self):
        """It runs through a vertex of the lower rim. The seam clear of it is refused for the loop as stored."""
        c, face = self.convert(band(1.3, lower_split=True, split=4.))
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(self.area(face), BAND - CUTOUT, delta=1e-5)
        (record,) = c.periodic_seam_faces
        self.assertTrue(record['method'].startswith('cylinder chart seam'))
        self.assertEqual(len(c.periodic_seam_refusals), 1)

    def test_a_boundary_that_uses_an_edge_twice_is_left_alone(self):
        m = FaceModel(cylinder_surface(RADIUS))
        full_rim(m, 0., RADIUS, False)
        contact = at(m, 1.3, HEIGHT)
        with_spur(m, contact, 1.3, [(m.circle(HEIGHT, RADIUS), contact, 1.3, contact, 1.3 + TAU, True),
                                    *cutout(m, contact, 1.3)])
        model = m.model()
        c = a.CadQueryConverter(model, backend='occt')
        with mock.patch.object(seams, '_default_cut_face', side_effect=seams._CutRefused('not tried')):
            self.assertIsNone(c._face_of_loops(model.entities[0], _Placement(None, 1.)))
        (refusal,) = c.periodic_seam_refusals
        self.assertNotIn('closed_parts_refused', refusal)
        # The spur is left out by its own recovery, and then the cutout is a hole.
        c, face = self.qualified(m)
        self.assertEqual(len(c.retraced_edge_faces), 1)
        self.assertAlmostEqual(self.area(face), BAND - CUTOUT, delta=1e-5)

    def test_cutouts_that_cross_each_other_are_refused(self):
        for apart in (.5, 1., 1.8):
            for first in range(12):
                with self.subTest(apart=apart, first=first):
                    self.unqualified(start_at(two_cutouts(apart), first), *CROSSING)

    def test_a_tongue_outside_the_rim_is_no_hole(self):
        for u in (0., .4, 1.3, 5.):
            with self.subTest(u=u):
                self.unqualified(tongue(u), 'against the band sense')

    def test_a_cutout_that_crosses_the_rim_is_refused(self):
        """Whichever edge the loop is stored from: that edge decides how the wires of the composed face are joined."""
        for crests in (two_crests, cone_two_crests):
            for first in range(7):
                for rise in (1e-6, 1e-4, .002, .05, .1, .2):
                    with self.subTest(crests=crests.__name__, rise=rise, first=first):
                        self.unqualified(start_at(crests(rise), first), *CROSSING)
                        self.refused(start_at(crests(rise), first))
                # Clear of the rim by a hundredth at the second crest: the same band is right.
                with self.subTest(crests=crests.__name__, first=first):
                    c, face = self.qualified(start_at(crests(-.01), first))
                    self.assertTrue(face.isValid())
                    self.assertEqual(c.periodic_seam_faces[0]['holes'], 1)

    def test_a_cutout_that_crosses_another_hole_is_refused(self):
        for first in range(6):
            for other in range(4):
                with self.subTest(first=first, other=other):
                    m = band(1.3, first=first)
                    window(m, lambda z: RADIUS, 2., 3., 3., 4.)
                    error, c = self.refused(start_at(m, other))
                    self.assertEqual(error.code, 'geometry.face_invalid')
                    self.assertEqual(c.periodic_seam_refusals[0]['closed_parts_refused'], 'two boundary loops touch')

    def test_a_face_without_the_area_of_its_source_loops_is_refused(self):
        with mock.patch.object(seams, '_source_loop_area', return_value=BAND - CUTOUT + 1e-3):
            self.unqualified(band(1.3), 'is not that of the source loops')

    def test_a_cutout_that_touches_the_rim_in_two_vertices_is_refused(self):
        """It parts the band in two; the loop falls apart in more than one way."""
        m = FaceModel(cylinder_surface(RADIUS))
        full_rim(m, 0., RADIUS, False)
        p, q = at(m, 1., HEIGHT), at(m, 2., HEIGHT)
        circle = m.circle(HEIGHT, RADIUS)
        one, two = oblique(m, 1., HEIGHT - SLOPE, SLOPE), oblique(m, 2., HEIGHT - SLOPE, SLOPE)
        dip = at(m, 1.5, HEIGHT - SLOPE + SLOPE * math.cos(.5))
        z = HEIGHT - SLOPE + SLOPE * math.cos(.6)
        right, left, below, beside = at(m, 2.6, z), at(m, .4, z), at(m, 2.6, 2.), at(m, .4, 2.)
        down, d = m.line(right, below)
        up, _ = m.line(beside, left)
        m.loop([(circle, q, 2., p, 1. + TAU, True), (circle, p, 1., q, 2., True),
                (one, p, 0., dip, .5, False), (two, dip, -.5, q, 0., False), (two, q, 0., right, .6, False),
                (down, right, 0., below, d, False), (m.circle(2., RADIUS), beside, .4, below, 2.6, True),
                (up, beside, 0., left, d, False), (one, left, -.6, p, 0., False)])
        self.refused(m)

    def test_a_loop_the_check_accepts_as_stored_is_not_taken_apart(self):
        """A cutout with a corner at the rim: the angles there are clear."""
        m = FaceModel(cylinder_surface(RADIUS))
        full_rim(m, 0., RADIUS, False)
        contact = at(m, 1., HEIGHT)
        left_z = HEIGHT + SLOPE * (math.cos(1.6) - math.cos(1.))
        one, two = (oblique(m, u, HEIGHT - SLOPE * math.cos(1.), SLOPE) for u in (2., 0.))
        right, left, below, beside = at(m, 1.6, left_z), at(m, .4, left_z), at(m, 1.6, 2.), at(m, .4, 2.)
        down, d = m.line(right, below)
        up, _ = m.line(beside, left)
        m.loop([(m.circle(HEIGHT, RADIUS), contact, 1., contact, 1. + TAU, True),
                (two, contact, 1., right, 1.6, False), (down, right, 0., below, d, False),
                (m.circle(2., RADIUS), beside, .4, below, 1.6, True), (up, beside, 0., left, d, False),
                (one, left, .4 - 2., contact, -1., False)])
        c, face = self.convert(m)
        self.assertTrue(face.isValid())
        self.assertTrue(all('contact_points' not in record for record in c.periodic_seam_faces))

    def test_a_mirrored_placement_stays_refused(self):
        mirror = a.TransformEntity(raw(0, 'transform'), (-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5), 1, False, True, False)
        self.refused(band(1.3), placement=_Placement(mirror, 1.))


class SimpleRingTests(unittest.TestCase):
    def test_rings_are_told_by_their_ends_in_any_order(self):
        rings = touching._simple_rings
        self.assertEqual([sorted(r) for r in rings([(0, 0), (0, 1), (2, 0), (1, 2)])], [[0], [1, 2, 3]])
        self.assertIsNone(rings([(0, 1), (1, 2)]))
        self.assertEqual(rings([(0, 0)]), [[0]])


if __name__ == '__main__':
    unittest.main()
