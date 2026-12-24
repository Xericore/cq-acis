"""Cylinder faces whose holes need a place in the chart of their support.

A boundary that crosses the chart seam with holes one period away from it, and
two complete rims with holes between them (a cross hole, a keyway, a window).
"""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from test_m4_geometry import raw, cone

N, R = a.NULL_REF, a.EntityRef
RADIUS = 2.0


def point(u, z):
    return a.Vec3(RADIUS * math.cos(u), RADIUS * math.sin(u), z)


def circle(index, z):
    return a.EllipseCurveEntity(raw(index, 'ellipse-curve'), N, a.Vec3(0, 0, z),
                                a.Vec3(0, 0, 1), a.Vec3(RADIUS, 0, 0), 1., None)


def cylinder_face(rings, *, reversed_face=False):
    """A radius-two cylinder face from loop descriptions, in the order given.

    ``('box', (u0, u1, z0, z1), counterclockwise)`` is a UV rectangle and
    ``('rim', z, angle, forward)`` a complete circle with its vertex at
    ``angle``. Directions are as seen from outside the cylinder.
    """
    surface = cone(major_axis=a.Vec3(RADIUS, 0, 0), reference_radius=RADIUS,
                   parameter_scale=RADIUS, sin_half_angle=0., cos_half_angle=1.)
    first = 2
    entries = [a.FaceEntity(raw(0, 'face'), N, N, R(first), N, N, R(1), reversed_face, False, None),
               replace(surface, raw=raw(1, 'cone-surface')), *([None] * len(rings))]

    def vertex(xyz):
        i = len(entries)
        entries.extend([a.VertexEntity(raw(i, 'vertex'), N, N, R(i + 1)),
                        a.PointEntity(raw(i + 1, 'point'), N, xyz)])
        return R(i)

    def close(loop_index, next_loop, order):
        for j, (i, sense) in enumerate(order):
            entries[i] = a.CoedgeEntity(raw(i, 'coedge'), N, R(order[(j + 1) % len(order)][0]),
                                        R(order[j - 1][0]), N, R(i + 1), sense, R(loop_index), N)
        entries[loop_index] = a.LoopEntity(raw(loop_index, 'loop'), N, next_loop,
                                           R(order[0][0]), R(0))

    def box(loop_index, next_loop, bounds, counterclockwise):
        u0, u1, z0, z1 = bounds
        corners = [point(u0, z0), point(u1, z0), point(u1, z1), point(u0, z1)]
        refs = [vertex(xyz) for xyz in corners]
        # Bottom arc, right line, top arc, left line; each edge runs towards
        # larger u or z, so the counterclockwise loop reverses the last two.
        order = []
        for start, end, z, sense in ((0, 1, z0, False), (1, 2, None, False),
                                     (3, 2, z1, True), (0, 3, None, True)):
            i = len(entries)
            if z is None:
                span = corners[end] - corners[start]
                curve = a.StraightCurveEntity(raw(i + 2, 'straight-curve'), N,
                                              corners[start], span.normalized(), None)
                first_parameter, last_parameter = 0., span.magnitude
            else:
                curve, first_parameter, last_parameter = circle(i + 2, z), u0, u1
            entries.extend([None, a.EdgeEntity(raw(i + 1, 'edge'), N, refs[start], first_parameter,
                                               refs[end], last_parameter, R(i), R(i + 2), False, None),
                            curve])
            order.append((i, sense))
        if not counterclockwise:
            order = [(i, not sense) for i, sense in reversed(order)]
        close(loop_index, next_loop, order)

    def rim(loop_index, next_loop, z, angle, forward):
        ref = vertex(point(angle, z))
        i = len(entries)
        entries.extend([None, a.EdgeEntity(raw(i + 1, 'edge'), N, ref, angle, ref,
                                           angle + 2 * math.pi, R(i), R(i + 2), False, None),
                        circle(i + 2, z)])
        close(loop_index, next_loop, [(i, not forward)])

    for position, (kind, *arguments) in enumerate(rings):
        next_loop = R(first + position + 1) if position + 1 < len(rings) else N
        (box if kind == 'box' else rim)(first + position, next_loop, *arguments)
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entries))


def patch(outer, holes, *, hole_first=False, reversed_face=False):
    """A patch bounded by UV rectangles ``(u0, u1, z0, z1)``, with holes.

    Seen from outside the cylinder, the boundary runs counterclockwise and the
    holes clockwise. A face reversed against its surface carries them the other
    way round. ``hole_first`` lists the holes before the boundary.
    """
    rings = [('box', outer, not reversed_face),
             *(('box', hole, reversed_face) for hole in holes)]
    if hole_first:
        rings = rings[1:] + rings[:1]
    return cylinder_face(rings, reversed_face=reversed_face)


def band(bottom, top, holes, *, order=None, reversed_face=False, rim_angle=.3):
    """Two complete rims at heights ``bottom`` and ``top`` and holes between them.

    The face lies to the left of its boundary seen from outside: the bottom
    rim runs towards larger u and the top rim back. ``order`` permutes the
    loops (the rims are 0 and 1).
    """
    rings = [('rim', bottom, rim_angle, not reversed_face),
             ('rim', top, rim_angle + 1., reversed_face),
             *(('box', hole, reversed_face) for hole in holes)]
    if order is not None:
        rings = [rings[index] for index in order]
    return cylinder_face(rings, reversed_face=reversed_face)


def area(box):
    u0, u1, z0, z1 = box
    return RADIUS * (u1 - u0) * (z1 - z0)


# The boundary crosses the chart seam (u = 0). One hole lies on each side of
# the seam, so whichever period the boundary is placed in, one hole starts a
# whole period away from it.
OUTER = (-.6, .9, 0., 6.)
HOLES = ((.2, .5, 2., 3.), (-.4, -.2, 4., 5.))


class PeriodicPatchTests(unittest.TestCase):
    def convert(self, source):
        converter = a.CadQueryConverter(source)
        return converter, converter._face(source.entities[0], _Placement(None, 1.))

    def test_holes_on_both_sides_of_the_seam_stay_inside_the_boundary(self):
        from OCP.BRep import BRep_Tool
        expected = area(OUTER) - sum(map(area, HOLES))
        for hole_first in (False, True):
            for reversed_face in (False, True):
                with self.subTest(hole_first=hole_first, reversed_face=reversed_face):
                    source = patch(OUTER, HOLES, hole_first=hole_first,
                                   reversed_face=reversed_face)
                    converter, face = self.convert(source)
                    self.assertTrue(face.isValid())
                    self.assertAlmostEqual(face.Area(), expected, delta=1e-6)
                    self.assertEqual(len(face.Wires()), 3)
                    self.assertEqual(len(face.Edges()), 12)
                    (record,) = converter.periodic_patch_faces
                    self.assertEqual(record['face'], 0)
                    # Loops are numbered from 2 in the order the face lists them.
                    outer, holes = (4, (2, 3)) if hole_first else (2, (3, 4))
                    self.assertEqual(record['outer_loop'], outer)
                    self.assertEqual([abs(move['periods']) for move in record['moved']], [1])
                    self.assertIn(record['moved'][0]['loop'], holes)
                    # Nothing but the chart position changed: every saved
                    # vertex is still a vertex, within the model tolerance.
                    for entry in source.entities:
                        if isinstance(entry, a.PointEntity):
                            location = (entry.location.x, entry.location.y, entry.location.z)
                            self.assertTrue(any(math.dist(v.toTuple(), location) < converter.tolerance
                                                for v in face.Vertices()))
                    self.assertTrue(all(
                        BRep_Tool.Tolerance_s(e.wrapped) <= math.nextafter(converter.tolerance, math.inf)
                        for e in face.Edges()))
                    self.assertEqual(source, source.to_native().to_model())

    def test_hole_listed_before_the_boundary_needs_no_move(self):
        outer, hole = (.5, 2., 0., 6.), (1., 1.5, 2., 3.)
        for reversed_face in (False, True):
            with self.subTest(reversed_face=reversed_face):
                converter, face = self.convert(patch(outer, (hole,), hole_first=True,
                                                     reversed_face=reversed_face))
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), area(outer) - area(hole), delta=1e-6)
                # Every loop is built in its source sense, whichever comes first, so the face needs no patch.
                self.assertEqual(converter.periodic_patch_faces, [])

    def test_boundary_first_in_its_own_period_is_built_as_before(self):
        outer, hole = (.5, 2., 0., 6.), (1., 1.5, 2., 3.)
        converter, face = self.convert(patch(outer, (hole,)))
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), area(outer) - area(hole), delta=1e-6)
        self.assertEqual(converter.periodic_patch_faces, [])

    def test_hole_outside_every_period_of_the_boundary_is_still_refused(self):
        for hole in ((2., 2.5, 2., 3.), (.2, .5, 7., 8.)):
            with self.subTest(hole=hole):
                source = patch(OUTER, (hole,))
                converter = a.CadQueryConverter(source)
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter._face(source.entities[0], _Placement(None, 1.))
                self.assertEqual(caught.exception.code, 'geometry.face_invalid')
                self.assertEqual(converter.periodic_patch_faces, [])


class RimsWithHolesTests(unittest.TestCase):
    """Two complete rims with holes: a cross hole, a keyway, a window."""

    BOTTOM, TOP = 0., 6.

    def convert(self, source):
        converter = a.CadQueryConverter(source)
        return converter, converter._face(source.entities[0], _Placement(None, 1.))

    def whole(self):
        return RADIUS * 2 * math.pi * (self.TOP - self.BOTTOM)

    def check(self, source, holes, *, turned):
        from OCP.BRep import BRep_Tool
        # Test the upstream builder directly. The complete converter first
        # attempts the qualified periodic seam, which may build the same
        # face or refuse an inconsistent boundary without reinterpreting it.
        converter = a.CadQueryConverter(source)
        source_face = source.entities[0]
        assert isinstance(source_face, a.FaceEntity)
        surface = converter._resolve_geometry(source_face.surface)
        assert isinstance(surface, a.ConeSurfaceEntity)
        loops = converter._linked_entities(source_face.loop, a.LoopEntity, 'next_loop', context='test')
        face = converter._cone_band_with_holes(source_face, surface, loops, _Placement(None, 1.))
        assert face is not None
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), self.whole() - sum(map(area, holes)), delta=1e-6)
        (record,) = converter.revolution_hole_faces
        self.assertEqual(record['face'], 0)
        self.assertEqual(len(record['rim_loops']), 2)
        self.assertEqual(len(record['hole_loops']), len(holes))
        self.assertEqual(record['chart_turn'] != 0., turned)
        # The saved corners of every hole are vertices of the face, and no
        # edge was given more than the model tolerance.
        corners = [point(u, z) for u0, u1, z0, z1 in holes for u in (u0, u1) for z in (z0, z1)]
        for corner in corners:
            self.assertTrue(any(math.dist(v.toTuple(), (corner.x, corner.y, corner.z))
                                < converter.tolerance for v in face.Vertices()))
        self.assertTrue(all(
            BRep_Tool.Tolerance_s(e.wrapped) <= math.nextafter(converter.tolerance, math.inf)
            for e in face.Edges()))
        # Measuring chart turns must not leave UV records behind.
        self.assertEqual(converter.pcurve_count, 4 * len(holes))
        self.assertEqual(source, source.to_native().to_model())
        return converter, face

    def test_hole_away_from_the_seam_is_added_to_the_rims(self):
        hole = (1., 1.5, 2., 3.)
        for reversed_face in (False, True):
            for order in (None, (2, 0, 1), (0, 2, 1)):
                with self.subTest(reversed_face=reversed_face, order=order):
                    self.check(band(self.BOTTOM, self.TOP, (hole,), order=order,
                                    reversed_face=reversed_face), (hole,), turned=False)

    def test_chart_is_turned_when_a_hole_lies_across_the_seam(self):
        # The seam of the saved chart (u = 0) runs through the first hole.
        for holes in (((-.4, .5, 2., 3.),), ((-.4, .5, 2., 3.), (2., 2.6, 1., 5.)),
                      # Wider than half the circumference, as a slot can be.
                      ((-2., 2., 2., 4.),)):
            for reversed_face in (False, True):
                with self.subTest(holes=holes, reversed_face=reversed_face):
                    self.check(band(self.BOTTOM, self.TOP, holes, reversed_face=reversed_face),
                               holes, turned=True)

    def test_hole_direction_is_read_from_the_chart(self):
        # A hole saved the wrong way round for the sense of its face still
        # bounds a hole: the rims leave no other reading.
        hole = (1., 1.5, 2., 3.)
        source = cylinder_face([('rim', self.BOTTOM, .3, True), ('rim', self.TOP, 1.3, False),
                                ('box', hole, True)])
        self.check(source, (hole,), turned=False)

    def test_ring_of_holes_leaves_room_for_the_seam_between_two_of_them(self):
        holes = tuple((start, start + .9, 2., 3.) for start in (0., 1., 2., 3., 4., 5.3))
        self.check(band(self.BOTTOM, self.TOP, holes), holes, turned=True)

    def test_holes_all_round_are_left_to_the_seam_that_crosses_one(self):
        # Every generator of the cylinder meets one of the two holes: this construction has no place for its seam.
        holes = ((0., 3.5, 1., 2.), (3., 6.5, 3., 4.))
        converter, face = self.convert(band(self.BOTTOM, self.TOP, holes))
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), self.whole() - sum(map(area, holes)), delta=1e-6)
        self.assertEqual(converter.revolution_hole_faces, [])
        (record,) = converter.periodic_seam_faces
        self.assertEqual((record['holes'], record['holes_on_the_seam'], record['seam_edges']), (2, 1, 2))

    def test_a_hole_of_a_full_turn_or_past_a_rim_is_still_refused(self):
        closed = ((0., 2 * math.pi - 1e-9, 2., 3.),)
        past = ((1., 1.5, 5., 7.),)
        for holes in (closed, past):
            with self.subTest(holes=holes):
                source = band(self.BOTTOM, self.TOP, holes)
                converter = a.CadQueryConverter(source)
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter._face(source.entities[0], _Placement(None, 1.))
                self.assertEqual(caught.exception.code, 'geometry.face_invalid')
                self.assertEqual(converter.revolution_hole_faces, [])
                # A face that is not built leaves nothing behind: the counters
                # stand where the first attempt on all loops left them.
                self.assertEqual(converter.pcurve_count, 2 + 4 * len(holes))
                self.assertEqual(converter.analytic_trim_faces, [])
                self.assertEqual(converter.periodic_seam_faces, [])

    def test_faces_the_older_constructions_build_are_left_alone(self):
        source = band(self.BOTTOM, self.TOP, ())
        converter, face = self.convert(source)
        self.assertTrue(face.isValid())
        self.assertAlmostEqual(face.Area(), self.whole(), delta=1e-6)
        self.assertEqual(converter.revolution_hole_faces, [])
        self.assertEqual(converter.periodic_patch_faces, [])


if __name__ == '__main__':
    unittest.main()
