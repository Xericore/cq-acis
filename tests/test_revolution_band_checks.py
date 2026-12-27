"""The trim checks of a cylinder or cone band between two full circles.

Such a band is cut from its surface at two constant heights, so an isocircle bounds the face in place of each
source circle. These tests pin the row that records how far the two are apart. The expected distances come from
the source records and the finished face, by plain vector arithmetic, not from the UV curves of the check.

A rim of a circular cylinder that such a cut would miss by more than the model resolution keeps its source circle
instead. A plane beside it keeps that circle too, so the tests of this rule convert whole closed shells.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cq_acis as a
from cq_acis.cadquery import _Placement
from test_m4_followup import bounded_face, ellipse
from test_m4_geometry import cone
from test_m4_topology import raw
from test_periodic_patches import band as holed_band
from test_tolerant_revolution_faces import cylinder, tilted_band, tilted_rim

RADIUS, HEIGHT, SLOPE = 2., 5., .75
PLAIN = _Placement(None, 1.)
ROW_KEYS = {"loop", "coedge", "pcurve", "max_deviation_mm", "tolerance_mm", "source_edge_bound"}
RIMS = {3: 2, 9: 8}  # coedge: loop, as numbered by bounded_face


def placement(*matrix, scale=1., reflected=False):
    return _Placement(a.TransformEntity(raw(0, "transform"), matrix, 1., True, reflected, False), scale)


PLACEMENTS = {
    "none": PLAIN,
    "turned, moved and scaled": placement(0, 1, 0, 0, 0, 1, 1, 0, 0, 300, -40, 7, scale=2.),
    "mirrored": placement(-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5, reflected=True),
    "mirrored along the axis": placement(1, 0, 0, 0, 1, 0, 0, 0, -1, 3, 4, 5, reflected=True),
}


def small_cone(**changes):
    return cone(major_axis=a.Vec3(RADIUS, 0, 0), reference_radius=RADIUS, parameter_scale=RADIUS, **changes)


# name: (surface, radius of the upper rim). A negative cosine turns the frame of the built surface over.
SURFACES = {
    "cylinder": (cylinder(RADIUS), RADIUS),
    "cylinder, negative cosine": (replace(cylinder(RADIUS), cos_half_angle=-1.), RADIUS),
    "cone": (small_cone(), RADIUS + SLOPE * HEIGHT),
    "cone, negative cosine": (small_cone(cos_half_angle=-.8), RADIUS - SLOPE * 1.),
    "cone, negative sine": (small_cone(sin_half_angle=-.6), RADIUS - SLOPE * 1.),
    "cone, both negative": (small_cone(sin_half_angle=-.6, cos_half_angle=-.8), RADIUS + SLOPE * HEIGHT),
}


def circle(height, radius, *, start=0., up=True, ratio=1., x=0.):
    """A full circle about the z axis whose parameter 0 lies at the angle ``start``."""
    return ellipse(a.Vec3(x, 0, height), a.Vec3(0, 0, 1 if up else -1), radius, ratio,
                   major=a.Vec3(math.cos(start), math.sin(start), 0))


def band(name="cylinder", *, start=0., swap=False, turn=False):
    """A band with an exact lower and upper rim: ``swap`` lists the upper one first, ``turn`` turns both rims."""
    surface, upper = SURFACES[name]
    height = HEIGHT if upper >= RADIUS else 1.
    rims = [circle(0., RADIUS, start=start, up=not turn), circle(height, upper, start=start + 1., up=turn)]
    return bounded_face(surface, rims[::-1] if swap else rims)


def change(source, index, **values):
    entries = list(source.entities)
    entries[index] = replace(entries[index], **values)
    return replace(source, entities=tuple(entries))


def reversed_edges(source, first=0.):
    """The same rims on reversed edges, their saved interval starting at ``first``."""
    for edge in (4, 10):
        curve = source.entities[edge + 3]
        source = change(source, edge, reversed=True, start_parameter=first, end_parameter=first + 2 * math.pi)
        source = change(source, edge + 2, location=curve.evaluate(-first))
    return source


def convert(source, placed=PLAIN):
    converter = a.CadQueryConverter(source, backend="occt")
    face = converter._face(source.entities[0], placed)
    assert face.isValid()
    return converter, face


def rims_of(face):
    """Centre, axis and radius of every circular edge of the finished face."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.GeomAbs import GeomAbs_Circle
    found = []
    for edge in face.Edges():
        curve = BRepAdaptor_Curve(edge.wrapped)
        if curve.GetType() == GeomAbs_Circle:
            built = curve.Circle()
            found.append((a.Vec3(*built.Location().Coord()), a.Vec3(*built.Axis().Direction().Coord()),
                          built.Radius()))
    return found


def slanted(height, off, *, radius=RADIUS, middle=False, up=False):
    """(circle, normal of its plane toward +z): tilted so that a cut at the height of its first point is ``off`` away.

    The first point is the highest one, or with ``middle`` one half way between the highest and the lowest.
    """
    tilt = math.asin(off / radius / (1 if middle else 2))
    high, side = a.Vec3(math.cos(tilt), 0, math.sin(tilt)), a.Vec3(0, 1, 0)
    normal = high.cross(side)
    return (ellipse(a.Vec3(0, 0, height), normal if up else normal * -1., radius, major=side if middle else high),
            normal)


def closed_body(rims, faces, matrix=None):
    """A body of one shell. ``rims`` are full circles; a face is (surface, reversed, ((rim, coedge reversed), ...))."""
    ref, null = a.EntityRef, a.NULL_REF
    entries = [None] * 3

    def add(make):
        entries.append(None)
        entries[-1] = make(len(entries) - 1)
        return len(entries) - 1

    edges, uses = [], [[] for _ in rims]
    for rim in rims:
        curve = add(lambda i: replace(rim, raw=raw(i, "ellipse-curve")))
        point = add(lambda i: a.PointEntity(raw(i, "point"), null, rim.evaluate(0)))
        vertex = add(lambda i: a.VertexEntity(raw(i, "vertex"), null, ref(i + 1), ref(point)))
        edges.append(add(lambda i: a.EdgeEntity(raw(i, "edge"), null, ref(vertex), 0., ref(vertex), 2 * math.pi, null,
                                                ref(curve), False, None)))
    numbers = [add(lambda i: None) for _ in faces]
    for number, following, (surface, face_reversed, boundary) in zip(numbers, [*numbers[1:], None], faces):
        support = add(lambda i: replace(surface, raw=raw(i, surface.raw.type_name)))
        loops = [add(lambda i: None) for _ in boundary]
        for loop, after, (rim, turned) in zip(loops, [*loops[1:], None], boundary):
            coedge = add(lambda i: a.CoedgeEntity(raw(i, "coedge"), null, ref(i), ref(i), null, ref(edges[rim]), turned,
                                                  ref(loop), null))
            uses[rim].append(coedge)
            entries[loop] = a.LoopEntity(raw(loop, "loop"), null, null if after is None else ref(after), ref(coedge),
                                         ref(number))
        entries[number] = a.FaceEntity(raw(number, "face"), null, null if following is None else ref(following),
                                       ref(loops[0]), ref(2), null, ref(support), face_reversed, False, None)
    for one, other in uses:
        entries[one] = replace(entries[one], partner_coedge=ref(other))
        entries[other] = replace(entries[other], partner_coedge=ref(one))
    placed = null
    if matrix is not None:
        placed = ref(add(lambda i: a.TransformEntity(raw(i, "transform"), matrix, 1., True, False, False)))
    entries[0] = a.BodyEntity(raw(0, "body"), null, ref(1), null, placed)
    entries[1] = a.LumpEntity(raw(1, "lump"), null, null, ref(2), ref(0))
    entries[2] = a.ShellEntity(raw(2, "shell"), null, null, null, ref(numbers[0]), null, ref(1))
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entries))


def plane(height, normal):
    return a.PlaneSurfaceEntity(raw(0, "plane-surface"), a.NULL_REF, a.Vec3(0, 0, height), normal,
                                normal.cross(a.Vec3(0, 1, 0)).normalized(), False, None, None)


def drum(rims, *, cosine=1., matrix=None):
    """A solid cylinder between two planes, a band between each two of ``rims`` (from ``slanted``, the first one up)."""
    circles, normals = zip(*rims)
    surface, last = replace(cylinder(RADIUS), cos_half_angle=cosine), len(rims) - 1
    faces = [(plane(circles[0].center.z, normals[0] * -1.), False, ((0, True),))]
    faces += [(surface, cosine < 0, ((i, i > 0), (i + 1, False))) for i in range(last)]
    faces += [(plane(circles[last].center.z, normals[last]), False, ((last, True),))]
    return closed_body(circles, faces, matrix)


def tube(off, *, middle=False, cosine=1., matrix=None):
    """A tube of radii 2 and 3 mm: its inner band looks toward the axis, so the face is reversed."""
    circles, normals = zip(*(slanted(height, off * radius / RADIUS, radius=radius, middle=middle, up=height == 0)
                             for radius in (RADIUS, 3.) for height in (0., HEIGHT)))
    inner, outer = (replace(cylinder(radius), cos_half_angle=cosine) for radius in (RADIUS, 3.))
    return closed_body(circles, [
        (plane(0., normals[0] * -1.), False, ((2, True), (0, False))),
        (plane(HEIGHT, normals[1]), False, ((3, True), (1, False))),
        (outer, cosine < 0, ((2, False), (3, False))), (inner, cosine > 0, ((0, True), (1, True)))], matrix)


def with_tolerant_rim(model, rim, saved):
    """``model`` with the edge of ``rim`` and its two coedges as tolerant records (ASM 22300) of the bound ``saved``."""
    entries, null = list(model.entities), a.NULL_REF
    edge = [entry for entry in entries if isinstance(entry, a.EdgeEntity)][rim]
    uses = [entry for entry in entries if isinstance(entry, a.CoedgeEntity) and entry.edge.index == edge.index]
    for use in uses:
        interval = (-2 * math.pi, 0.) if use.reversed else (0., 2 * math.pi)
        entries[use.index] = raw(use.index, "tcoedge-coedge", (
            null, use.next_coedge, use.previous_coedge, use.partner_coedge, use.edge,
            b"\x0a" if use.reversed else b"\x0b", use.loop, 0, null, *interval, null, 0, "null_curve"))
    entries[edge.index] = raw(edge.index, "tedge-edge", (
        null, edge.start_vertex, 0., edge.end_vertex, 2 * math.pi, a.EntityRef(uses[0].index), edge.curve, b"\x0b",
        "tangent", saved, 21800))
    return replace(model, entities=tuple(entries), metadata=replace(model.metadata, save_version=22300))


def source_distance(converter, coedge, face, placed=PLAIN):
    """The largest distance of the saved circle of ``coedge`` from the edge that bounds ``face`` there."""
    curve = converter.model.entities[coedge + 4]  # numbered by bounded_face
    points = [placed.point_vector(curve.evaluate(2 * math.pi * i / 720)) for i in range(720)]

    def away(center, axis, radius):
        worst = 0.
        for point in points:
            relative = point - center
            axial = relative.dot(axis)
            worst = max(worst, math.hypot(axial, (relative - axis * axial).magnitude - radius))
        return worst

    return min(away(*rim) for rim in rims_of(face))


class BandRowTests(unittest.TestCase):
    def check_exact(self, source, placed=PLAIN):
        converter, face = convert(source, placed)
        self.assertEqual({row["coedge"]: row["loop"] for row in converter.pcurve_checks}, RIMS)
        self.assertEqual(len(converter.pcurve_checks), 2)
        for row in converter.pcurve_checks:
            self.assertEqual(set(row), ROW_KEYS)
            self.assertIsNone(row["pcurve"])
            self.assertIsNone(row["source_edge_bound"])
            self.assertEqual(row["tolerance_mm"], 1e-6)
            self.assertLess(row["max_deviation_mm"], 1e-11)
        return converter, face

    def test_each_rim_of_a_cylinder_or_cone_band_gets_one_row(self):
        for name in SURFACES:
            for face_reversed in (False, True):
                with self.subTest(name=name, face_reversed=face_reversed):
                    self.check_exact(change(band(name), 0, reversed=face_reversed))

    def test_the_direction_of_the_source_curve_does_not_matter(self):
        for name in SURFACES:
            for swap in (False, True):
                for turn in (False, True):
                    source = band(name, swap=swap, turn=turn)
                    with self.subTest("loops", name=name, swap=swap, turn=turn):
                        self.check_exact(source)
                    with self.subTest("coedges", name=name, swap=swap, turn=turn):
                        self.check_exact(change(change(source, 3, reversed=True), 9, reversed=True))
                    with self.subTest("edges", name=name, swap=swap, turn=turn):
                        self.check_exact(reversed_edges(source, .7))

    def test_a_circle_may_start_anywhere_on_the_chart(self):
        starts = [quarter * math.pi / 2 + offset for quarter in range(5) for offset in (-1e-9, 0., 1e-9)]
        starts += [-math.pi / 4, 7 * math.pi / 4, 3 * math.pi / 4, 2.5]
        for name in ("cylinder", "cone", "cone, negative cosine"):
            for turn in (False, True):
                for start in starts:
                    with self.subTest(name=name, turn=turn, start=start):
                        self.check_exact(band(name, start=start, turn=turn))

    def test_a_placement_may_turn_scale_or_mirror_the_band(self):
        for name in SURFACES:
            for label, placed in PLACEMENTS.items():
                with self.subTest(name=name, placement=label):
                    self.check_exact(band(name, start=6.2), placed)

    def test_an_elliptic_cylinder_band_gets_its_rows_too(self):
        surface = replace(cylinder(RADIUS), ratio=.5)
        self.check_exact(bounded_face(surface, [circle(0., RADIUS, ratio=.5), circle(5., RADIUS, up=False, ratio=.5)]))


class BandDeviationTests(unittest.TestCase):
    def rows(self, source, placed=PLAIN):
        converter, face = convert(source, placed)
        rows = {row["coedge"]: row for row in converter.pcurve_checks}
        self.assertEqual((sorted(rows), len(converter.pcurve_checks)), ([3, 9], 2))
        self.assertLess(rows[3]["max_deviation_mm"], 1e-11)
        self.assertEqual({row["tolerance_mm"] for row in rows.values()}, {1e-6})
        return rows, {coedge: source_distance(converter, coedge, face, placed) for coedge in rows}

    def test_a_tilted_rim_within_the_limit_reports_the_distance_of_the_cut(self):
        # The circle's two extreme heights are 8e-7 mm apart; the band is cut at the height of its first point.
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), tilted_rim(RADIUS, HEIGHT, 2e-7)])
        rows, measured = self.rows(source)
        self.assertAlmostEqual(rows[9]["max_deviation_mm"], 8e-7, delta=1e-10)
        self.assertAlmostEqual(measured[9], 8e-7, delta=1e-10)

    def test_a_tilted_rim_beyond_the_limit_keeps_its_source_circle(self):
        # The heights are 4e-6 mm apart: the level cut would miss the circle by that much.
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), tilted_rim(RADIUS, HEIGHT, 1e-6)])
        converter, face = convert(source)
        self.assertLess(source_distance(converter, 9, face), 1e-11)
        record, = converter.periodic_seam_faces
        self.assertLessEqual(record["max_deviation_mm"], 1e-8)
        self.assertEqual(record["tolerance_mm"], 1e-6)
        # That construction attaches a UV curve to each circle, and the check of it writes the row.
        self.assertEqual([row["coedge"] for row in converter.pcurve_checks], [3, 9])
        for row in converter.pcurve_checks:
            self.assertLessEqual(row["max_deviation_mm"], 1e-8)

    def test_a_tolerant_tilted_rim_keeps_its_source_circle_too(self):
        # The saved bound (7.7e-4 mm) would admit the level cut; it is not the limit of the cut.
        from test_tolerant_revolution_faces import make_tolerant
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), tilted_rim(RADIUS, HEIGHT, 1e-6)])
        source = replace(source, metadata=replace(source.metadata, save_version=22300))
        converter, face = convert(make_tolerant(source, 8, 7.7e-4))
        self.assertLess(source_distance(converter, 9, face), 1e-11)
        self.assertEqual(len(converter.periodic_seam_faces), 1)
        self.assertEqual([row["coedge"] for row in converter.pcurve_checks], [3, 9])
        for row in converter.pcurve_checks:
            self.assertLessEqual(row["max_deviation_mm"], 1e-8)

    def test_a_circle_of_another_radius_reports_the_radial_distance(self):
        for name in ("cylinder", "cone"):
            surface, upper = SURFACES[name]
            for miss in (3e-7, -5e-6, 5e-4, -5e-4):
                with self.subTest(name=name, miss=miss):
                    rows, measured = self.rows(bounded_face(
                        surface, [circle(0., RADIUS), circle(HEIGHT, upper + miss, start=2., up=False)]))
                    self.assertAlmostEqual(rows[9]["max_deviation_mm"], abs(miss), delta=1e-10)
                    self.assertAlmostEqual(measured[9], abs(miss), delta=1e-10)

    def test_a_row_is_never_smaller_than_the_distance_to_the_built_edge(self):
        # Moved off the axis or slightly elliptic, the source runs at another speed than the isocircle.
        for label, values in (("moved", dict(x=4e-6)), ("elliptic", dict(ratio=1 - 2e-6)),
                              ("both", dict(x=3e-6, ratio=1 - 1e-6))):
            for start in (0., .6, math.pi / 2, 4.):
                for placement_name, placed in PLACEMENTS.items():
                    with self.subTest(label, start=start, placement=placement_name):
                        rim = circle(HEIGHT, RADIUS, start=start, up=False, **values)
                        rows, measured = self.rows(bounded_face(cylinder(RADIUS), [circle(0., RADIUS), rim]), placed)
                        self.assertGreater(measured[9], 1e-6)
                        self.assertGreaterEqual(rows[9]["max_deviation_mm"], measured[9] - 1e-10)
                        self.assertLessEqual(rows[9]["max_deviation_mm"], 2 * measured[9] + 1e-10)

    def test_a_maximum_the_kernel_stops_short_of_is_still_reported(self):
        # GeomLib_CheckCurveOnSurface alone reports 0.5 % less than the distance of this circle to the built edge.
        surface, upper = SURFACES["cone, negative cosine"]
        rim = ellipse(a.Vec3(3.8527255145447785e-07, -1.4591098003690183e-06, 1.),
                      a.Vec3(-4.0259119239440024e-07, 9.120091251571563e-07, -0.9999999999995031), 1.,
                      0.9999988071577711,
                      major=a.Vec3(-0.04161689722123683, -1.249310451320625, -1.1226279354831203e-06))
        self.assertAlmostEqual(upper, 1.25)
        rows, measured = self.rows(bounded_face(surface, [circle(0., RADIUS), rim]),
                                   PLACEMENTS["turned, moved and scaled"])
        self.assertGreater(measured[9], 1e-6)
        self.assertGreaterEqual(rows[9]["max_deviation_mm"], .9995 * measured[9])


class TiltedRimShellTests(unittest.TestCase):
    """Closed shells whose rims are tilted by a hair: a level cut of the band would leave a gap to the next face."""

    LEVEL, KEPT = (.5e-6, .9e-6), (1.05e-6, 1.2e-6, 3e-6, 5e-6, 9e-6, 1.1e-5, 1e-4)
    MATRICES = {
        "none": None,
        "turned and moved": (0, 1, 0, 0, 0, 1, 1, 0, 0, 300, -40, 7),
        "mirrored": (-1, 0, 0, 0, 1, 0, 0, 0, 1, 3, 4, 5),
        "mirrored along the axis": (1, 0, 0, 0, 1, 0, 0, 0, -1, 3, 4, 5),
        "turned and mirrored": (0, 1, 0, 0, 0, 1, -1, 0, 0, 300, -40, 7),
    }

    def solid(self, model):
        converter = a.CadQueryConverter(model, backend="occt")
        shape, = converter.convert()
        self.assertTrue(shape.isValid())
        self.assertEqual(len(shape.Solids()), 1)
        return converter, shape

    def for_each_variant(self, check):
        for off in (*self.LEVEL, *self.KEPT):
            for middle in (False, True):
                for cosine in (1., -1.):
                    for label, matrix in self.MATRICES.items():
                        with self.subTest(off=off, middle=middle, cosine=cosine, placement=label):
                            check(off, middle, dict(cosine=cosine, matrix=matrix))

    def check_volume(self, shape, volume, off):
        # The planes cut the axis at the centres of the circles, so the tilt does not change the volume. A level cut
        # at the first point does, by up to 1e-7 of it; the integration over the fitted UV curves is good to 2e-9.
        self.assertAlmostEqual(shape.Volume() / volume, 1., delta=5e-9 if off in self.KEPT else 2e-7)

    def test_a_cylinder_between_two_planes_closes_with_one_or_both_rims_tilted(self):
        def check(off, middle, options):
            for tilted in ((0,), (1,), (0, 1)):
                converter, shape = self.solid(drum([
                    slanted(height, off if i in tilted else 0., middle=middle, up=i == 0)
                    for i, height in enumerate((0., HEIGHT))], **options))
                self.check_volume(shape, math.pi * RADIUS ** 2 * HEIGHT, off)
                self.assertEqual(len(converter.periodic_seam_faces), off in self.KEPT)

        self.for_each_variant(check)

    def test_two_bands_that_share_a_tilted_rim_close(self):
        def check(off, middle, options):
            _, shape = self.solid(drum([slanted(0., 0., up=True), slanted(HEIGHT, off, middle=middle),
                                        slanted(9., 0.)], **options))
            self.check_volume(shape, math.pi * RADIUS ** 2 * 9, off)

        self.for_each_variant(check)

    def test_a_reversed_band_with_tilted_rims_closes(self):
        def check(off, middle, options):
            _, shape = self.solid(tube(off, middle=middle, **options))
            self.check_volume(shape, math.pi * (9 - RADIUS ** 2) * HEIGHT, off)

        self.for_each_variant(check)

    def test_a_tolerant_tilted_rim_closes(self):
        for saved in (2e-6, 7.7e-4):
            for off in (*self.LEVEL, *self.KEPT):
                for label in ("none", "turned and moved"):
                    with self.subTest(saved=saved, off=off, placement=label):
                        model = drum([slanted(0., 0., up=True), slanted(HEIGHT, off)], matrix=self.MATRICES[label])
                        _, shape = self.solid(with_tolerant_rim(model, 1, saved))
                        self.check_volume(shape, math.pi * RADIUS ** 2 * HEIGHT, off)

    def test_a_ring_far_thinner_than_its_radius_closes(self):
        for gap in (1e-3, 2e-5):
            for label, matrix in self.MATRICES.items():
                with self.subTest(gap=gap, placement=label):
                    _, shape = self.solid(drum([slanted(0., 0., up=True), slanted(gap, 5e-6)], matrix=matrix))
                    self.assertAlmostEqual(shape.Volume() / (math.pi * RADIUS ** 2 * gap), 1., delta=1e-3)

    def test_a_circle_that_misses_the_cylinder_stays_refused(self):
        exact, normal = slanted(HEIGHT, 0.)
        tilted, slope = slanted(HEIGHT, 3e-6)
        # The level cut leaves the gap open; a tilted circle is compared with the cylinder before the shell is sewn.
        refusals = {normal: ("geometry.shell_open",), slope: ("geometry.shell_open", "geometry.pcurve_mismatch")}
        for label, rim, up in (
                ("wider", replace(exact, major_axis=exact.major_axis * (1 + 5e-6 / RADIUS)), normal),
                ("narrower", replace(exact, major_axis=exact.major_axis * (1 - 5e-6 / RADIUS)), normal),
                ("beside the axis", replace(exact, center=exact.center + a.Vec3(5e-6, 0, 0)), normal),
                ("tilted and wider", replace(tilted, major_axis=tilted.major_axis * (1 + 5e-6 / RADIUS)), slope),
                ("tilted beside the axis", replace(tilted, center=tilted.center + a.Vec3(5e-6, 0, 0)), slope)):
            for placement_name, matrix in self.MATRICES.items():
                with (self.subTest(label, placement=placement_name),
                      self.assertRaises(a.CadQueryConversionError) as caught):
                    self.solid(drum([slanted(0., 0., up=True), (rim, up)], matrix=matrix))
                self.assertIn(caught.exception.code, refusals[up])


class TiltedRimOfAnotherSurfaceTests(unittest.TestCase):
    def test_a_cone_and_an_elliptic_cylinder_are_cut_level_up_to_ten_times_the_resolution(self):
        # A tilted circle does not lie on a cone, so there is no source circle to keep. The seam that keeps the rims
        # of a cylinder is made for a circular one.
        cone_surface, upper = SURFACES["cone"]
        for name, surface, radius, ratio, off, accepted in (
                (name, *shape, off, accepted)
                for name, shape in (("cone", (cone_surface, upper, 1.)),
                                    ("elliptic cylinder", (replace(cylinder(RADIUS), ratio=.5), RADIUS, .5)))
                for off, accepted in ((3e-6, True), (7e-6, True), (1.3e-5, False))):
            rim = replace(slanted(HEIGHT, off, radius=radius)[0], ratio=ratio)
            source = bounded_face(surface, [circle(0., RADIUS, ratio=ratio), rim])
            with self.subTest(name, off=off):
                if not accepted:
                    with self.assertRaisesRegex(a.CadQueryConversionError, "not an isocurve"):
                        convert(source)
                    continue
                converter, face = convert(source)
                self.assertEqual(converter.periodic_seam_faces, [])
                self.assertEqual(len(face.Edges()), 3)
                row = converter.pcurve_checks[1]
                self.assertGreater(row["max_deviation_mm"], .99 * off)
                self.assertEqual(row["tolerance_mm"], 1e-6)


class BandWithoutARowTests(unittest.TestCase):
    def test_a_check_that_does_not_finish_leaves_no_row_and_the_face_as_it_is(self):
        from OCP import GeomLib
        whole = GeomLib.GeomLib_CheckCurveOnSurface

        def unfinished(**answers):
            def make(*arguments):
                check = mock.Mock(wraps=whole(*arguments))
                for name, answer in answers.items():
                    getattr(check, name).configure_mock(**answer)
                return check
            return make

        for label, answers in (("not done", dict(IsDone=dict(return_value=False))),
                               ("not finite", dict(MaxDistance=dict(return_value=math.nan))),
                               ("kernel error", dict(Perform=dict(side_effect=RuntimeError("Standard_Failure"))))):
            with self.subTest(label), mock.patch.object(GeomLib, "GeomLib_CheckCurveOnSurface",
                                                        unfinished(**answers)):
                converter, face = convert(band())
                self.assertEqual(converter.pcurve_checks, [])
                self.assertEqual([rim["loop"] for rim in converter.unfinished_band_rims], [2, 8])
                self.assertAlmostEqual(face.Area(), 2 * math.pi * RADIUS * HEIGHT, places=9)

    def test_a_sample_without_a_finite_distance_leaves_no_row(self):
        checks = a.CadQueryConverter._band_rim_checks

        def without_height(converter, loops, wires, heights, geometry):
            return checks(converter, loops, wires, [math.nan] * len(heights), geometry)

        with (mock.patch.object(a.CadQueryConverter, "_band_rim_checks", without_height),
              mock.patch("cq_acis._supported_curves.deviation", return_value=0.)):
            converter, _ = convert(band())
        self.assertEqual(converter.pcurve_checks, [])
        self.assertEqual([rim["reason"] for rim in converter.unfinished_band_rims],
                         ["ValueError: a sample has no finite distance"] * 2)

    def test_a_face_another_construction_builds_has_no_row_of_the_band(self):
        # Rims this close leave the band invalid; the chart seam replaces it and keeps the source circles.
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), circle(1e-9, RADIUS, up=False)])
        converter, _ = convert(source)
        self.assertEqual(len(converter.periodic_seam_faces), 1)
        self.assertEqual(converter.pcurve_checks, [])

    def test_a_rim_that_is_no_section_keeps_the_rows_of_the_construction_that_builds_it(self):
        converter, _ = convert(tilted_band(8.5e-5, 7.7e-4))
        self.assertEqual(len(converter.periodic_seam_faces), 1)
        self.assertEqual([row["coedge"] for row in converter.pcurve_checks], [3, 9])
        # The limit of an attached UV curve: that construction keeps the source circle as its tolerant edge.
        self.assertGreater(converter.pcurve_checks[1]["tolerance_mm"], 1e-4)

    def test_a_band_dropped_with_its_holes_leaves_no_row(self):
        # The rims are built as a band before the hole past the upper rim is refused.
        def rims(converter):
            return [row for row in converter.pcurve_checks if row["loop"] in (2, 3)]

        built = a.CadQueryConverter(holed_band(0., 6., ((1., 1.5, 2., 3.),)), backend="occt")
        refused = a.CadQueryConverter(holed_band(0., 6., ((1., 1.5, 5., 7.),)), backend="occt")
        for converter, count in ((built, 2), (refused, 0)):
            face = converter.model.entities[0]
            loops = converter._linked_entities(face.loop, a.LoopEntity, "next_loop", context="test")
            result = converter._cone_band_with_holes(face, converter._resolve_geometry(face.surface), loops, PLAIN)
            self.assertEqual((result is not None, len(rims(converter))), (count == 2, count))
        self.assertEqual(refused.pcurve_checks, [])


class BandIsOtherwiseUnchangedTests(unittest.TestCase):
    def test_rows_are_the_only_record_of_an_exact_band(self):
        converter, face = convert(band())
        self.assertAlmostEqual(face.Area(), 2 * math.pi * RADIUS * HEIGHT, places=9)
        self.assertEqual((len(face.Edges()), len(face.Vertices())), (3, 2))
        self.assertEqual({name for name, value in vars(converter).items() if isinstance(value, list) and value},
                         {"pcurve_checks"})
        self.assertEqual((converter.pcurve_count, converter.pcurve_max_deviation), (0, 0.))


if __name__ == "__main__":
    unittest.main()
