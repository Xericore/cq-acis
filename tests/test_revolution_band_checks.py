"""The trim checks of a cylinder or cone band between two full circles.

Such a band is cut from its surface at two constant heights, so an isocircle bounds the face in place of each
source circle. These tests pin the row that records how far the two are apart. The expected distances come from
the source records and the finished face, by plain vector arithmetic, not from the UV curves of the check.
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

    def test_a_tilted_rim_the_band_accepts_reports_more_than_its_limit(self):
        # The circle's two extreme heights are 4e-6 mm apart; the band is cut at the height of its first point.
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), tilted_rim(RADIUS, HEIGHT, 1e-6)])
        rows, measured = self.rows(source)
        self.assertAlmostEqual(rows[9]["max_deviation_mm"], 4e-6, delta=1e-10)
        self.assertAlmostEqual(measured[9], 4e-6, delta=1e-10)
        self.assertEqual(rows[9]["tolerance_mm"], 1e-6)
        self.assertGreater(rows[9]["max_deviation_mm"], rows[9]["tolerance_mm"])

    def test_the_saved_bound_of_a_tolerant_rim_is_not_the_limit(self):
        # The saved bound (7.7e-4 mm) would admit the tilted circle.
        from test_tolerant_revolution_faces import make_tolerant
        source = bounded_face(cylinder(RADIUS), [circle(0., RADIUS), tilted_rim(RADIUS, HEIGHT, 1e-6)])
        source = replace(source, metadata=replace(source.metadata, save_version=22300))
        rows, _ = self.rows(make_tolerant(source, 8, 7.7e-4))
        self.assertAlmostEqual(rows[9]["max_deviation_mm"], 4e-6, delta=1e-10)
        self.assertEqual(rows[9]["tolerance_mm"], 1e-6)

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
