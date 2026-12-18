"""Full-revolution cylinder, cone and torus faces bounded by tolerant section edges.

A tolerant edge records how far its curve may lie from the faces it bounds. A complete circle that is tilted
slightly against a cylinder axis is such a section: every point is within the saved bound, none is exactly on
the surface. These tests pin the on-surface allowance of cone and torus boundary samples, the chart seam built
over tolerant records within the built edge's own tolerance, and the trim checks a periodic band records.
"""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from test_m4_followup import bounded_face, ellipse
from test_m4_geometry import cone, torus
from test_m4_topology import raw

N, R = a.NULL_REF, a.EntityRef
TWO_PI = 2 * math.pi


def cylinder(radius=2.):
    return cone(major_axis=a.Vec3(radius, 0, 0), reference_radius=radius, parameter_scale=radius,
                sin_half_angle=0., cos_half_angle=1.)


def tilt_for_miss(radius, miss):
    """The tilt of a circle of the cylinder's radius whose farthest point is ``miss`` inside the cylinder."""
    return math.acos(1 - miss / radius)


def tilted_rim(radius, height, tilt):
    """A full circle of the cylinder radius at ``height``, its plane tilted by ``tilt`` about the y axis.

    It winds against the lower isocircle (normal toward -z, as the second rim of a band).
    """
    normal = a.Vec3(math.sin(tilt), 0, -math.cos(tilt))
    major = a.Vec3(math.cos(tilt), 0, math.sin(tilt))
    return ellipse(a.Vec3(0, 0, height), normal, radius, major=major)


def make_tolerant(source, loop, saved):
    """Turn a one-coedge section loop of ``bounded_face`` into tolerant coedge and edge records.

    The records use the ASM 22300 layout (no inline view; the saved scalars are checked where used).
    """
    entries = list(source.entities)
    coedge, edge = entries[loop + 1], entries[loop + 2]
    entries[coedge.index] = raw(coedge.index, "tcoedge-coedge", (
        N, R(coedge.index), R(coedge.index), N, R(edge.index), b"\x0b", R(loop), 0, N, 0., TWO_PI,
        N, 0, "null_curve"))
    entries[edge.index] = raw(edge.index, "tedge-edge", (
        N, edge.start_vertex, 0., edge.end_vertex, TWO_PI, R(coedge.index), edge.curve, b"\x0b",
        "tangent", saved, 21800))
    return replace(source, entities=tuple(entries))


def tilted_band(miss, saved=None, radius=2., height=5.):
    """A cylinder band: an exact lower isocircle and an upper full circle missing the cylinder by ``miss``.

    With ``saved`` the upper rim is a tolerant edge with that saved bound, else an ordinary edge.
    """
    source = bounded_face(cylinder(radius), [ellipse(a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), radius),
                                             tilted_rim(radius, height, tilt_for_miss(radius, miss))])
    source = replace(source, metadata=replace(source.metadata, save_version=22300))
    return source if saved is None else make_tolerant(source, 8, saved)


def convert(source, placement=_Placement(None, 1.)):
    converter = a.CadQueryConverter(source, backend="occt")
    return converter, converter._face(source.entities[0], placement)


class ConeOnSurfaceAllowanceTests(unittest.TestCase):
    def test_tilted_rim_within_a_thousandth_of_a_millimetre_passes_the_on_surface_check(self):
        # An ordinary edge is not a chart section of the cylinder, so the face is still refused, but no longer
        # because a boundary sample is off the surface.
        with self.assertRaises(a.CadQueryConversionError) as caught:
            convert(tilted_band(5e-4))
        self.assertNotIn("not on the decoded surface", str(caught.exception))

    def test_tilted_rim_beyond_a_thousandth_of_a_millimetre_is_off_the_surface(self):
        for saved in (None, 5e-3):
            with self.subTest(saved=saved), self.assertRaises(a.CadQueryConversionError) as caught:
                convert(tilted_band(2e-3, saved))
            self.assertIn("cone boundary point is not on the decoded surface", str(caught.exception))

    def test_allowance_is_a_millimetre_bound_in_any_model_unit(self):
        # 1e-3 mm is 1e-4 cm: a model in centimetres missing by 5e-4 mm (5e-5 cm) passes, 2e-3 mm does not.
        for miss, passes in ((5e-4, True), (2e-3, False)):
            source = tilted_band(miss / 10, radius=.2, height=.5)
            source = replace(source, metadata=replace(source.metadata, units_mm=10.))
            with self.subTest(miss=miss), self.assertRaises(a.CadQueryConversionError) as caught:
                convert(source, _Placement(None, 10.))
            self.assertEqual("not on the decoded surface" in str(caught.exception), not passes)

    def test_model_resolution_and_isocurve_selection_are_unchanged(self):
        # A rim tilted by 1e-5 rad misses the surface by far less than resabs, but its axial spread (4e-5 mm)
        # exceeds ten times resabs: a cone face still refuses it as not an isocurve.
        tilt = 1e-5
        rim = ellipse(a.Vec3(0, 0, 5), a.Vec3(math.sin(tilt), 0, -math.cos(tilt)), 2 + 5 * .75,
                      major=a.Vec3(math.cos(tilt), 0, math.sin(tilt)))
        source = bounded_face(cone(major_axis=a.Vec3(2, 0, 0), reference_radius=2, parameter_scale=2),
                              [ellipse(a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), 2), rim])
        converter = a.CadQueryConverter(source, backend="occt")
        self.assertEqual(converter.tolerance, 1e-6)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._face(source.entities[0], _Placement(None, 1.))
        self.assertIn("not an isocurve", str(caught.exception))


class TolerantSectionSeamTests(unittest.TestCase):
    def test_tolerant_tilted_section_gets_a_chart_seam_within_its_own_tolerance(self):
        from OCP.BRep import BRep_Tool
        miss, saved = 8.5e-5, 7.7e-4
        converter, face = convert(tilted_band(miss, saved))
        self.assertTrue(face.isValid())
        self.assertEqual(sum(BRep_Tool.IsClosed_s(e.wrapped, face.wrapped) for e in face.Edges()), 1)
        self.assertAlmostEqual(face.Area(), TWO_PI * 2 * 5, delta=1e-3)
        record, = converter.periodic_seam_faces
        self.assertEqual(record["face"], 0)
        self.assertGreater(record["max_deviation_mm"], miss / 2)
        self.assertLessEqual(record["max_deviation_mm"], saved + 1e-6)
        self.assertAlmostEqual(max(record["source_limits_mm"]), saved + 1e-6, places=12)
        self.assertEqual(min(record["source_limits_mm"]), 1e-6)

    def test_tolerant_section_beyond_its_own_tolerance_is_refused(self):
        # Within the on-surface allowance, but beyond the edge's own saved bound.
        source = tilted_band(5e-4, 1e-4)
        converter = a.CadQueryConverter(source, backend="occt")
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter._face(source.entities[0], _Placement(None, 1.))
        self.assertEqual(caught.exception.code, "geometry.pcurve_mismatch", str(caught.exception))
        self.assertIn("allowed 0.000101 mm", str(caught.exception))
        self.assertEqual(converter.periodic_seam_faces, [])

    def test_ordinary_tilted_section_is_still_refused(self):
        converter = a.CadQueryConverter(tilted_band(8.5e-5), backend="occt")
        with self.assertRaises(a.CadQueryConversionError):
            converter._face(converter.model.entities[0], _Placement(None, 1.))
        self.assertEqual(converter.periodic_seam_faces, [])


def torus_band(offset=0., saved=None):
    """A ring torus (major 4, minor 1) band between its outer equator and its top circle.

    The equator's radius is ``offset`` larger than the surface's, so it misses the tube by ``offset``; with
    ``saved`` it is a tolerant edge with that saved bound.
    """
    source = bounded_face(torus(), [ellipse(a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), 5 + offset),
                                    ellipse(a.Vec3(0, 0, 1), a.Vec3(0, 0, -1), 4)])
    source = replace(source, metadata=replace(source.metadata, save_version=22300))
    return source if saved is None else make_tolerant(source, 2, saved)


class TorusOnSurfaceAllowanceTests(unittest.TestCase):
    def test_section_within_a_thousandth_of_a_millimetre_builds_the_band(self):
        converter, face = convert(torus_band(5e-4))
        self.assertTrue(face.isValid())

    def test_section_beyond_a_thousandth_of_a_millimetre_is_off_the_surface(self):
        with self.assertRaises(a.CadQueryConversionError) as caught:
            convert(torus_band(2e-3))
        self.assertEqual(caught.exception.code, "geometry.pcurve_mismatch")
        self.assertIn("torus boundary is off surface", str(caught.exception))


class PeriodicBandCheckTests(unittest.TestCase):
    def rows(self, source):
        converter, face = convert(source)
        self.assertTrue(face.isValid())
        return {row["coedge"]: row for row in converter.pcurve_checks}

    def test_band_records_a_projected_check_per_boundary_coedge(self):
        rows = self.rows(torus_band(saved=7.7e-4))
        self.assertEqual(sorted(rows), [3, 9])
        for coedge, loop in ((3, 2), (9, 8)):
            row = rows[coedge]
            self.assertEqual(row["loop"], loop)
            self.assertIsNone(row["pcurve"])
            self.assertLess(row["max_deviation_mm"], 1e-9)
            self.assertGreaterEqual(row["tolerance_mm"], 1e-6)

    def test_band_check_measures_the_section_distance(self):
        row = self.rows(torus_band(5e-4))[3]
        self.assertAlmostEqual(row["max_deviation_mm"], 5e-4, delta=1e-9)


if __name__ == "__main__":
    unittest.main()
