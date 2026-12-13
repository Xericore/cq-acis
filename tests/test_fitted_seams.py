"""Chart seams of cylinders whose boundary UV curves the face builder fits.

The UV curve of a generator, of a circular section and of an elliptic section
has a closed form only when the edge lies exactly as the surface has it. A
cylinder saved with an axis one part in a billion off its generators, or far
from the origin, gets fitted UV curves instead, with the roundoff of the fit.
"""
import math
import unittest
from dataclasses import replace

import cq_acis as a
from cq_acis._analytic_seams import _straight_in_chart
from cq_acis.cadquery import _Placement
from test_analytic_seams import stepped_cylinder
from test_m4_geometry import raw


def stepped_area(alpha, beta):
    """Radius two, from the bottom rim up to height four over one arc and six over the other."""
    return 2 * (4 * (beta - alpha) + 6 * (2 * math.pi - beta + alpha))


def mitred_cylinder():
    """The stepped cylinder with its two upper arcs on oblique planes (half ellipses)."""
    model = stepped_cylinder(-math.pi / 2, math.pi / 2)
    entries = list(model.entities)
    _, low_arc, high_arc = [entry for entry in entries if isinstance(entry, a.EllipseCurveEntity)]
    for curve, slope in ((low_arc, .75), (high_arc, -.75)):
        entries[curve.index] = replace(curve, major_axis=a.Vec3(2, 0, 2 * slope),
                                       normal=a.Vec3(-slope, 0, 1).normalized(), ratio=.8)
    return replace(model, entities=tuple(entries))


class FittedSeamTests(unittest.TestCase):
    def test_generators_a_hair_off_the_axis_keep_the_chart_seam(self):
        alpha, beta = .2, 3.
        for nudge in (1e-11, 1e-9):
            model = stepped_cylinder(alpha, beta)
            entries = list(model.entities)
            entries[1] = replace(entries[1], axis=a.Vec3(nudge, 0, 1).normalized())
            model = replace(model, entities=tuple(entries))
            converter = a.CadQueryConverter(model, backend='occt')
            with self.subTest(nudge=nudge):
                face = converter._face(model.entities[0], _Placement(None, 1.))
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), stepped_area(alpha, beta), delta=1e-6)
                seam, = converter.periodic_seam_faces
                self.assertTrue(seam['fitted_uv_curves'])
                self.assertEqual((seam['source_edges'], seam['seam_edges']), (5, 1))
                self.assertLessEqual(seam['max_deviation_mm'], converter.tolerance)

    def test_exact_generators_are_not_marked_as_fitted(self):
        model = stepped_cylinder()
        converter = a.CadQueryConverter(model, backend='occt')
        self.assertTrue(converter._face(model.entities[0], _Placement(None, 1.)).isValid())
        self.assertFalse(converter.periodic_seam_faces[0]['fitted_uv_curves'])

    def test_elliptic_sections_far_from_the_origin_wind_once(self):
        model = mitred_cylinder()
        cosine, sine = math.cos(.83), math.sin(.83)
        for shift in ((0., 0., 0.), (1e4, -2e4, 3e4)):
            transform = a.TransformEntity(raw(0, 'transform'),
                (1, 0, 0, 0, cosine, sine, 0, -sine, cosine, *shift), 1, True, False, False)
            converter = a.CadQueryConverter(model, backend='occt')
            with self.subTest(shift=shift):
                face = converter._face(model.entities[0], _Placement(transform, 1.))
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), 20 * math.pi + 12, delta=1e-6)
                seam, = converter.periodic_seam_faces
                self.assertTrue(seam['elliptic_sections'])
                self.assertEqual(seam['fitted_uv_curves'], any(shift))

    def test_only_a_straight_uv_curve_at_a_constant_rate_passes_for_a_line(self):
        from OCP.Geom2d import Geom2d_BezierCurve
        from OCP.TColgp import TColgp_Array1OfPnt2d
        from OCP.gp import gp_Pnt2d

        def curve(*points):
            poles = TColgp_Array1OfPnt2d(1, len(points))
            for position, (u, v) in enumerate(points, 1):
                poles.SetValue(position, gp_Pnt2d(u, v))
            return Geom2d_BezierCurve(poles)

        slack = (1e-9, 1e-6)
        self.assertTrue(_straight_in_chart(curve((1., 0.), (1., 1.), (1., 2.)), 0., 1., *slack))
        self.assertTrue(_straight_in_chart(curve((0., 3.), (1., 3.), (2., 3.), (3., 3.)), 0., 1., *slack))
        # Bent in u, bent in v, and straight but not run at a constant rate.
        self.assertFalse(_straight_in_chart(curve((1., 0.), (1. + 1e-6, 1.), (1., 2.)), 0., 1., *slack))
        self.assertFalse(_straight_in_chart(curve((0., 3.), (1., 3.001), (2., 3.)), 0., 1., *slack))
        self.assertFalse(_straight_in_chart(curve((1., 0.), (1., 1.5), (1., 2.)), 0., 1., *slack))


if __name__ == '__main__':
    unittest.main()
