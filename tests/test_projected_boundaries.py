"""UV curves of boundaries that are found without a saved one.

A boundary without a saved UV curve gets one from OCCT's projector. The
projector approximates, and on a spline surface it is slow: a boundary along
one parameter of such a surface is a straight line of the chart, and a
boundary that the projector misses by more than the limit is sampled instead.
Every curve is held to the same deviation limit.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest import mock

from cq_acis import CadQueryConversionError, CadQueryConverter, parse_sab_model

ROOT = Path(__file__).resolve().parents[1]
CUBE = ROOT / "corpus" / "data" / "ezdxf" / "cube_asm_sab_22300.sab"
OCP_AVAILABLE = importlib.util.find_spec("OCP") is not None
RADIUS = 10.0


def converter() -> CadQueryConverter:
    return CadQueryConverter(parse_sab_model(CUBE.read_bytes(), source_id=CUBE.name), backend="occt")


def deviation(curve, pcurve, surface, first, last) -> float:
    from OCP.Adaptor3d import Adaptor3d_CurveOnSurface
    from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
    from OCP.GeomAdaptor import GeomAdaptor_Curve, GeomAdaptor_Surface
    from OCP.GeomLib import GeomLib_CheckCurveOnSurface

    check = GeomLib_CheckCurveOnSurface(GeomAdaptor_Curve(curve, first, last))
    check.Perform(Adaptor3d_CurveOnSurface(
        Geom2dAdaptor_Curve(pcurve, first, last), GeomAdaptor_Surface(surface)))
    assert check.IsDone()
    return check.MaxDistance()


def bumped_patch():
    """A bicubic patch over [0, 3] x [0, 3] that is not flat."""
    from OCP.Geom import Geom_BSplineSurface
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCP.gp import gp_Pnt

    poles = TColgp_Array2OfPnt(1, 4, 1, 4)
    for i in range(4):
        for j in range(4):
            poles.SetValue(i + 1, j + 1, gp_Pnt(10.0 * i, 12.0 * j + i, 4.0 * math.sin(i) * math.cos(j)))
    knots = TColStd_Array1OfReal(1, 2)
    knots.SetValue(1, 0.0)
    knots.SetValue(2, 3.0)
    multiplicities = TColStd_Array1OfInteger(1, 2)
    multiplicities.SetValue(1, 4)
    multiplicities.SetValue(2, 4)
    return Geom_BSplineSurface(poles, knots, knots, multiplicities, multiplicities, 3, 3)


def closed_patch():
    """A spline surface that closes in its first parameter: a cylinder as a spline."""
    from OCP.Geom import Geom_CylindricalSurface, Geom_RectangularTrimmedSurface
    from OCP.GeomConvert import GeomConvert
    from OCP.gp import gp_Ax3

    band = Geom_RectangularTrimmedSurface(
        Geom_CylindricalSurface(gp_Ax3(), RADIUS), 0.0, 2 * math.pi, 0.0, 20.0)
    return GeomConvert.SurfaceToBSplineSurface_s(band)


def wave(count: int = 128, turn: float = 2.0):
    """A cubic on a cylinder of radius ``RADIUS`` with one tangent and two curvatures at its knots.

    Points and tangents of the curve u = t, v = 3 sin(2 t) fix a cubic on
    each of ``count`` spans, like the stored fit of an intersection. With the
    default spans the cubic stays within 1e-8 mm of the cylinder. Returns the
    curve, its interval and the cylinder.
    """
    from OCP.Geom import Geom_BSplineCurve, Geom_CylindricalSurface
    from OCP.TColgp import TColgp_Array1OfPnt
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCP.gp import gp_Ax3, gp_Pnt

    def point(t):
        return (RADIUS * math.cos(t), RADIUS * math.sin(t), 3.0 * math.sin(2.0 * t))

    def tangent(t):
        return (-RADIUS * math.sin(t), RADIUS * math.cos(t), 6.0 * math.cos(2.0 * t))

    step = turn / count
    poles = [point(0.0)]
    for i in range(count):
        a, b = i * step, (i + 1) * step
        poles.append(tuple(p + step / 3.0 * d for p, d in zip(point(a), tangent(a))))
        poles.append(tuple(p - step / 3.0 * d for p, d in zip(point(b), tangent(b))))
    poles.append(point(turn))
    pole_array = TColgp_Array1OfPnt(1, len(poles))
    for index, pole in enumerate(poles, 1):
        pole_array.SetValue(index, gp_Pnt(*pole))
    knots = TColStd_Array1OfReal(1, count + 1)
    multiplicities = TColStd_Array1OfInteger(1, count + 1)
    for index in range(count + 1):
        knots.SetValue(index + 1, index * step)
        multiplicities.SetValue(index + 1, 4 if index in (0, count) else 2)
    curve = Geom_BSplineCurve(pole_array, knots, multiplicities, 3, False)
    return curve, 0.0, turn, Geom_CylindricalSurface(gp_Ax3(), RADIUS)


@unittest.skipUnless(OCP_AVAILABLE, "needs OCP")
class TestIsoparametricPcurve(unittest.TestCase):
    def test_a_boundary_along_one_parameter_is_a_straight_line_of_the_chart(self) -> None:
        surface = bumped_patch()
        subject = converter()
        for curve, expected in ((surface.UIso(1.25), ((1.25, 0.5), (1.25, 2.75))),
                                (surface.VIso(2.5), ((0.5, 2.5), (2.75, 2.5)))):
            pcurve, check = subject._isoparametric_pcurve(curve, surface, 0.5, 2.75)
            self.assertIsNotNone(pcurve)
            self.assertEqual(pcurve.Degree(), 1)
            for parameter, (u, v) in zip((0.5, 2.75), expected):
                found = pcurve.Value(parameter)
                self.assertAlmostEqual(found.X(), u, places=9)
                self.assertAlmostEqual(found.Y(), v, places=9)
            # The check that comes with it is the one a projected curve has to pass.
            self.assertTrue(check.IsDone())
            self.assertLessEqual(check.MaxDistance(), subject.tolerance)
            self.assertLessEqual(deviation(curve, pcurve, surface, 0.5, 2.75), subject.tolerance)

    def test_a_trimmed_surface_is_read_through_to_its_spline(self) -> None:
        from OCP.Geom import Geom_RectangularTrimmedSurface

        surface = bumped_patch()
        trimmed = Geom_RectangularTrimmedSurface(surface, 0.25, 2.75, 0.25, 2.75)
        pcurve, check = converter()._isoparametric_pcurve(surface.UIso(1.0), trimmed, 0.5, 2.5)
        self.assertIsNotNone(pcurve)
        self.assertAlmostEqual(pcurve.Value(2.5).Y(), 2.5, places=9)

    def test_other_boundaries_are_left_to_the_projector(self) -> None:
        from OCP.Geom import Geom_Plane
        from OCP.GeomAPI import GeomAPI_PointsToBSpline
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.gp import gp_Ax3

        surface = bumped_patch()
        subject = converter()
        # Across both parameters.
        points = TColgp_Array1OfPnt(1, 25)
        for index in range(25):
            points.SetValue(index + 1, surface.Value(0.5 + index / 12.0, 0.25 + index / 10.0))
        diagonal = GeomAPI_PointsToBSpline(points).Curve()
        self.assertEqual(subject._isoparametric_pcurve(
            diagonal, surface, diagonal.FirstParameter(), diagonal.LastParameter()), (None, None))
        # Along one parameter at another rate: the line would miss the limit.
        lower, upper = surface.UIso(1.25), surface.UIso(1.25)
        lower.Segment(0.5, 2.75)
        upper.Segment(0.5, 2.75)
        upper.InsertKnot(1.0)
        upper.MovePoint(1.4, surface.Value(1.25, 1.9), 1, upper.NbPoles())
        self.assertEqual(subject._isoparametric_pcurve(upper, surface, 0.5, 2.75), (None, None))
        self.assertIsNotNone(subject._isoparametric_pcurve(lower, surface, 0.5, 2.75)[0])
        # Ends outside the saved chart of the face, and a surface that is no spline.
        iso = surface.UIso(1.25)
        self.assertIsNotNone(subject._isoparametric_pcurve(iso, surface, 0.5, 2.75, (0.0, 3.0, 0.0, 3.0))[0])
        self.assertEqual(subject._isoparametric_pcurve(iso, surface, 0.5, 2.75, (0.0, 3.0, 1.0, 3.0)), (None, None))
        self.assertEqual(subject._isoparametric_pcurve(iso, Geom_Plane(gp_Ax3()), 0.5, 2.75), (None, None))

    def test_an_end_on_the_closing_parameter_is_left_to_the_projector(self) -> None:
        surface = closed_patch()
        self.assertTrue(surface.IsUClosed())
        u_low, u_high, v_low, v_high = surface.Bounds()
        subject = converter()
        middle = 0.5 * (u_low + u_high)
        # A ruling away from the closing parameter is taken, the one on it is not.
        self.assertIsNotNone(subject._isoparametric_pcurve(surface.UIso(middle), surface, v_low, v_high)[0])
        self.assertEqual(subject._isoparametric_pcurve(surface.UIso(u_low), surface, v_low, v_high), (None, None))
        # A section that ends on it has two images of that end.
        section = surface.VIso(0.5 * (v_low + v_high))
        self.assertEqual(subject._isoparametric_pcurve(section, surface, u_low, middle), (None, None))
        self.assertIsNotNone(subject._isoparametric_pcurve(
            section, surface, u_low + 0.1 * (u_high - u_low), middle)[0])


@unittest.skipUnless(OCP_AVAILABLE, "needs OCP")
class TestSpanSampledPcurve(unittest.TestCase):
    LIMIT = 1e-5

    def test_a_fit_with_one_tangent_at_its_knots_is_followed_span_by_span(self) -> None:
        curve, first, last, cylinder = wave()
        periods = (2 * math.pi, None)
        pcurve = CadQueryConverter._span_sampled_pcurve(curve, cylinder, first, last, periods, self.LIMIT, 16)
        self.assertIsNotNone(pcurve)
        self.assertEqual((pcurve.FirstParameter(), pcurve.LastParameter()), (first, last))
        by_span = deviation(curve, pcurve, cylinder, first, last)
        self.assertLess(by_span, 1e-7)
        # One interpolation through evenly spaced samples smooths the knots over.
        even = CadQueryConverter._sampled_pcurve(curve, cylinder, first, last, periods, self.LIMIT, 97)
        self.assertGreater(deviation(curve, even, cylinder, first, last), 10 * by_span)
        # It keeps the 3D parameter: the same point at the same parameter.
        for index in range(41):
            t = first + (last - first) * index / 40
            uv = pcurve.Value(t)
            self.assertLess(cylinder.Value(uv.X(), uv.Y()).Distance(curve.Value(t)), 1e-6)
        # One tangent at the knots of the fit: the curve has no corner there.
        self.assertTrue(all(pcurve.Multiplicity(index) == 2 for index in range(2, pcurve.NbKnots())))

    def test_a_part_of_the_fit_and_a_turn_across_the_period_are_followed(self) -> None:
        from OCP.Geom import Geom_TrimmedCurve

        curve, _, _, cylinder = wave(count=448, turn=7.0)  # More than one turn.
        periods = (2 * math.pi, None)
        for first, last in ((0.0, 7.0), (0.33, 6.61)):
            for subject in (curve, Geom_TrimmedCurve(curve, first, last)):
                pcurve = CadQueryConverter._span_sampled_pcurve(
                    subject, cylinder, first, last, periods, self.LIMIT, 16)
                self.assertIsNotNone(pcurve)
                self.assertLess(deviation(subject, pcurve, cylinder, first, last), 1e-7)
                self.assertAlmostEqual(pcurve.Value(last).X() - pcurve.Value(first).X(), last - first, places=6)

    def test_a_corner_of_the_fit_is_a_corner_of_the_uv_curve(self) -> None:
        from OCP.Geom import Geom_BSplineCurve
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
        from OCP.gp import gp_Pnt

        _, _, _, cylinder = wave()
        # Two straight rulings' worth of a curve on the cylinder that turns at t = 1:
        # along the axis, then along a helix. Built as two cubic pieces.
        def piece(start, end, samples=4):
            return [gp_Pnt(RADIUS * math.cos(u), RADIUS * math.sin(u), v) for u, v in (
                (start[0] + (end[0] - start[0]) * k / (samples - 1), start[1] + (end[1] - start[1]) * k / (samples - 1))
                for k in range(samples))]

        from OCP.GeomAPI import GeomAPI_Interpolate
        from OCP.TColgp import TColgp_HArray1OfPnt
        from OCP.TColStd import TColStd_HArray1OfReal

        def cubic(points, low, high):
            array = TColgp_HArray1OfPnt(1, len(points))
            parameters = TColStd_HArray1OfReal(1, len(points))
            for index, value in enumerate(points, 1):
                array.SetValue(index, value)
                parameters.SetValue(index, low + (high - low) * (index - 1) / (len(points) - 1))
            builder = GeomAPI_Interpolate(array, parameters, False, 1e-12)
            builder.Perform()
            return builder.Curve()

        first = cubic(piece((0.2, 0.0), (0.2, 5.0), 9), 0.0, 1.0)
        second = cubic(piece((0.2, 5.0), (1.2, 6.0), 33), 1.0, 2.0)
        poles = [first.Pole(i) for i in range(1, first.NbPoles() + 1)] + [
            second.Pole(i) for i in range(2, second.NbPoles() + 1)]
        knots = [first.Knot(i) for i in range(1, first.NbKnots() + 1)] + [
            second.Knot(i) for i in range(2, second.NbKnots() + 1)]
        multiplicities = [first.Multiplicity(i) for i in range(1, first.NbKnots() + 1)]
        multiplicities[-1] = 3
        multiplicities += [second.Multiplicity(i) for i in range(2, second.NbKnots() + 1)]
        pole_array = TColgp_Array1OfPnt(1, len(poles))
        for index, pole in enumerate(poles, 1):
            pole_array.SetValue(index, pole)
        knot_array = TColStd_Array1OfReal(1, len(knots))
        multiplicity_array = TColStd_Array1OfInteger(1, len(knots))
        for index, (knot, multiplicity) in enumerate(zip(knots, multiplicities), 1):
            knot_array.SetValue(index, knot)
            multiplicity_array.SetValue(index, multiplicity)
        cornered = Geom_BSplineCurve(pole_array, knot_array, multiplicity_array, 3, False)
        pcurve = CadQueryConverter._span_sampled_pcurve(
            cornered, cylinder, 0.0, 2.0, (2 * math.pi, None), 1e-4, 16)
        self.assertIsNotNone(pcurve)
        self.assertLess(deviation(cornered, pcurve, cylinder, 0.0, 2.0), 1e-4)
        corners = [pcurve.Knot(index) for index in range(2, pcurve.NbKnots()) if pcurve.Multiplicity(index) == 3]
        self.assertEqual(len(corners), 1)
        self.assertAlmostEqual(corners[0], 1.0)

    def test_what_it_does_not_follow(self) -> None:
        from OCP.Geom import Geom_Circle, Geom_CylindricalSurface
        from OCP.gp import gp_Ax2, gp_Ax3, gp_Dir, gp_Pnt

        curve, first, last, cylinder = wave()
        periods = (2 * math.pi, None)
        sample = CadQueryConverter._span_sampled_pcurve
        # Another kind of curve.
        circle = Geom_Circle(gp_Ax2(gp_Pnt(0, 0, 2), gp_Dir(0, 0, 1)), RADIUS)
        self.assertIsNone(sample(circle, cylinder, 0.0, 1.0, periods, self.LIMIT))
        # A curve that is not on the surface within the limit.
        wider = Geom_CylindricalSurface(gp_Ax3(), RADIUS + 1e-3)
        self.assertIsNone(sample(curve, wider, first, last, periods, self.LIMIT))
        # An interval outside the knots, and more spans than it may sample.
        self.assertIsNone(sample(curve, cylinder, first - 0.5, last, periods, self.LIMIT))
        self.assertIsNone(sample(curve, cylinder, first, last, periods, self.LIMIT, 16, 100))
        self.assertIsNotNone(sample(curve, cylinder, first, last, periods, self.LIMIT, 16))


@unittest.skipUnless(OCP_AVAILABLE, "needs OCP")
class TestProjectorMissesTheLimit(unittest.TestCase):
    """The curve of the projector is replaced only by one that holds the same limit."""

    def attach(self, subject, curve, first, last, cylinder):
        """Attach UV curves to a loop on the cylinder whose first edge is ``curve``.

        The loop runs along the curve, down a ruling, back along a circle and
        up a ruling. Returns the edge of the curve.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.Geom import Geom_Circle, Geom_Line
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

        start, end = curve.Value(first), curve.Value(last)
        floor = -6.0
        down = Geom_Line(end, gp_Dir(0, 0, -1))
        back = Geom_Circle(gp_Ax2(gp_Pnt(0, 0, floor), gp_Dir(0, 0, 1)), RADIUS)
        up = Geom_Line(gp_Pnt(start.X(), start.Y(), floor), gp_Dir(0, 0, 1))
        shapes = [
            BRepBuilderAPI_MakeEdge(curve, first, last).Edge(),
            BRepBuilderAPI_MakeEdge(down, 0.0, end.Z() - floor).Edge(),
            TopoDS.Edge_s(BRepBuilderAPI_MakeEdge(back, first, last).Edge().Reversed()),
            BRepBuilderAPI_MakeEdge(up, 0.0, start.Z() - floor).Edge(),
        ]
        edges = tuple(subject.cq.Edge(shape) for shape in shapes)
        geometry = SimpleNamespace(surface=cylinder, radius=RADIUS)
        subject._attach_surface_pcurves(edges, geometry, loop_index=7)
        return edges[0]

    @staticmethod
    def coarse(curve, first, last, cylinder):
        """Stands in for a projector whose curve for the spline is 2e-4 mm from it."""
        from OCP.Geom import Geom_BSplineCurve
        from OCP.GeomProjLib import GeomProjLib
        from OCP.gp import gp_Vec2d

        exact = CadQueryConverter._span_sampled_pcurve(
            curve, cylinder, first, last, (2 * math.pi, None), 1e-5, 32)
        exact.Translate(gp_Vec2d(0.0, 2e-4))
        project = GeomProjLib.Curve2d_s

        def stand_in(subject, *rest):
            return exact.Copy() if isinstance(subject, Geom_BSplineCurve) else project(subject, *rest)

        return mock.patch("OCP.GeomProjLib.GeomProjLib.Curve2d_s", side_effect=stand_in)

    def test_sampled_parameters_stand_in_under_the_same_limit(self) -> None:
        from OCP.BRep import BRep_Tool
        from OCP.TopLoc import TopLoc_Location

        curve, first, last, cylinder = wave()
        subject = converter()
        with self.coarse(curve, first, last, cylinder) as projector:
            edge = self.attach(subject, curve, first, last, cylinder)
        self.assertEqual(projector.call_count, 4)  # Once for each edge of the loop.
        attached = BRep_Tool.CurveOnSurface_s(edge.wrapped, cylinder, TopLoc_Location(), 0.0, 0.0)
        self.assertLessEqual(deviation(curve, attached, cylinder, first, last), subject.tolerance)

    def test_the_failure_of_the_projected_curve_stands_without_a_better_one(self) -> None:
        curve, first, last, cylinder = wave()
        subject = converter()
        with self.coarse(curve, first, last, cylinder), \
                mock.patch.object(CadQueryConverter, "_span_sampled_pcurve", return_value=None), \
                mock.patch.object(CadQueryConverter, "_sampled_pcurve", return_value=None):
            with self.assertRaises(CadQueryConversionError) as caught:
                self.attach(subject, curve, first, last, cylinder)
        self.assertEqual(caught.exception.code, "geometry.pcurve_mismatch")
        self.assertIn("projected 2D/3D trim exceeds source tolerance (0.0002", str(caught.exception))

    def test_a_boundary_off_the_surface_is_still_turned_down(self) -> None:
        from OCP.Geom import Geom_CylindricalSurface
        from OCP.gp import gp_Ax3

        curve, first, last, _ = wave()
        # The same boundary against a cylinder 1e-4 mm wider: ten times the resolution.
        wider = Geom_CylindricalSurface(gp_Ax3(), RADIUS + 1e-4)
        with self.assertRaises(CadQueryConversionError) as caught:
            self.attach(converter(), curve, first, last, wider)
        self.assertEqual(caught.exception.code, "geometry.pcurve_mismatch")


if __name__ == "__main__":
    unittest.main()
