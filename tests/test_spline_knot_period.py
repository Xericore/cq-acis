"""A face on a periodic spline support whose trims lie a whole period away from its knots (synthetic geometry).

The trims of a loop follow the chart of its first trim, which can be one or more periods from the knot
interval of a periodic support. The face is the same there, but OCCT tessellation subdivides a spline face by
the knots inside its UV box and finds none. The B-spline face construction moves such a face by whole periods
into the knot interval; a face that crosses a period boundary is left as it is.
"""
import math
from types import SimpleNamespace
import unittest
from unittest import mock

import cq_acis as a
from cq_acis.cadquery import _Placement
from test_m4_topology import model

PERIOD, HEIGHT, RADIUS = 8., 4., 2.


def ring_surface():
    """A cubic ring around the z axis, periodic in u over [0, 8], linear in v over [0, 4]."""
    from OCP.Geom import Geom_BSplineSurface
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.gp import gp_Pnt

    poles = TColgp_Array2OfPnt(1, 8, 1, 2)
    for i in range(8):
        angle = 2 * math.pi * i / 8
        for j, z in enumerate((0., HEIGHT)):
            poles.SetValue(i + 1, j + 1, gp_Pnt(RADIUS * math.cos(angle), RADIUS * math.sin(angle), z))
    u_knots, u_mults = TColStd_Array1OfReal(1, 9), TColStd_Array1OfInteger(1, 9)
    for i in range(9):
        u_knots.SetValue(i + 1, float(i))
        u_mults.SetValue(i + 1, 1)
    v_knots, v_mults = TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
    for i, value in enumerate((0., HEIGHT)):
        v_knots.SetValue(i + 1, value)
        v_mults.SetValue(i + 1, 2)
    return Geom_BSplineSurface(poles, u_knots, v_knots, u_mults, v_mults, 3, 1, True, False)


def rectangle_wire(surface, u0, u1):
    """The counter-clockwise UV rectangle [u0, u1] x [0, HEIGHT] on ``surface``, with 3D curves."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
    from OCP.BRepLib import BRepLib
    from OCP.GCE2d import GCE2d_MakeSegment
    from OCP.gp import gp_Pnt2d

    corners = [(u0, 0.), (u1, 0.), (u1, HEIGHT), (u0, HEIGHT)]
    builder = BRepBuilderAPI_MakeWire()
    for start, end in zip(corners, corners[1:] + corners[:1]):
        segment = GCE2d_MakeSegment(gp_Pnt2d(*start), gp_Pnt2d(*end)).Value()
        builder.Add(BRepBuilderAPI_MakeEdge(segment, surface, segment.FirstParameter(),
                                            segment.LastParameter()).Edge())
    wire = builder.Wire()
    BRepLib.BuildCurves3d_s(wire)
    return SimpleNamespace(wrapped=wire)


def spline_face(u0, u1, reversed_face=False):
    """The converter's B-spline face for the rectangle [u0, u1] x [0, 4] on the periodic ring."""
    surface = ring_surface()
    entity = SimpleNamespace(index=1, reversed=False, u_range=None, v_range=None,
                             u_knots=(0., PERIOD), v_knots=(0., HEIGHT))
    face = SimpleNamespace(index=0, reversed=reversed_face)
    converter = a.CadQueryConverter(model(()))
    with mock.patch.object(converter, '_bspline_geometry', return_value=surface), \
            mock.patch.object(converter, '_wire', return_value=rectangle_wire(surface, u0, u1)):
        return converter._bspline_face(face, entity, (SimpleNamespace(index=2),), _Placement(None, 1.))


def area(face):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face.wrapped, properties)
    return properties.Mass()


def uv_box(face):
    from OCP.BRepTools import BRepTools

    return BRepTools.UVBounds_s(face.wrapped)


def disagreeing_triangles(face):
    """Triangles of the tessellated face whose winding runs against the face normal at a node."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepGProp import BRepGProp_Face
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopLoc import TopLoc_Location
    from OCP.gp import gp_Pnt, gp_Vec

    shape = face.wrapped
    BRepMesh_IncrementalMesh(shape, .05, False, .2, True)
    triangulation = BRep_Tool.Triangulation_s(shape, TopLoc_Location())
    normals = BRepGProp_Face(shape)
    bad = 0
    for i in range(1, triangulation.NbTriangles() + 1):
        n1, n2, n3 = triangulation.Triangle(i).Get()
        if shape.Orientation() == TopAbs_REVERSED:
            n2, n3 = n3, n2
        p1, p2, p3 = (triangulation.Node(n) for n in (n1, n2, n3))
        winding = gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3))
        for n in (n1, n2, n3):
            uv, point, normal = triangulation.UVNode(n), gp_Pnt(), gp_Vec()
            normals.Normal(uv.X(), uv.Y(), point, normal)
            if winding.Dot(normal) <= 0:
                bad += 1
                break
    return triangulation.NbTriangles(), bad


def seam_face(u0):
    """The converter's B-spline face over the whole period [u0, u0 + 8] x [0, 4]: its loop uses one seam edge twice."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepTools import BRepTools

    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD, TopAbs_REVERSED
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Vec2d

    surface = ring_surface()
    full = BRepBuilderAPI_MakeFace(surface, 0., PERIOD, 0., HEIGHT, 1e-7).Face()
    edges, explorer = [], TopExp_Explorer(full, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        explorer.Next()
        if not any(edge.IsSame(other) for other in edges):
            edges.append(edge)
    builder = BRep_Builder()
    for edge in edges:  # every pcurve moved by u0: the same face in the chart [u0, u0 + 8]
        first, last = BRep_Tool.Range_s(edge, full)

        def moved(orientation):
            curve = BRep_Tool.CurveOnSurface_s(TopoDS.Edge_s(edge.Oriented(orientation)), full, first, last).Copy()
            curve.Translate(gp_Vec2d(u0, 0.))
            return curve

        if BRep_Tool.IsClosed_s(edge, full):
            builder.UpdateEdge(edge, moved(TopAbs_FORWARD), moved(TopAbs_REVERSED), full, 1e-7)
        else:
            builder.UpdateEdge(edge, moved(edge.Orientation()), full, 1e-7)
        builder.Range(edge, full, first, last)
    wire = SimpleNamespace(wrapped=BRepTools.OuterWire_s(full))
    entity = SimpleNamespace(index=1, reversed=False, u_range=None, v_range=None,
                             u_knots=(0., PERIOD), v_knots=(0., HEIGHT))
    converter = a.CadQueryConverter(model(()))
    with mock.patch.object(converter, '_bspline_geometry', return_value=surface), \
            mock.patch.object(converter, '_wire', return_value=wire):
        face = converter._bspline_face(SimpleNamespace(index=0, reversed=False), entity,
                                       (SimpleNamespace(index=2),), _Placement(None, 1.))
    return converter, face


def seam_pcurve_us(face):
    """The constant u of both pcurves of every seam edge of ``face``."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD, TopAbs_REVERSED
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    seams, seen = [], []
    explorer = TopExp_Explorer(face.wrapped, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        explorer.Next()
        if not BRep_Tool.IsClosed_s(edge, face.wrapped) or any(edge.IsSame(other) for other in seen):
            continue
        seen.append(edge)
        us = []
        for orientation in (TopAbs_FORWARD, TopAbs_REVERSED):
            curve = BRepAdaptor_Curve2d(TopoDS.Edge_s(edge.Oriented(orientation)), face.wrapped)
            ends = [curve.Value(t).X() for t in (curve.FirstParameter(), curve.LastParameter())]
            us.append(ends)
        seams.append(us)
    return seams


class KnotPeriodTests(unittest.TestCase):
    def test_whole_period_face_with_a_seam_moves_with_both_seam_pcurves(self):
        converter, face = seam_face(-PERIOD)
        self.assertTrue(face.isValid())
        u0, u1, _, _ = uv_box(face)
        self.assertAlmostEqual(u0, 0., places=9)
        self.assertAlmostEqual(u1, PERIOD, places=9)
        self.assertEqual([record['face'] for record in converter.knot_period_faces], [0])
        self.assertAlmostEqual(area(face), area(seam_face(0.)[1]), places=9)
        seams = seam_pcurve_us(face)
        self.assertEqual(len(seams), 1)
        # Both pcurves of the seam stay isolines, one on each end of the knot interval.
        self.assertEqual(sorted(round(u, 9) for u, _ in seams[0]), [0., PERIOD])
        for first, last in seams[0]:
            self.assertAlmostEqual(first, last, places=9)
        triangles, bad = disagreeing_triangles(face)
        self.assertGreater(triangles, 0)
        self.assertEqual(bad, 0)

    def test_face_a_whole_period_away_is_moved_into_the_knot_interval(self):
        native = spline_face(2., 6.)
        for turns in (-1, -2, 1):
            for reversed_face in (False, True):
                with self.subTest(turns=turns, reversed_face=reversed_face):
                    face = spline_face(2. + turns * PERIOD, 6. + turns * PERIOD, reversed_face)
                    self.assertTrue(face.isValid())
                    u0, u1, v0, v1 = uv_box(face)
                    self.assertAlmostEqual(u0, 2., places=9)
                    self.assertAlmostEqual(u1, 6., places=9)
                    self.assertAlmostEqual(area(face), area(native), places=9)
                    triangles, bad = disagreeing_triangles(face)
                    self.assertGreater(triangles, 0)
                    self.assertEqual(bad, 0)

    def test_face_in_the_knot_interval_or_across_its_end_is_unchanged(self):
        for u0, u1 in ((2., 6.), (0., PERIOD), (-2., 2.), (6., 10.)):
            with self.subTest(u0=u0, u1=u1):
                face = spline_face(u0, u1)
                self.assertTrue(face.isValid())
                box = uv_box(face)
                self.assertAlmostEqual(box[0], u0, places=9)
                self.assertAlmostEqual(box[1], u1, places=9)


if __name__ == '__main__':
    unittest.main()
