"""A FixMissingSeam seam that lands within tolerance beside an existing rim vertex.

The heal (`_heal_approximated_face`, `ShapeFix_Face.FixMissingSeam`) runs the chart seam of a periodic face bounded by
stored fits along one ruling. When the rim vertex of the other loop is off that ruling by less than its tolerance,
the seam gets a new vertex beside it and the rim edge is split into a piece shorter than the tolerance. Such a piece
collapses when meshed, and its partner face inherits it when sewn. The heal must re-seat the seam on the existing
vertex and drop the piece, and only when the re-seated face passes the heal's own checks.

Fixture (synthetic, OCC only): a cylinder band r = 2, 0 <= z <= 4 without a seam; the bottom rim has vertices at
u = 0 and pi (the seam runs through u = 0), the top rim at u = OFFSET and OFFSET + pi with vertex tolerance TOL.
"""

from __future__ import annotations

import importlib.util
import math
import unittest
from unittest import mock

from cq_acis import CadQueryConverter
from cq_acis.cadquery import _ReseatRefused
from test_seam_junctions import (
    BOTTOM, BOTTOM_ANGLES, EDGE_TOL, HEIGHT, PLACEMENT, RADIUS, SHELL, SIDE, TOP, rim, shell_model, solid_volume,
)

OCP_AVAILABLE = importlib.util.find_spec("OCP") is not None

TOL = 1e-3  # rim vertex tolerance (as fitted rims carry)
OFFSET = 4e-6  # rad: the top vertex is RADIUS * OFFSET = 8e-6 mm off the seam ruling, far inside TOL


def band(offset=OFFSET, tolerance=TOL, top_angles=None, bottom_angles=BOTTOM_ANGLES):
    from OCP.BRep import BRep_Builder
    from OCP.Geom import Geom_CylindricalSurface
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt
    from OCP.TopoDS import TopoDS_Face, TopoDS_Wire
    builder = BRep_Builder()
    cylinder = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)), RADIUS)
    face = TopoDS_Face()
    builder.MakeFace(face, cylinder, EDGE_TOL)
    top = rim(HEIGHT, top_angles or (offset, offset + math.pi), cylinder, tolerance=tolerance)
    for edges, forward in ((rim(0.0, bottom_angles, cylinder, tolerance=tolerance), True), (top, False)):
        wire = TopoDS_Wire()
        builder.MakeWire(wire)
        for edge in (edges if forward else reversed(edges)):
            builder.Add(wire, edge if forward else edge.Reversed())
        builder.Add(face, wire)
    return face


def disk(z, angles, up, tolerance=TOL):
    from OCP.BRep import BRep_Builder
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
    from OCP.TopoDS import TopoDS, TopoDS_Wire
    builder = BRep_Builder()
    wire = TopoDS_Wire()
    builder.MakeWire(wire)
    for edge in rim(z, angles, tolerance=tolerance):
        builder.Add(wire, edge)
    face = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), wire).Face()
    return face if up else TopoDS.Face_s(face.Reversed())


def heal(face):
    c = CadQueryConverter(shell_model())
    healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(face))
    return c, healed


def boundary(face):
    """(seam edges, other edges) of a face, with each edge's length."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.GCPnts import GCPnts_AbscissaPoint
    seams, others = [], []
    for edge in face.Edges():
        length = GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(edge.wrapped))
        (seams if BRep_Tool.IsClosed_s(edge.wrapped, face.wrapped) else others).append((edge, length))
    return seams, others


def copied_seam_vertex(healed, top=True):
    """`healed` with its top (or bottom) seam vertex replaced by a copy at the same point and tolerance."""
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.BRepTools import BRepTools_ReShape
    from OCP.TopAbs import TopAbs_FORWARD
    from OCP.TopoDS import TopoDS, TopoDS_Vertex
    from cq_acis import _seam_junctions as J
    vertex = next(v for v in J._seam_vertices(healed.wrapped) if (BRep_Tool.Pnt_s(v).Z() > HEIGHT / 2) == top)
    copy = TopoDS_Vertex()
    BRep_Builder().MakeVertex(copy, BRep_Tool.Pnt_s(vertex), BRep_Tool.Tolerance_s(vertex))
    reshape = BRepTools_ReShape()
    reshape.Replace(vertex.Oriented(TopAbs_FORWARD), copy)
    return healed.__class__(TopoDS.Face_s(reshape.Apply(healed.wrapped)))


def boundary_length(edge):
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.GCPnts import GCPnts_AbscissaPoint
    return GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(edge.wrapped))


def tolerances(face):
    """(sorted vertex tolerances, sorted edge tolerances) of a face."""
    from OCP.BRep import BRep_Tool
    return (sorted(BRep_Tool.Tolerance_s(v.wrapped) for v in face.Vertices()),
            sorted(BRep_Tool.Tolerance_s(e.wrapped) for e in face.Edges()))


@unittest.skipUnless(OCP_AVAILABLE, "needs OCP")
class SeamVertexReseatTests(unittest.TestCase):
    def assert_reseated(self, source, healed, c):
        from OCP.BRep import BRep_Tool
        from OCP.TopExp import TopExp
        seams, others = boundary(healed)
        self.assertEqual(len(seams), 1)
        self.assertEqual(len(others), 4)  # two bottom pieces, two top pieces: no micro piece
        self.assertGreater(min(length for _, length in others), 1.0)
        sources = [v.toTuple() for v in self.source_vertices(source)]
        seam = seams[0][0].wrapped
        for end in (TopExp.FirstVertex_s(seam), TopExp.LastVertex_s(seam)):
            point = BRep_Tool.Pnt_s(end).Coord()
            # both seam ends sit exactly on source rim vertices
            self.assertLess(min(math.dist(point, v) for v in sources), 1e-12)
        self.assertTrue(healed.isValid())
        self.assertAlmostEqual(healed.Area(), 2 * math.pi * RADIUS * HEIGHT, delta=1e-6)
        [record] = c.approximated_face_repairs
        self.assertEqual((record["source_edges"], record["boundary_pieces"]), (4, 4))
        [seat] = record["reseated_seam_vertices"]
        self.assertAlmostEqual(seat["gap_mm"], RADIUS * OFFSET, delta=1e-7)
        self.assertLessEqual(seat["piece_length_mm"], seat["vertex_tolerance_mm"])

    def source_vertices(self, source):
        return CadQueryConverter(shell_model()).cq.Face(source).Vertices()

    def test_seam_is_seated_on_the_rim_vertex_beside_it(self):
        source = band()
        c, healed = heal(source)
        self.assert_reseated(source, healed, c)

    def test_reversed_face_keeps_its_sense(self):
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.TopoDS import TopoDS
        source = TopoDS.Face_s(band().Reversed())
        c, healed = heal(source)
        self.assertEqual(healed.wrapped.Orientation(), TopAbs_REVERSED)
        self.assert_reseated(source, healed, c)

    def test_shell_with_the_partner_rim_closes_without_a_micro_edge(self):
        from OCP.BRepCheck import BRepCheck_NoError, BRepCheck_Shell
        faces = {SIDE: band(), TOP: disk(HEIGHT, (OFFSET, OFFSET + math.pi), True),
                 BOTTOM: disk(0.0, BOTTOM_ANGLES, False)}
        model = shell_model(len(faces))
        c = CadQueryConverter(model)

        def face(entity, placement):
            shape = c.cq.Face(faces[entity.index])
            return c._heal_approximated_face(entity, shape) if entity.index == SIDE else shape
        with mock.patch.object(c, "_face", side_effect=face):
            [shell] = c._shell(model.entities[SHELL], PLACEMENT)
        check = BRepCheck_Shell(shell.wrapped)
        self.assertEqual((check.Closed(), check.Orientation()), (BRepCheck_NoError, BRepCheck_NoError))
        self.assertGreater(min(length for f in shell.Faces() for _, length in boundary(f)[1]), 1.0)
        self.assertAlmostEqual(solid_volume(shell), math.pi * RADIUS ** 2 * HEIGHT, delta=1e-3)

    def test_vertex_beyond_its_tolerance_is_a_real_boundary(self):
        """A top vertex 0.02 mm off the ruling (tolerance 1e-3): the split piece is kept, as before."""
        offset = 0.01
        c, healed = heal(band(offset=offset))
        seams, others = boundary(healed)
        self.assertEqual(len(others), 5)
        self.assertAlmostEqual(min(length for _, length in others), RADIUS * offset, delta=1e-6)
        self.assertNotIn("reseated_seam_vertices", c.approximated_face_repairs[0])

    def test_mirrored_face_is_reseated_and_keeps_its_sense(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
        from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf
        from OCP.TopoDS import TopoDS
        mirror = gp_Trsf()
        mirror.SetMirror(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)))  # the plane x = 0
        for reversed_ in (False, True):
            with self.subTest(reversed=reversed_):
                built = band()
                source = TopoDS.Face_s(BRepBuilderAPI_Transform(built.Reversed() if reversed_ else built,
                                                                mirror, True).Shape())
                c, healed = heal(source)
                self.assertEqual(healed.wrapped.Orientation(), source.Orientation())
                self.assert_reseated(source, healed, c)

    def stock_and_patched(self, source, **patches):
        """The heal with the re-seat disabled, and the heal under `patches` (attributes of the Face class)."""
        stock_c = CadQueryConverter(shell_model())
        with mock.patch.object(stock_c, "_reseat_seam_vertices", return_value=None):
            stock = stock_c._heal_approximated_face(shell_model().entities[SIDE], stock_c.cq.Face(source))
        c = CadQueryConverter(shell_model())
        with mock.patch.multiple(c.cq.Face, **patches):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(source))
        return stock_c, stock, c, healed

    def assert_kept_as_stock(self, stock_c, stock, c, healed, reason):
        self.assertEqual(len(boundary(healed)[1]), len(boundary(stock)[1]))
        [record], [expected] = c.approximated_face_repairs, stock_c.approximated_face_repairs
        self.assertNotIn("reseated_seam_vertices", record)
        self.assertIn(reason, record.pop("reseat_refused"))
        self.assertEqual(record, expected)

    def test_invalid_reseat_keeps_the_heal_as_before(self):
        """Only the re-seated face (four boundary pieces) is reported invalid; the stock heal result is kept."""
        from OCP.BRepCheck import BRepCheck_Analyzer
        real = lambda face: BRepCheck_Analyzer(face.wrapped).IsValid()  # noqa: E731
        self.assert_kept_as_stock(*self.stock_and_patched(
            band(), isValid=lambda face: real(face) and len(boundary(face)[1]) != 4), "invalid")

    def test_area_change_beyond_the_seam_move_keeps_the_heal_as_before(self):
        """The re-seated face reports 1 mm2 more area than the gap x seam length bound allows: refused."""
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps

        def area(face):
            properties = GProp_GProps()
            BRepGProp.SurfaceProperties_s(face.wrapped, properties)
            return properties.Mass() + (1.0 if len(boundary(face)[1]) == 4 else 0.0)
        self.assert_kept_as_stock(*self.stock_and_patched(band(), Area=area), "area change")

    def test_a_failing_reseat_is_recorded_and_keeps_the_heal(self):
        source = band()
        stock_c = CadQueryConverter(shell_model())
        with mock.patch.object(stock_c, "_reseat_seam_vertices", return_value=None):
            stock = stock_c._heal_approximated_face(shell_model().entities[SIDE], stock_c.cq.Face(source))
        c = CadQueryConverter(shell_model())
        with mock.patch.object(c, "_reseat_seam_vertices", side_effect=RuntimeError("injected")):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(source))
        self.assert_kept_as_stock(stock_c, stock, c, healed, "RuntimeError: injected")

    def test_a_whole_short_source_edge_at_the_seam_is_kept(self):
        """The top rim has its own vertex on the seam ruling and a whole source edge OFFSET long beside it.

        The seam splits the bottom rim (one piece more than the source), not the top rim, so that edge is not a
        fragment: it must stay, and no re-seat happens."""
        source = band(top_angles=(0.0, OFFSET, math.pi), bottom_angles=(0.5, 0.5 + math.pi))
        c, healed = heal(source)
        others = boundary(healed)[1]
        self.assertEqual(len(others), 6)
        self.assertAlmostEqual(min(length for _, length in others), RADIUS * OFFSET, delta=1e-9)
        [record] = c.approximated_face_repairs
        self.assertNotIn("reseated_seam_vertices", record)
        self.assertEqual(record["boundary_pieces"], 6)

    def test_a_whole_short_source_edge_beside_a_copied_seam_vertex_is_kept(self):
        """As above, but the healed seam ends on a copy of the source vertex (ShapeFix may copy vertices), so the
        seam vertex looks new and the whole OFFSET-long source edge looks like a micro piece. Nothing splits its
        source curve, so it is not a fragment: the re-seat is refused with that reason and the edge stays."""
        source = band(top_angles=(0.0, OFFSET, math.pi), bottom_angles=(0.5, 0.5 + math.pi))
        c = CadQueryConverter(shell_model())
        real = c._reseat_seam_vertices
        with mock.patch.object(c, "_reseat_seam_vertices",
                               side_effect=lambda src, healed, *rest: real(src, copied_seam_vertex(healed), *rest)):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(source))
        others = boundary(healed)[1]
        self.assertEqual(len(others), 6)
        self.assertAlmostEqual(min(length for _, length in others), RADIUS * OFFSET, delta=1e-9)
        [record] = c.approximated_face_repairs
        self.assertNotIn("reseated_seam_vertices", record)
        self.assertIn("whole source edge", record["reseat_refused"])

    def test_a_kept_whole_edge_is_recorded_beside_an_accepted_reseat(self):
        """A piece kept as a whole source edge is listed in the record also when another piece is re-seated."""
        c = CadQueryConverter(shell_model())
        real = c._reseat_seam_vertices

        def reseat(src, healed, skipped):
            seated = real(src, healed, skipped)
            skipped.append("a 1e-05 mm piece is a whole source edge, not a split fragment")
            return seated
        with mock.patch.object(c, "_reseat_seam_vertices", side_effect=reseat):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(band()))
        [record] = c.approximated_face_repairs
        self.assertEqual(len(record["reseated_seam_vertices"]), 1)
        self.assertEqual(len(boundary(healed)[1]), 4)
        self.assertIn("whole source edge", record["reseat_refused"])

    def test_a_refused_reseat_leaves_every_tolerance_as_the_stock_heal(self):
        """Rim tolerance 1e-7 below the 8e-6 gap: the re-seat would raise the kept rim vertex's tolerance. When it
        is refused (the re-seated face reported invalid), every vertex and edge tolerance of the returned face and
        of the source face equals the stock heal's."""
        from OCP.BRepCheck import BRepCheck_Analyzer
        stock_c = CadQueryConverter(shell_model())
        stock_source = stock_c.cq.Face(band(tolerance=1e-7))
        with mock.patch.object(stock_c, "_reseat_seam_vertices", return_value=None):
            stock = stock_c._heal_approximated_face(shell_model().entities[SIDE], stock_source)
        c = CadQueryConverter(shell_model())
        source = c.cq.Face(band(tolerance=1e-7))
        invalid = lambda face: BRepCheck_Analyzer(face.wrapped).IsValid() and len(boundary(face)[1]) != 4  # noqa
        with mock.patch.object(c.cq.Face, "isValid", invalid):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], source)
        self.assertIn("invalid", c.approximated_face_repairs[0]["reseat_refused"])
        self.assertEqual(tolerances(healed), tolerances(stock))
        self.assertEqual(tolerances(source), tolerances(stock_source))

    def test_a_seam_vertex_beside_two_rim_vertices_is_refused(self):
        """The seam vertex reaches a rim vertex through two qualifying pieces (here the micro piece offered twice,
        as two fragments on both sides of one seam vertex would be): ambiguous, refused."""
        class Doubled:
            def __init__(self, face):
                self.wrapped, self.face = face.wrapped, face

            def Edges(self):
                edges = self.face.Edges()
                return edges + [min(edges, key=lambda e: boundary_length(e))]

            def Vertices(self):
                return self.face.Vertices()
        c = CadQueryConverter(shell_model())
        real = c._reseat_seam_vertices
        with mock.patch.object(c, "_reseat_seam_vertices",
                               side_effect=lambda src, healed, *rest: real(src, Doubled(healed), *rest)):
            healed = c._heal_approximated_face(shell_model().entities[SIDE], c.cq.Face(band()))
        [record] = c.approximated_face_repairs
        self.assertNotIn("reseated_seam_vertices", record)
        self.assertIn("one seam vertex beside two source vertices", record["reseat_refused"])
        self.assertEqual(len(boundary(healed)[1]), record["boundary_pieces"])

    def test_a_healed_edge_off_the_source_curves_is_refused(self):
        c, healed = heal(band())
        other = CadQueryConverter(shell_model()).cq.Face(band())
        with self.assertRaises(_ReseatRefused) as caught:
            c._reseat_seam_vertices(other, healed)
        self.assertIn("a boundary edge is not on a source curve", str(caught.exception))

    def reshape_refusal(self, fake):
        """The heal with `OCP.BRepTools.BRepTools_ReShape` replaced by `fake`; returns the recorded refusal."""
        with mock.patch("OCP.BRepTools.BRepTools_ReShape", fake):
            c, healed = heal(band())
        [record] = c.approximated_face_repairs
        self.assertNotIn("reseated_seam_vertices", record)
        self.assertEqual(len(boundary(healed)[1]), 5)
        return record["reseat_refused"]

    def test_a_dropped_piece_left_on_the_face_is_refused(self):
        class Unchanged:
            def Replace(self, *args): pass
            def Remove(self, *args): pass
            def Apply(self, shape): return shape
        self.assertIn("a dropped piece is still on the re-seated face", self.reshape_refusal(Unchanged))

    def test_a_reseated_edge_off_the_source_curves_is_refused(self):
        foreign = heal(band())[1].wrapped

        class Foreign:
            def Replace(self, *args): pass
            def Remove(self, *args): pass
            def Apply(self, shape): return foreign
        self.assertIn("a re-seated boundary edge is not on a source curve", self.reshape_refusal(Foreign))

    def test_a_reseated_face_missing_a_source_curve_is_refused(self):
        from OCP.BRep import BRep_Tool
        from OCP.BRepTools import BRepTools_ReShape
        from OCP.TopoDS import TopoDS

        class DropsABottomEdge:
            def __init__(self):
                self.real = BRepTools_ReShape()
            def Replace(self, *args): self.real.Replace(*args)
            def Remove(self, *args): self.real.Remove(*args)
            def Apply(self, shape):
                face = CadQueryConverter(shell_model()).cq.Face(TopoDS.Face_s(self.real.Apply(shape)))
                bottom = next(e for e in face.Edges() if not BRep_Tool.IsClosed_s(e.wrapped, face.wrapped)
                              and e.Center().z < HEIGHT / 2)
                more = BRepTools_ReShape()
                more.Remove(bottom.wrapped)
                return more.Apply(face.wrapped)
        self.assertIn("the re-seated face no longer carries every source curve",
                      self.reshape_refusal(DropsABottomEdge))


if __name__ == "__main__":
    unittest.main()
