"""Edges that sewing leaves with only half of their range flags (synthetic geometry only).

A prism whose front is a flat strip that runs into a quarter cylinder. One B-spline is the edge there: a line and an arc,
C0 because the speed changes where they meet, with a parameter range that ends at zero. ``BRepLib::SameParameter`` raises
an exception for its pcurve on the end planes, and sewing keeps the edge without its *same range* flag.
"""
import math
import unittest
from collections import Counter
from unittest import mock

from cq_acis import CadQueryConversionError, CadQueryConverter, _occt_shapes as occt
from cq_acis._sewn_ranges import METHOD, _largest_distance, restore_same_range
from cq_acis.cadquery import _DEFAULT_SEWING_TOLERANCE as LIMIT
from test_nonmanifold_split import LUMP, PLACEMENT, explore, face_side_effect, topology_model

HEIGHT, VOLUME = 2., 2. * (1. + math.pi / 4)
BOTTOM, TOP, FRONT, BACK, LEFT = range(3, 8)
LOOPS = {
    BOTTOM: [[('b0', True), ('b2', True), ('b1', True)]],
    TOP: [[('t0', False), ('t1', False), ('t2', False)]],
    FRONT: [[('b0', False), ('v1', False), ('t0', True), ('v0', True)]],
    BACK: [[('b1', False), ('v2', False), ('t1', True), ('v1', True)]],
    LEFT: [[('b2', False), ('v0', False), ('t2', True), ('v2', True)]],
}
A, B, C = (0., 0.), (2., 1.), (0., 1.)
# The path from A to B as (pole, weight) and as (knot, multiplicity).
LINE = [((0., 0.), 1.), ((.5, 0.), 1.)]
ARC = [((1., 0.), 1.), ((2., 0.), math.sqrt(.5)), ((2., 1.), 1.)]
PATH = LINE + ARC, [(-2., 3), (-1., 2), (0., 3)]
# The kernel compares an edge with its pcurve at 23 parameters, 1/11 apart here. The spike lies between two of them, and
# between two of 23 in the line alone.
SPIKE, FROM, TO = .01, -1.54, -1.51


def out_of_step(middle):
    """The path with the knot between the line and the arc at another parameter."""
    return PATH[0], [(-2., 3), (middle, 2), (0., 3)]


def with_spike(middle, size=SPIKE):
    """The path with a spike in its line: with a knot at the tip, or without one when the tip is in the ``middle``."""
    a, b, c = FROM, (FROM + TO) / 2, TO

    def at(t, off=0.):
        return (t + 2., off), 1.
    if middle:  # The two knots lie on the path, the pole between them does not.
        poles = [at(a), at(b, 2 * size), at(c)]
        knots = [(a, 2), (c, 2)]
    else:
        poles = [at(a), at((a + b) / 2, size / 2), at(b, size), at((b + c) / 2, size / 2), at(c)]
        knots = [(a, 2), (b, 2), (c, 2)]
    return ([at(-2.), at((a - 2.) / 2), *poles, at((c - 1.) / 2), *ARC], [(-2., 3), *knots, (-1., 2), (0., 3)])


def array(kind, values):
    result = kind(1, len(values))
    for position, value in enumerate(values, 1):
        result.SetValue(position, value)
    return result


def spline(path, height=None, degree=2):
    """The path as a curve at a height, or as a curve in the plane."""
    from OCP.Geom import Geom_BSplineCurve
    from OCP.Geom2d import Geom2d_BSplineCurve
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array1OfPnt2d
    from OCP.gp import gp_Pnt, gp_Pnt2d
    poles, knots = path
    points = (array(TColgp_Array1OfPnt2d, [gp_Pnt2d(*p) for p, _ in poles]) if height is None
              else array(TColgp_Array1OfPnt, [gp_Pnt(*p, height) for p, _ in poles]))
    return (Geom2d_BSplineCurve if height is None else Geom_BSplineCurve)(
        points, array(TColStd_Array1OfReal, [w for _, w in poles]), array(TColStd_Array1OfReal, [k for k, _ in knots]),
        array(TColStd_Array1OfInteger, [m for _, m in knots]), degree)


def edges_of(shape):
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopoDS import TopoDS
    return [TopoDS.Edge_s(edge) for edge in explore(shape, TopAbs_EDGE)]


def end_face(height, up, path=PATH, edge=PATH):
    """A planar end of the prism, with ``path`` as the pcurve of its curved edge and ``edge`` as the 3D curve."""
    from OCP.BRep import BRep_Builder
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.Geom import Geom_Plane
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
    plane = Geom_Plane(gp_Pln(gp_Pnt(0, 0, height), gp_Dir(0, 0, 1)))
    curved = BRepBuilderAPI_MakeEdge(spline(edge, height)).Edge()
    BRep_Builder().UpdateEdge(curved, spline(path), plane, TopLoc_Location(), 1e-7)
    maker = BRepBuilderAPI_MakeWire(curved)
    for start, end in ((B, C), (C, A)):
        maker.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(*start, height), gp_Pnt(*end, height)).Edge())
    face = BRepBuilderAPI_MakeFace(plane, maker.Wire(), True).Face()
    return face if up else TopoDS.Face_s(face.Reversed())


def front_face(path=PATH):
    """The strip between the two curved edges, as a B-spline surface whose rows of poles are ``path``."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.Geom import Geom_BSplineSurface
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.gp import gp_Pnt
    poles, knots = path
    points, weights = TColgp_Array2OfPnt(1, len(poles), 1, 2), TColStd_Array2OfReal(1, len(poles), 1, 2)
    for row, (point, weight) in enumerate(poles, 1):
        for column, height in enumerate((0., HEIGHT), 1):
            points.SetValue(row, column, gp_Pnt(*point, height))
            weights.SetValue(row, column, weight)
    surface = Geom_BSplineSurface(
        points, weights, array(TColStd_Array1OfReal, [k for k, _ in knots]), array(TColStd_Array1OfReal, [0., HEIGHT]),
        array(TColStd_Array1OfInteger, [m for _, m in knots]), array(TColStd_Array1OfInteger, [2, 2]), 2, 1)
    return BRepBuilderAPI_MakeFace(surface, 1e-7).Face()


def polygon(*corners):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
    from OCP.gp import gp_Pnt
    maker = BRepBuilderAPI_MakePolygon()
    for corner in corners:
        maker.Add(gp_Pnt(*corner))
    maker.Close()
    return BRepBuilderAPI_MakeFace(maker.Wire()).Face()


def wall(start, end):
    return polygon((*start, 0), (*end, 0), (*end, HEIGHT), (*start, HEIGHT))


def prism(**changed):
    faces = {BOTTOM: end_face(0., False), TOP: end_face(HEIGHT, True), FRONT: front_face(), BACK: wall(B, C),
             LEFT: wall(C, A)}
    return {**faces, **{globals()[name]: face for name, face in changed.items()}}


def scaled(faces, size):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Pnt, gp_Trsf
    scale = gp_Trsf()
    scale.SetScale(gp_Pnt(0, 0, 0), size)
    return {key: TopoDS.Face_s(BRepBuilderAPI_Transform(face, scale, True).Shape()) for key, face in faces.items()}


def mirrored(faces):
    """The faces as a mirroring placement leaves them: other geometry, with the material on the same side."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf
    mirror = gp_Trsf()
    mirror.SetMirror(gp_Ax2(gp_Pnt(5, 1, 0), gp_Dir(1, 2, 2)))
    return {key: TopoDS.Face_s(BRepBuilderAPI_Transform(face, mirror, True).Shape()) for key, face in faces.items()}


def moved(faces):
    """The same faces under a location of their own instead of moved geometry."""
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
    turn, shift = gp_Trsf(), gp_Trsf()
    turn.SetRotation(gp_Ax1(gp_Pnt(1, 2, 3), gp_Dir(1, 1, 0)), .7)
    shift.SetTranslation(gp_Vec(10, -4, 6))
    location = TopLoc_Location(turn).Multiplied(TopLoc_Location(shift))
    return {key: TopoDS.Face_s(face.Moved(location)) for key, face in faces.items()}


def volume(shape):
    """By adaptive integration: the default one misses .2 % at the knot between the line and the arc."""
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, properties, 1e-9)
    return properties.Mass()


def flags(shape):
    """How many edges have which (same range, same parameter) flags."""
    from OCP.BRep import BRep_Tool
    return Counter((BRep_Tool.SameRange_s(edge), BRep_Tool.SameParameter_s(edge)) for edge in edges_of(shape))


HALF_SET = Counter({(True, True): 7, (False, True): 2})


class SewnRangeTests(unittest.TestCase):
    def convert(self, faces, after_sewing=None):
        """(converter, solid or the raised error, sewn shapes); ``after_sewing`` can change a sewn shape."""
        c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
        sew, sewn = c._sew, []

        def record(built, tolerance=None):
            result = sew(built, tolerance)
            if after_sewing:
                after_sewing(result.wrapped)
            sewn.append(result.wrapped)
            return result
        with mock.patch.object(c, '_face', side_effect=face_side_effect(c, faces)), mock.patch.object(c, '_sew', record):
            try:
                return c, c._lump(c.model.entities[LUMP], PLACEMENT), sewn
            except CadQueryConversionError as error:
                return c, error, sewn

    def assert_refused(self, faces, after_sewing=None, message='shell is invalid', left=HALF_SET):
        c, error, sewn = self.convert(faces, after_sewing)
        self.assertIsInstance(error, CadQueryConversionError)
        self.assertIn(message, str(error))
        self.assertEqual(c.same_range_edges, [])
        self.assertEqual(flags(sewn[0]), left)
        return c

    def test_the_kernel_leaves_the_flag_off(self):
        """The defect itself: every face is valid, and only the flags make the sewn shell invalid."""
        faces = prism()
        c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
        built = [(key, c.cq.Face(face)) for key, face in faces.items()]
        self.assertTrue(all(face.isValid() for _, face in built))
        sewn = c._sew(built)
        self.assertEqual((sewn.isValid(), flags(sewn.wrapped)), (False, HALF_SET))

    def test_the_shell_is_built_with_unchanged_geometry(self):
        from OCP.BRep import BRep_Tool
        for name, place in (('as built', dict), ('mirrored', mirrored), ('located', moved)):
            with self.subTest(name):
                geometry = []

                def note(shape):
                    geometry.append([(BRep_Tool.Range_s(e), BRep_Tool.Tolerance_s(e)) for e in edges_of(shape)])
                c, solid, sewn = self.convert(place(prism()), note)
                self.assertNotIsInstance(solid, Exception, solid)
                self.assertTrue(solid.isValid())
                self.assertAlmostEqual(volume(solid.wrapped), VOLUME, places=6)
                self.assertEqual(sorted(c.source_faces(solid).values()), sorted(LOOPS))
                self.assertEqual(flags(solid.wrapped), Counter({(True, True): 9}))
                note(sewn[0])
                self.assertEqual(geometry[0], geometry[1])
                self.assertEqual(len(c.same_range_edges), 2)
                for record in c.same_range_edges:
                    self.assertEqual((record['shell'], record['method']), (2, METHOD))
                    self.assertLess(record['distance_mm'], 1e-12)
                    self.assertGreaterEqual(record['limit_mm'], 1e-7)
                    self.assertLessEqual(record['limit_mm'], LIMIT)

    def test_a_shell_without_the_defect_is_not_touched(self):
        from ocp_helpers import make_box
        c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
        self.assertEqual(restore_same_range(c.cq.Shape.cast(make_box(1, 2, 3)), LIMIT), [])
        shifted = PATH[0], [(knot + 5., count) for knot, count in PATH[1]]
        faces = prism(BOTTOM=end_face(0., False, shifted, shifted), TOP=end_face(HEIGHT, True, shifted, shifted),
                      FRONT=front_face(shifted))
        with mock.patch('cq_acis._sewn_ranges.restore_same_range') as restore:
            c, solid, _ = self.convert(faces)
        self.assertNotIsInstance(solid, Exception, solid)
        self.assertEqual((restore.call_count, c.same_range_edges), (0, []))

    def test_a_pcurve_that_leaves_the_edge_between_the_kernels_parameters_is_refused(self):
        """The kernel's own checks accept both faces and would accept the shell."""
        for middle in (False, True):
            with self.subTest(middle=middle):
                top = end_face(HEIGHT, True, with_spike(middle))
                self.assertTrue(occt.Shape.cast(top).isValid())
                self.assert_refused(prism(TOP=top))

    def test_an_edge_that_leaves_its_pcurves_between_the_kernels_parameters_is_refused(self):
        """The spike is in the 3D curve, which sewing takes from the first face."""
        bottom = end_face(0., False, edge=with_spike(False))
        self.assertTrue(occt.Shape.cast(bottom).isValid())
        self.assert_refused(prism(BOTTOM=bottom))

    def test_a_surface_that_leaves_the_edge_between_the_kernels_parameters_is_refused(self):
        """The pcurve is a straight line: only the knots of the surface tell where to look."""
        front = front_face(with_spike(False))
        self.assertTrue(occt.Shape.cast(front).isValid())
        for name, place in (('as built', dict), ('mirrored', mirrored), ('located', moved)):
            with self.subTest(name):
                self.assert_refused(place(prism(FRONT=front)))

    def test_the_second_pcurve_of_a_closed_surface_counts(self):
        """A chart seam has two pcurves in one representation; here the second one can have a spike."""
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder
        for spike, restored in ((0., 1), (SPIKE, 0)):
            with self.subTest(spike=spike):
                shape = BRepPrimAPI_MakeCylinder(1., 2.).Shape()
                (seam, item), = [(e, i) for e in edges_of(shape) for i in e.TShape().Curves() if i.IsCurveOnClosedSurface()]
                u = 2 * math.pi - item.PCurve().Value(0.).X()
                heights = [0., FROM + 2., (FROM + TO) / 2 + 2., TO + 2., 2.]
                second = spline(([((u + spike * (k == 2), v), 1.) for k, v in enumerate(heights)],
                                 [(v, 2 if v in (0., 2.) else 1) for v in heights]), degree=1)
                BRep_Builder().UpdateEdge(seam, item.PCurve(), second, item.Surface(), item.Location(), 1e-7)
                BRep_Builder().Range(seam, 0., 2.)
                BRep_Builder().SameRange(seam, False)
                self.assertEqual(len(restore_same_range(occt.Shape.cast(shape), LIMIT)), restored)
                self.assertEqual(BRep_Tool.SameRange_s(seam), bool(restored))

    def test_unequal_ranges_are_refused(self):
        """Also when they differ by less than the 1e-9 that the kernel's check allows."""
        from OCP.BRep import BRep_Builder, BRep_Tool

        def longer(by):
            def change(shape):
                for edge in edges_of(shape):
                    if not BRep_Tool.SameRange_s(edge):
                        item = next(i for i in edge.TShape().Curves() if i.IsCurveOnSurface())
                        item.SetRange(item.First() + by, item.Last())
                        BRep_Builder().SameRange(edge, False)
            return change
        for by in (1e-3, 5e-10):
            with self.subTest(by=by):
                self.assert_refused(prism(), longer(by))

    def test_curves_that_run_out_of_step_are_refused(self):
        """One face uses the same path at another speed. Sewing raises the tolerance of the edge to the distance."""
        from OCP.BRep import BRep_Tool
        for middle in (-1.1, -1.5):
            path = out_of_step(middle)
            for name, face in (('BOTTOM', end_face(0., False, path, path)), ('TOP', end_face(HEIGHT, True, path, path)),
                               ('FRONT', front_face(path))):
                self.assertTrue(occt.Shape.cast(face).isValid())
                for size in (1., 200.):
                    for place in (dict, mirrored, moved):
                        with self.subTest(middle=middle, face=name, size=size, place=place.__name__):
                            c, error, sewn = self.convert(place(scaled(prism(**{name: face}), size)))
                            self.assertIsInstance(error, CadQueryConversionError)
                            self.assertIn('shell is invalid', str(error))
                            self.assertEqual(c.same_range_edges, [])
                            half = [edge for edge in edges_of(sewn[0]) if not BRep_Tool.SameRange_s(edge)]
                            self.assertTrue(half)
                            self.assertGreater(max(map(BRep_Tool.Tolerance_s, half)), .1 * size)

    def test_the_shell_is_built_at_another_size(self):
        """The control of the test above: the same sizes and placements with curves in step."""
        for size in (.01, 200.):
            for place in (dict, mirrored, moved):
                with self.subTest(size=size, place=place.__name__):
                    c, solid, _ = self.convert(place(scaled(prism(), size)))
                    self.assertNotIsInstance(solid, Exception, solid)
                    self.assertAlmostEqual(volume(solid.wrapped) / size ** 3, VOLUME, places=6)
                    self.assertEqual(len(c.same_range_edges), 2)

    def test_the_bound_is_the_sewing_tolerance(self):
        """A spike below and above it, on an edge whose own tolerance is far wider."""
        from OCP.BRep import BRep_Tool

        def widen(shape):
            for edge in edges_of(shape):
                if not BRep_Tool.SameRange_s(edge):
                    edge.TShape().Tolerance(.05)
        for size, built in ((.9 * LIMIT, True), (1.1 * LIMIT, False)):
            with self.subTest(size=size):
                faces = prism(TOP=end_face(HEIGHT, True, with_spike(True, size)))
                if not built:
                    self.assert_refused(faces, widen)
                    continue
                c, solid, _ = self.convert(faces, widen)
                self.assertNotIsInstance(solid, Exception, solid)
                self.assertAlmostEqual(max(record['distance_mm'] for record in c.same_range_edges), size, places=9)
                self.assertEqual({record['limit_mm'] for record in c.same_range_edges}, {LIMIT})

    def test_a_tighter_tolerance_of_the_edge_counts(self):
        from OCP.BRep import BRep_Tool

        def tighten(value):
            def change(shape):
                for edge in edges_of(shape):
                    if not BRep_Tool.SameRange_s(edge):
                        edge.TShape().Tolerance(value)
            return change
        faces = prism(TOP=end_face(HEIGHT, True, with_spike(True, .5 * LIMIT)))
        c, solid, _ = self.convert(faces, tighten(.6 * LIMIT))
        self.assertNotIsInstance(solid, Exception, solid)
        self.assertEqual({record['limit_mm'] for record in c.same_range_edges}, {.6 * LIMIT})
        self.assert_refused(faces, tighten(.4 * LIMIT))

    def test_a_range_without_a_measurable_length_is_refused(self):
        """An endless range has no samples that prove anything, and an empty one has none at all."""
        from OCP.BRep import BRep_Builder
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.Geom import Geom_Line, Geom_Plane
        from OCP.Geom2d import Geom2d_Line
        from OCP.TopLoc import TopLoc_Location
        from OCP.gp import gp_Dir, gp_Dir2d, gp_Pln, gp_Pnt, gp_Pnt2d
        for first, last, distance in ((0., 1., 0.), (0., 0., math.inf), (1., 0., math.inf), (-2e100, 2e100, math.inf),
                                      (0., math.inf, math.inf), (math.nan, 1., math.inf)):
            with self.subTest(first=first, last=last):
                edge = BRepBuilderAPI_MakeEdge(Geom_Line(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 0., 1.).Edge()
                plane = Geom_Plane(gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)))
                line = Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(1, 0))
                BRep_Builder().UpdateEdge(edge, line, plane, TopLoc_Location(), 1e-7)
                for item in edge.TShape().Curves():
                    item.SetRange(first, last)
                self.assertEqual(_largest_distance(edge), distance)

    def test_a_check_that_raises_leaves_the_flags_off(self):
        c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
        sewn = c._sew([(key, c.cq.Face(face)) for key, face in prism().items()])
        with mock.patch.object(type(sewn), 'isValid', side_effect=RuntimeError('Standard_Failure')):
            self.assertEqual(restore_same_range(sewn, LIMIT), [])
        self.assertEqual(flags(sewn.wrapped), HALF_SET)

    def test_another_defect_in_the_shell_stays_refused(self):
        """The edges qualify, the shell does not: it is left as it was sewn."""
        crossed = polygon((*C, 0), (*A, HEIGHT), (*A, 0), (*C, HEIGHT))
        c, error, sewn = self.convert(prism(LEFT=crossed))
        self.assertIn('shell is invalid', str(error))
        self.assertEqual((flags(sewn[0])[False, True], c.same_range_edges), (2, []))

    def test_an_open_shell_is_refused_as_open(self):
        c, error, _ = self.convert({**prism(), LEFT: wall((9., 0.), (9., 1.))})
        self.assertEqual((error.code, c.same_range_edges), ('geometry.shell_open', []))

    def test_an_edge_that_is_not_marked_as_checked_is_left_alone(self):
        """Without both flags an edge was never said to fit: an ordinary one keeps its shell refused, a pole does not."""
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
        from OCP.TopoDS import TopoDS_Compound
        builder = BRep_Builder()

        def together(degenerated):
            c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
            sewn = c._sew([(key, c.cq.Face(face)) for key, face in prism().items()]).wrapped
            cone, compound = BRepPrimAPI_MakeCone(1., 0., 1.).Shape(), TopoDS_Compound()
            edge = next(e for e in edges_of(cone) if BRep_Tool.Degenerated_s(e) == degenerated)
            builder.SameParameter(edge, False)
            builder.SameRange(edge, False)
            builder.MakeCompound(compound)
            builder.Add(compound, sewn)
            builder.Add(compound, cone)
            return edge, compound
        for degenerated, restored in ((True, 2), (False, 0)):
            with self.subTest(degenerated=degenerated):
                edge, compound = together(degenerated)
                self.assertEqual(len(restore_same_range(occt.Shape.cast(compound), LIMIT)), restored)
                self.assertEqual((BRep_Tool.SameRange_s(edge), BRep_Tool.SameParameter_s(edge)), (False, False))
                self.assertEqual(flags(compound)[False, True], 2 - restored)

    def test_a_kernel_error_leaves_the_refusal(self):
        with mock.patch('OCP.Adaptor3d.Adaptor3d_CurveOnSurface', side_effect=RuntimeError('Standard_Failure')):
            self.assert_refused(prism())

    def test_an_attempt_that_is_dropped_leaves_no_record(self):
        """A shell sewn in source pairs, or with a split partner edge, can pass its checks and still be dropped."""
        from cq_acis import _paired_rings, _seam_junctions
        kept = {'shell': 99}

        def components(converter, *arguments):
            converter.same_range_edges.append({'shell': 2})
            return ()  # not one shell
        for name in ('pairs', 'junctions'):
            with self.subTest(name):
                c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
                c.same_range_edges.append(kept)
                shell = c.model.entities[2]
                with mock.patch.object(CadQueryConverter, '_closed_components', components):
                    if name == 'pairs':
                        with mock.patch.object(_paired_rings, 'same_sense_joins', side_effect=[[1], []]), \
                                mock.patch.object(_paired_rings, 'source_pairs', return_value=([], [])), \
                                mock.patch.object(_paired_rings, '_sew_pairs', return_value=[]), \
                                mock.patch.object(_paired_rings, '_joins', return_value=[]), \
                                mock.patch.object(c, '_sew'):
                            result = _paired_rings.components_in_source_pairs(c, shell, [], [], [], None, (0, 0))
                        self.assertIn('0 shells', c.paired_ring_refusals[0]['reason'])
                    else:
                        def attempt(converter, *arguments):
                            converter._closed_components()
                            raise _seam_junctions._Refused('component 0 volume is not positive')
                        with mock.patch.object(_seam_junctions, '_attempt', attempt):
                            result = _seam_junctions.split_seam_junctions(c, shell, [], [], 0, 0)
                self.assertIsNone(result)
                self.assertEqual(c.same_range_edges, [kept])


if __name__ == '__main__':
    unittest.main()
