"""Shells that the kernel turns inside out when it makes a solid of them (synthetic geometry only).

A prism over a closed periodic B-spline. The edge of one end uses the spline over the start of its knots, which is a valid
range, but the kernel computes the parameter box of that end too small. ``ShapeFix_Solid`` shoots one line from a point of
the first face to tell inside from outside; it misses that end and turns a right shell. The side and the other end use the
same curve with knots that start where their edges start, so the order of the faces decides.
"""
import math
import unittest
from itertools import permutations
from unittest import mock

import cq_acis as a
from cq_acis import _occt_shapes as occt
from test_nonmanifold_split import (
    BORE, OUTER, ROD_BOTTOM, ROD_SIDE, ROD_TOP, SLEEVE_BOTTOM, SLEEVE_TOP, TWO_BODY_LOOPS, PLACEMENT, _circle,
    cylinder_face, explore, face_side_effect, raw, topology_model,
)

N, R = a.NULL_REF, a.EntityRef
SPANS, START, HEIGHT = 8, -2, 5.
DISC, END, SIDE = 'disc', 'end', 'side'
# The orders of the faces for which the kernel turns the shell.
TURNED = [(DISC, END, SIDE), (DISC, SIDE, END), (END, DISC, SIDE)]


def curve(z=0., knot=START, radius=2., x=0.):
    """A closed periodic cubic B-spline with knots from ``knot``. The point at a parameter does not depend on ``knot``."""
    from OCP.Geom import Geom_BSplineCurve
    from OCP.TColgp import TColgp_Array1OfPnt
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
    from OCP.gp import gp_Pnt
    poles = TColgp_Array1OfPnt(1, SPANS)
    knots, multiplicities = TColStd_Array1OfReal(1, SPANS + 1), TColStd_Array1OfInteger(1, SPANS + 1)
    for i in range(SPANS):
        angle = 2 * math.pi * (i + knot) / SPANS
        poles.SetValue(i + 1, gp_Pnt(x + radius * math.cos(angle), radius * math.sin(angle), z))
    for i in range(SPANS + 1):
        knots.SetValue(i + 1, float(knot + i))
        multiplicities.SetValue(i + 1, 1)
    return Geom_BSplineCurve(poles, knots, multiplicities, 3, True)


def rim(up, *shape):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
    from OCP.TopoDS import TopoDS
    edge = BRepBuilderAPI_MakeEdge(curve(*shape), START, START + SPANS).Edge()
    return BRepBuilderAPI_MakeWire(edge if up else TopoDS.Edge_s(edge.Reversed())).Wire()


def end_face(up, *shape):
    """The region inside the curve on a horizontal plane that looks up or down."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
    z, x = shape[0], shape[3] if len(shape) > 3 else 0.
    plane = gp_Pln(gp_Pnt(x, 0, z), gp_Dir(0, 0, 1 if up else -1))
    return BRepBuilderAPI_MakeFace(plane, rim(up, *shape), True).Face()


def side_face(height, *shape):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.Geom import Geom_SurfaceOfLinearExtrusion
    from OCP.gp import gp_Dir
    surface = Geom_SurfaceOfLinearExtrusion(curve(*shape), gp_Dir(0, 0, 1))
    return BRepBuilderAPI_MakeFace(surface, float(START), float(START + SPANS), 0., height, 1e-7).Face()


def annulus(z, up):
    """The face between the curve and a circle around it."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
    edge = BRepBuilderAPI_MakeEdge(_circle(z, 3.)).Edge()
    outline = BRepBuilderAPI_MakeWire(edge if up else TopoDS.Edge_s(edge.Reversed())).Wire()
    face = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1 if up else -1)), outline, True)
    face.Add(rim(not up, z))
    return face.Face()


def prism(knot=START - SPANS + 2, z=0., height=HEIGHT, radius=2., x=0.):
    """The faces of a prism, all looking out of it. The end ``DISC`` has knots from ``knot``: START is the plain case."""
    return {DISC: end_face(False, z, knot, radius, x), END: end_face(True, z + height, START, radius, x),
            SIDE: side_face(height, z, START, radius, x)}


def reversed_faces(faces, *names):
    from OCP.TopoDS import TopoDS
    return {name: TopoDS.Face_s(face.Reversed()) if name in (names or faces) else face for name, face in faces.items()}


def ordered(faces, order=TURNED[0]):
    return [faces[name] for name in order]


def area(radius=2.):
    """The area inside the curve, from points on it."""
    points = [curve(radius=radius).Value(START + SPANS * k / 4096) for k in range(4096)]
    return sum(p.X() * q.Y() - q.X() * p.Y() for p, q in zip(points, points[1:] + points[:1])) / 2


def mesh_volume(shape):
    """The volume of a fine triangulation; it does not use the parameter box."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Vec
    BRepMesh_IncrementalMesh(shape.wrapped, 1e-3, False, .05, False)
    total = 0.
    for face in explore(shape.wrapped, TopAbs_FACE):
        location = TopLoc_Location()
        mesh = BRep_Tool.Triangulation_s(TopoDS.Face_s(face), location)
        for i in range(1, mesh.NbTriangles() + 1):
            p, q, r = (gp_Vec(mesh.Node(n).Transformed(location.Transformation()).XYZ()) for n in mesh.Triangle(i).Get())
            total += p.Dot(q.Crossed(r)) / 6 * (-1 if face.Orientation() == TopAbs_REVERSED else 1)
    return total


def body(*lumps):
    """(model, faces by source index) of a body: every lump is a list of shells, every shell a list of faces."""
    entities, built = [None], {}

    def add(make):
        entities.append(None)
        entities[-1] = make(len(entities) - 1)
        return len(entities) - 1
    following = N
    for shells in reversed(lumps):
        lump = add(lambda i: None)
        shell = N
        for faces in reversed(shells):
            this, first = add(lambda i: None), N
            for face in reversed(faces):
                first = R(add(lambda i, after=first: a.FaceEntity(
                    raw(i, 'face'), N, after, N, R(this), N, N, False, False, None)))
                built[first.index] = face
            entities[this] = a.ShellEntity(raw(this, 'shell'), N, shell, N, first, N, R(lump))
            shell = R(this)
        entities[lump] = a.LumpEntity(raw(lump, 'lump'), N, following, shell, R(0))
        following = R(lump)
    entities[0] = a.BodyEntity(raw(0, 'body'), N, following, N, N)
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entities)), built


def convert(model, faces):
    converter = a.CadQueryConverter(model, backend='occt')
    with mock.patch.object(converter, '_face', side_effect=face_side_effect(converter, faces)):
        try:
            return converter, converter.convert_body(model.entities[0])
        except a.CadQueryConversionError as error:
            return converter, error


class Kernel:
    """The solids that the kernel makes while a body is converted."""

    def __enter__(self):
        self.solids, make = [], occt.Solid.makeSolid.__func__

        def recorded(cls, shell):
            self.solids.append(make(cls, shell))
            return self.solids[-1]
        self.patch = mock.patch.object(occt.Solid, 'makeSolid', classmethod(recorded))
        self.patch.start()
        return self

    def __exit__(self, *error):
        self.patch.stop()


class SewnOrientationTests(unittest.TestCase):
    def assert_kept(self, faces, volume=None):
        """The solid has the shell as it was sewn, and is right."""
        converter, solid = convert(*body([faces]))
        self.assertIsInstance(solid, occt.Solid, solid)
        self.assertTrue(solid.isValid())
        self.assertGreater(solid.Volume(), 0)
        self.assertAlmostEqual(mesh_volume(solid) / (volume or area() * HEIGHT), 1, delta=2e-3)
        self.assertEqual([record['faces'] for record in converter.shells_as_sewn], [len(faces)])
        return converter, solid

    def assert_kernel_decides(self, faces):
        """The very object that the kernel made is the result."""
        with Kernel() as kernel:
            converter, solid = convert(*body([faces]))
        self.assertIs(solid, kernel.solids[-1])
        self.assertEqual(converter.shells_as_sewn, [])
        return solid

    def test_the_kernel_turns_a_right_shell(self):
        for order in permutations((DISC, END, SIDE)):
            with self.subTest(order=order), Kernel() as kernel:
                convert(*body([ordered(prism(), order)]))
                self.assertEqual(kernel.solids[0].Volume() < 0, order in TURNED)
                self.assertEqual(mesh_volume(kernel.solids[0]) < 0, order in TURNED)

    def test_every_order_of_the_faces_gives_the_solid(self):
        for order in permutations((DISC, END, SIDE)):
            with self.subTest(order=order):
                converter, solid = convert(*body([ordered(prism(), order)]))
                self.assertGreater(solid.Volume(), 0)
                self.assertAlmostEqual(mesh_volume(solid) / (area() * HEIGHT), 1, delta=2e-3)
                self.assertEqual(len(converter.shells_as_sewn), order in TURNED)

    def test_mirrored_faces(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf
        mirror = gp_Trsf()
        mirror.SetMirror(gp_Ax2(gp_Pnt(7, 0, 0), gp_Dir(1, 0, 0)))
        # The mirrored faces look into the prism; a mirroring placement reverses them so that they look out of it again.
        faces = reversed_faces({name: TopoDS.Face_s(BRepBuilderAPI_Transform(face, mirror, True).Shape())
                                for name, face in prism().items()})
        for order in permutations((DISC, END, SIDE)):
            with self.subTest(order=order):
                if order in TURNED:
                    self.assert_kept(ordered(faces, order))
                else:
                    self.assertGreater(self.assert_kernel_decides(ordered(faces, order)).Volume(), 0)

    def test_the_record_names_the_source_shell(self):
        model, faces = body([ordered(prism())])
        converter, _ = convert(model, faces)
        self.assertEqual(converter.shells_as_sewn, [{'shell': model.entities[1].shell.index, 'faces': 3}])

    def test_the_faces_keep_their_source(self):
        model, faces = body([ordered(prism())])
        converter, solid = convert(model, faces)
        self.assertEqual(set(converter.source_faces(solid).values()), set(faces))

    def test_a_shell_that_is_not_turned_costs_no_volume(self):
        with mock.patch('cq_acis._sewn_orientation._volume') as volume:
            self.assert_kernel_decides(ordered(prism(knot=START)))
            self.assert_kernel_decides(ordered(prism(), (SIDE, DISC, END)))
        volume.assert_not_called()

    def test_the_kernel_turns_a_shell_built_inside_out(self):
        solid = self.assert_kernel_decides(ordered(reversed_faces(prism(knot=START))))
        self.assertAlmostEqual(solid.Volume() / (area() * HEIGHT), 1, delta=1e-3)

    def test_a_shell_built_inside_out_with_the_defect_stays_with_the_kernel(self):
        """Its answer can be wrong here too, but the source does not say so: every face looks into the prism."""
        for order in permutations((DISC, END, SIDE)):
            with self.subTest(order=order):
                self.assert_kernel_decides(ordered(reversed_faces(prism()), order))

    def test_a_face_that_sewing_turned_leaves_the_decision_to_the_kernel(self):
        for name in (END, SIDE):
            with self.subTest(turned=name):
                self.assertLess(self.assert_kernel_decides(ordered(reversed_faces(prism(), name))).Volume(), 0)

    def test_a_face_that_cannot_be_traced_leaves_the_decision_to_the_kernel(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
        sew = a.CadQueryConverter._sew

        def copied(self, built, tolerance=None):
            """One face with a surface of its own, as a repair would leave it."""
            first, *others = built
            return sew(self, [(first[0], occt.Face(BRepBuilderAPI_Copy(first[1].wrapped).Shape())), *others], tolerance)
        with mock.patch.object(a.CadQueryConverter, '_sew', copied):
            self.assertLess(self.assert_kernel_decides(ordered(prism())).Volume(), 0)

    def test_a_shell_converted_elsewhere_leaves_the_decision_to_the_kernel(self):
        """A subclass can bring its own shells; the converter then knows no built faces of them."""
        model, _ = body([ordered(prism())])
        converter = a.CadQueryConverter(model, backend='occt')
        shells = converter._sew(list(enumerate(map(occt.Face, ordered(prism()))))).Shells()
        with mock.patch.object(converter, '_shell', return_value=tuple(shells)):
            self.assertLess(converter.convert_body(model.entities[0]).Volume(), 0)
        self.assertEqual(converter.shells_as_sewn, [])

    def test_two_faces_on_one_surface_leave_the_decision_to_the_kernel(self):
        from cq_acis._sewn_orientation import solid_of_shell
        converter = a.CadQueryConverter(body([[]])[0], backend='occt')
        built = [(number, occt.Face(face)) for number, face in enumerate(ordered(prism()))]
        shell, = converter._sew(built).Shells()
        for faces, kept in ((built, True), (built + built[:1], False)):
            solid, as_sewn = solid_of_shell(occt, shell, faces)
            self.assertEqual((as_sewn, solid.Volume() > 0), (kept, kept))

    def test_a_kernel_error_leaves_the_decision_to_the_kernel(self):
        from OCP.Standard import Standard_Failure
        for name in ('_volume', 'traced_faces'):
            with self.subTest(fails=name), mock.patch(f'cq_acis._sewn_orientation.{name}', side_effect=Standard_Failure):
                self.assertLess(self.assert_kernel_decides(ordered(prism())).Volume(), 0)

    def test_a_volume_that_is_no_number_leaves_the_decision_to_the_kernel(self):
        for volume in (0., math.nan, math.inf):
            with self.subTest(volume=volume), mock.patch('cq_acis._sewn_orientation._volume', return_value=volume):
                self.assert_kernel_decides(ordered(prism()))

    def test_an_error_of_the_kernel_itself_is_reported_as_before(self):
        with mock.patch.object(occt.Solid, 'makeSolid', side_effect=RuntimeError):
            _, error = convert(*body([ordered(prism())]))
        self.assertIsInstance(error, a.CadQueryConversionError)
        self.assertIn('could not build the solid', str(error))

    def test_several_lumps(self):
        bad, plain = ordered(prism()), ordered(prism(x=10., knot=START))
        far = ordered(prism(x=20.))
        inside_out = ordered(reversed_faces(prism(x=30., knot=START)))
        model, faces = body([bad], [plain], [far], [inside_out])
        converter, solid = convert(model, faces)
        self.assertEqual(len(solid.Solids()), 4)
        for one in solid.Solids():
            self.assertAlmostEqual(mesh_volume(one) / (area() * HEIGHT), 1, delta=2e-3)
        first = model.entities[model.entities[0].lump.index]
        third = model.entities[model.entities[first.next_lump.index].next_lump.index]
        self.assertEqual([record['shell'] for record in converter.shells_as_sewn], [first.shell.index, third.shell.index])

    def test_several_bodies_in_one_shell(self):
        parts = [ordered(prism()), ordered(prism(x=10., knot=START)), ordered(prism(x=20.))]
        for name, faces in (('one after the other', sum(parts, [])), ('mixed', [f for row in zip(*parts) for f in row])):
            with self.subTest(name):
                converter, solid = convert(*body([faces]))
                self.assertEqual(len(solid.Solids()), 3)
                for one in solid.Solids():
                    self.assertAlmostEqual(mesh_volume(one) / (area() * HEIGHT), 1, delta=2e-3)
                self.assertEqual([record['faces'] for record in converter.shells_as_sewn], [3, 3])

    def test_a_lump_with_a_cavity_keeps_the_path_of_the_kernel(self):
        """The orientation fix of all shells together decides. It is right for this lump, whose void is plain."""
        void = ordered(reversed_faces(prism(z=1., height=3., radius=1., knot=START)))
        for order in permutations((DISC, END, SIDE)):
            with self.subTest(order=order):
                converter, solid = convert(*body([ordered(prism(), order), void]))
                self.assertEqual(len(solid.Shells()), 2)
                self.assertGreater(solid.Volume(), 0)
                self.assertAlmostEqual(mesh_volume(solid) / (area() * HEIGHT - area(1.) * 3), 1, delta=2e-3)
                self.assertEqual(converter.shells_as_sewn, [])

    def test_a_shell_split_at_a_ring_of_four_coedges(self):
        """A rod below a sleeve; they meet along the upper rim of the rod only. The lower end of the rod has the defect."""
        numbers = dict(zip((ROD_BOTTOM, ROD_TOP, ROD_SIDE, BORE, SLEEVE_BOTTOM, SLEEVE_TOP, OUTER), range(3, 10)))
        loops = {numbers[face]: TWO_BODY_LOOPS[face] for face in numbers}
        for knot in (START, START - SPANS + 2):
            faces = {
                ROD_BOTTOM: end_face(False, -4., knot), ROD_TOP: end_face(True, 0.), ROD_SIDE: side_face(4., -4.),
                BORE: reversed_faces({0: side_face(2., 0.)})[0], SLEEVE_BOTTOM: annulus(0., False),
                SLEEVE_TOP: annulus(2., True), OUTER: cylinder_face(3., 0., 2., True),
            }
            with self.subTest(defect=knot != START):
                model, _ = topology_model(loops)
                converter, solid = convert(model, {numbers[name]: face for name, face in faces.items()})
                self.assertEqual(converter.nonmanifold_split_refusals, [])
                self.assertEqual(len(converter.nonmanifold_splits), 1)
                volumes = sorted(mesh_volume(one) for one in solid.Solids())
                for volume, right in zip(volumes, sorted((area() * 4, math.pi * 9 * 2 - area() * 2)), strict=True):
                    self.assertAlmostEqual(volume / right, 1, delta=2e-3)
                # Made once more to check the split, but recorded only for the result.
                self.assertEqual(converter.shells_as_sewn, [{'shell': 2, 'faces': 3}] if knot != START else [])


if __name__ == '__main__':
    unittest.main()
