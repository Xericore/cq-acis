"""Holes that touch the boundary of their face in one point (synthetic geometry only).

A block whose top has a conical pit. The rim of the pit touches the front edge of the top in one point, and the boundary
of the top is one loop that passes that point twice, as a source model can store it. The curves are tangent there, so
OCCT's wire check picks the next edge between angles of exactly 0 and pi, and the edge that comes first in the wire
decides whether the sewn shell is reported valid.
"""
import math
import unittest
from unittest import mock

from cq_acis import CadQueryConversionError, CadQueryConverter, _occt_shapes as occt
from test_nonmanifold_split import (
    H_ROD, H_SLEEVE, LUMP, PLACEMENT, R_OUT, R_ROD, ROD_BOTTOM, ROD_RIM, SLEEVE_TOP, TWO_BODY_LOOPS, V_ROD, V_SLEEVE,
    disk_face, explore, face_side_effect, fixture_faces, oriented_normal, topology_model,
)

HALF, DEPTH, HEIGHT, RADIUS, PIT = 3., 5., 2., 1., 1.
TOP, BOTTOM, FRONT, RIGHT, BACK, LEFT, CONE = range(3, 10)
VOLUME = 2 * HALF * DEPTH * HEIGHT - math.pi * RADIUS ** 2 * PIT / 3
TOP_AREA = 2 * HALF * DEPTH - math.pi * RADIUS ** 2
LOOPS = {
    TOP: [[('t0', False), ('t1', False), ('t2', False), ('t3', False), ('t4', False), ('rim', True)]],
    BOTTOM: [[('b0', True), ('b1', True), ('b2', True), ('b3', True)]],
    FRONT: [[('b0', False), ('v1', False), ('t0', True), ('t4', True), ('v0', True)]],
    RIGHT: [[('b1', False), ('v2', False), ('t1', True), ('v1', True)]],
    BACK: [[('b2', False), ('v3', False), ('t2', True), ('v2', True)]],
    LEFT: [[('b3', False), ('v0', False), ('t3', True), ('v3', True)]],
    CONE: [[('rim', False)]],
}


def vertex(point):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.gp import gp_Pnt
    return BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()


def line(start, end):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    return BRepBuilderAPI_MakeEdge(start, end).Edge()


def arc(center, at, t0, start, t1, end, radius=RADIUS, up=1.):
    """The part t0 .. t1 of a horizontal circle, t = 0 towards the point ``at``."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from OCP.Geom import Geom_Circle
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
    to = gp_Dir(*(a - c for a, c in zip(at, center)))
    circle = Geom_Circle(gp_Ax2(gp_Pnt(*center), gp_Dir(0, 0, up), to), radius)
    return BRepBuilderAPI_MakeEdge(circle, start, end, t0, t1).Edge()


def wire(edges):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Wire
    builder, result = BRep_Builder(), TopoDS_Wire()
    builder.MakeWire(result)
    for edge in edges:
        builder.Add(result, edge)
    result.Closed(True)
    return result


def plane_face(point, normal, *wires, reverse_wires=False, reversed_face=False):
    """A face on a plane. ``reversed_face`` looks against its plane; ``reverse_wires`` stores every wire reversed."""
    from OCP.BRep import BRep_Builder
    from OCP.BRepLib import BRepLib
    from OCP.Geom import Geom_Plane
    from OCP.TopoDS import TopoDS, TopoDS_Face
    from OCP.gp import gp_Dir, gp_Pln, gp_Pnt
    sign = -1. if reversed_face else 1.
    builder, face = BRep_Builder(), TopoDS_Face()
    builder.MakeFace(face, Geom_Plane(gp_Pln(gp_Pnt(*point), gp_Dir(*(sign * n for n in normal)))), 1e-7)
    for edges in wires:
        if reversed_face != reverse_wires:
            edges = [edge.Reversed() for edge in reversed(edges)]
        # Seen from the face the edges run around its material side in every case.
        built = wire(edges)
        builder.Add(face, built.Reversed() if reverse_wires else built)
    BRepLib.BuildCurves3d_s(face)
    BRepLib.SameParameter_s(face, 1e-7, True)
    return TopoDS.Face_s(face.Reversed()) if reversed_face else face


def cone_face(center=(0, RADIUS, HEIGHT), towards=(0, -1, 0), up=1.):
    """The side of a pit below a rim around ``center``, whose vertex lies in the direction ``towards``."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
    axis = gp_Ax2(gp_Pnt(*center[:2], center[2] - up * PIT), gp_Dir(0, 0, up), gp_Dir(*towards))
    side = TopExp_Explorer(BRepPrimAPI_MakeCone(axis, 0., RADIUS, PIT).Solid(), TopAbs_FACE).Current()
    return TopoDS.Face_s(side.Reversed())  # it bounds the material around the pit


def top_edges():
    """The boundary of the top in one chain from the contact point: the outline, then the rim of the pit."""
    corners = [(HALF, 0, HEIGHT), (HALF, DEPTH, HEIGHT), (-HALF, DEPTH, HEIGHT), (-HALF, 0, HEIGHT)]
    contact, corners = vertex((0, 0, HEIGHT)), [vertex(p) for p in corners]
    ring = [contact, *corners, contact]
    outline = [line(a, b) for a, b in zip(ring, ring[1:])]
    rim = arc((0, RADIUS, HEIGHT), (0, 0, HEIGHT), 0., contact, 2 * math.pi, contact)
    return [*outline, rim.Reversed()]


def rotated(items, first):
    return items[first:] + items[:first]


def polygon(point, normal, *corners):
    ring = [vertex(p) for p in corners]
    return plane_face(point, normal, [line(a, b) for a, b in zip(ring, ring[1:] + ring[:1])])


def block(first=0, **top):
    """The faces of the block by source index; the wire of the top starts at its edge ``first``."""
    h, d, z = HALF, DEPTH, HEIGHT
    return {
        TOP: plane_face((0, 0, z), (0, 0, 1), rotated(top_edges(), first), **top),
        BOTTOM: polygon((0, 0, 0), (0, 0, -1), (-h, 0, 0), (-h, d, 0), (h, d, 0), (h, 0, 0)),
        FRONT: polygon((0, 0, 0), (0, -1, 0), (-h, 0, 0), (h, 0, 0), (h, 0, z), (0, 0, z), (-h, 0, z)),
        RIGHT: polygon((h, 0, 0), (1, 0, 0), (h, 0, 0), (h, d, 0), (h, d, z), (h, 0, z)),
        BACK: polygon((0, d, 0), (0, 1, 0), (h, d, 0), (-h, d, 0), (-h, d, z), (h, d, z)),
        LEFT: polygon((-h, 0, 0), (-1, 0, 0), (-h, d, 0), (-h, 0, 0), (-h, 0, z), (-h, d, z)),
        CONE: cone_face(),
    }


# One form per orientation of the face and of its wire: the first edge with which the kernel refuses the sewn shell.
REFUSED = {(False, False): 0, (False, True): 1, (True, False): 1, (True, True): 0}


def refused_block(reversed_face=False, reverse_wires=False):
    return block(REFUSED[reversed_face, reverse_wires], reversed_face=reversed_face, reverse_wires=reverse_wires)


def crossed_bottom():
    """The bottom with two corners exchanged: its boundary crosses itself."""
    h, d = HALF, DEPTH
    return polygon((0, 0, 0), (0, 0, -1), (-h, 0, 0), (h, d, 0), (-h, d, 0), (h, 0, 0))


def plain_top():
    h, d, z = HALF, DEPTH, HEIGHT
    return polygon((0, 0, z), (0, 0, 1), (h, 0, z), (h, d, z), (-h, d, z), (-h, 0, z))


# A box without a lid, away from the block: a point and the normal of each face, then its corners.
OPEN_BOX = [
    ((9, 0, 0), (0, 0, -1), (9, 0, 0), (9, 1, 0), (10, 1, 0), (10, 0, 0)),
    ((9, 0, 0), (0, -1, 0), (9, 0, 0), (10, 0, 0), (10, 0, 1), (9, 0, 1)),
    ((10, 0, 0), (1, 0, 0), (10, 0, 0), (10, 1, 0), (10, 1, 1), (10, 0, 1)),
    ((9, 1, 0), (0, 1, 0), (10, 1, 0), (9, 1, 0), (9, 1, 1), (10, 1, 1)),
    ((9, 0, 0), (-1, 0, 0), (9, 1, 0), (9, 0, 0), (9, 0, 1), (9, 1, 1)),
]

# The block with a second pit in its bottom, which touches the back edge there. The kernel accepts that face.
LOWER_CONE = 10
TWO_PIT_LOOPS = {
    **LOOPS,
    BOTTOM: [[('b0', True), ('b1', True), ('b2', True), ('b4', True), ('b3', True), ('low', True)]],
    BACK: [[('b2', False), ('b4', False), ('v3', False), ('t2', True), ('v2', True)]],
    LOWER_CONE: [[('low', False)]],
}


def two_pits():
    h, d, z = HALF, DEPTH, HEIGHT
    contact, corners = vertex((0, d, 0)), [vertex(p) for p in ((h, d, 0), (h, 0, 0), (-h, 0, 0), (-h, d, 0))]
    ring = [contact, *corners, contact]
    rim = arc((0, d - RADIUS, 0), (0, d, 0), 0., contact, 2 * math.pi, contact, up=-1.)
    edges = [*(line(a, b) for a, b in zip(ring, ring[1:])), rim.Reversed()]
    return {**block(),
            BOTTOM: plane_face((0, 0, 0), (0, 0, -1), rotated(edges, 1)),
            BACK: polygon((0, d, 0), (0, 1, 0), (h, d, 0), (0, d, 0), (-h, d, 0), (-h, d, z), (h, d, z)),
            LOWER_CONE: cone_face((0, d - RADIUS, 0), (0, 1, 0), up=-1.)}


# A rod and a sleeve that meet along one circle, and a pit in the bottom of the rod that touches the rim there.
ROD_WITH_PIT_LOOPS = {**TWO_BODY_LOOPS, ROD_BOTTOM: [[(ROD_RIM, True), ('pit', True)]], 10: [[('pit', False)]]}


def rod_with_pit():
    contact, z = vertex((R_ROD, 0, -H_ROD)), -H_ROD
    rim = arc((0, 0, z), (R_ROD, 0, z), 0., contact, 2 * math.pi, contact, radius=R_ROD, up=-1.)
    pit = arc((R_ROD - RADIUS, 0, z), (R_ROD, 0, z), 0., contact, 2 * math.pi, contact, up=-1.)
    return {**fixture_faces(), ROD_BOTTOM: plane_face((0, 0, z), (0, 0, -1), [rim, pit.Reversed()]),
            10: cone_face((R_ROD - RADIUS, 0, z), (1, 0, 0), up=-1.)}


# One face on the plane z = 0: a rectangle with the vertex ``P`` in its front edge.
def path(*vertices):
    return [line(a, b) for a, b in zip(vertices, vertices[1:])]


def hole(center, at, radius):
    """A circle through the vertex ``at``, clockwise."""
    from OCP.BRep import BRep_Tool
    point = BRep_Tool.Pnt_s(at)
    return [arc((*center, 0), (point.X(), point.Y(), 0), 0., at, 2 * math.pi, at, radius=radius).Reversed()]


P = vertex((0, 0, 0))
A, B, C, D = (vertex(p) for p in ((HALF, 0, 0), (HALF, DEPTH, 0), (-HALF, DEPTH, 0), (-HALF, 0, 0)))
BOX = path(P, A, B, C, D, P)
TUBE_AREA = 2 * math.pi * 1. * 3.


def tube(with_hole, first, reversed_face):
    """A cylinder of radius 1, height 3, with its chart seam; the hole, a circle in the chart, touches the upper rim."""
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from OCP.BRepLib import BRepLib
    from OCP.Geom import Geom_CylindricalSurface
    from OCP.Geom2d import Geom2d_Circle, Geom2d_Line
    from OCP.TopoDS import TopoDS, TopoDS_Face
    from OCP.gp import gp_Ax2d, gp_Ax3, gp_Dir, gp_Dir2d, gp_Pnt, gp_Pnt2d
    surface = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)), 1.)
    low, high, contact = vertex((1, 0, 0)), vertex((1, 0, 3)), vertex((-1, 0, 3))
    turn = 2 * math.pi

    def on_surface(curve, start, end, t0, t1):
        edge = BRepBuilderAPI_MakeEdge(curve, surface, start, end, t0, t1).Edge()
        BRepLib.BuildCurve3d_s(edge)
        return edge

    def run(u, v, du, dv, *ends):
        return on_surface(Geom2d_Line(gp_Pnt2d(u, v), gp_Dir2d(du, dv)), *ends)
    lower = run(0, 0, 1, 0, low, low, 0, turn)
    upper = [run(0, 3, 1, 0, high, contact, 0, math.pi), run(0, 3, 1, 0, contact, high, math.pi, turn)] \
        if with_hole else [run(0, 3, 1, 0, high, high, 0, turn)]
    seam = run(0, 0, 0, 1, low, high, 0, 3)
    builder = BRep_Builder()
    right, left = (Geom2d_Line(gp_Pnt2d(u, 0), gp_Dir2d(0, 1)) for u in (turn, 0.))
    builder.UpdateEdge(seam, right, left, surface, seam.Location(), 1e-7)
    builder.Range(seam, 0., 3.)
    edges = [lower, seam, *(edge.Reversed() for edge in reversed(upper)), seam.Reversed()]
    if with_hole:
        radius = math.sqrt(.5)
        circle = Geom2d_Circle(gp_Ax2d(gp_Pnt2d(math.pi, 3 - radius), gp_Dir2d(0, 1)), radius)
        edges.insert(3, on_surface(circle, contact, contact, 0., turn).Reversed())
    face = TopoDS_Face()
    builder.MakeFace(face, surface, 1e-7)
    builder.Add(face, wire(rotated(edges, first)))
    return TopoDS.Face_s(face.Reversed()) if reversed_face else face


def children(shape):
    from OCP.TopoDS import TopoDS_Iterator
    iterator, found = TopoDS_Iterator(shape), []
    while iterator.More():
        found.append(iterator.Value())
        iterator.Next()
    return found


def chart_ends(wire_, face):
    """(edge, start, end) of every edge of a wire in the chart of a forward face."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopoDS import TopoDS
    for child in children(wire_):
        curve = BRepAdaptor_Curve2d(TopoDS.Edge_s(child), face)
        ends = [(p.X(), p.Y()) for p in map(curve.Value, (curve.FirstParameter(), curve.LastParameter()))]
        yield (child, *(reversed(ends) if child.Orientation() == TopAbs_REVERSED else ends))


def signed_area(wire_, face):
    """The area that a wire encloses in the chart of a face looking along its surface; negative around a hole."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopoDS import TopoDS
    total, steps = 0., 400
    for child in children(wire_):
        curve = BRepAdaptor_Curve2d(TopoDS.Edge_s(child), face)
        a, b = curve.FirstParameter(), curve.LastParameter()
        points = [curve.Value(a + (b - a) * k / steps) for k in range(steps + 1)]
        if child.Orientation() == TopAbs_REVERSED:
            points.reverse()
        total += sum(p.X() * q.Y() - q.X() * p.Y() for p, q in zip(points, points[1:])) / 2
    return total


class TouchingWireShellTests(unittest.TestCase):
    def convert(self, faces, loops=None, converter=None):
        """(converter, solid or the raised error) of the lump with these faces."""
        model, _ = topology_model(loops or LOOPS)
        c = converter(model) if converter else CadQueryConverter(model, backend='occt')
        with mock.patch.object(c, '_face', side_effect=face_side_effect(c, faces)):
            try:
                return c, c._lump(model.entities[LUMP], PLACEMENT)
            except CadQueryConversionError as error:
                return c, error

    def assert_block(self, c, solid):
        self.assertNotIsInstance(solid, Exception, solid)
        self.assertTrue(solid.isValid())
        self.assertAlmostEqual(solid.Volume(), VOLUME, places=6)
        self.assertEqual(sorted(c.source_faces(solid).values()), list(range(3, 10)))
        self.assertEqual(len(c.shell_closure_checks), 1)
        self.assertEqual(len(c._sewn_faces), 7)

    def top_of(self, c, solid):
        """The final face that names the top of the block as its source."""
        from OCP.TopAbs import TopAbs_FACE
        from OCP.TopoDS import TopoDS
        faces = explore(solid.wrapped, TopAbs_FACE)
        position, = [k for k, source in c.source_faces(solid).items() if source == TOP]
        return TopoDS.Face_s(faces[position - 1])

    def test_the_kernel_refuses_the_shell_for_one_first_edge(self):
        """The defect itself: the faces close and orient, and the edge listed first decides."""
        from OCP.BRepCheck import BRepCheck_NoError, BRepCheck_Shell
        from OCP.TopoDS import TopoDS
        for (reversed_face, reverse_wires), refused in REFUSED.items():
            for first in range(6):
                with self.subTest(reversed_face=reversed_face, reverse_wires=reverse_wires, first=first):
                    c = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
                    faces = block(first, reversed_face=reversed_face, reverse_wires=reverse_wires)
                    sewn = c._sew([(k, c.cq.Face(face)) for k, face in faces.items()])
                    self.assertEqual(sewn.isValid(), first != refused)
                    check = BRepCheck_Shell(TopoDS.Shell_s(sewn.wrapped))
                    self.assertEqual((check.Closed(), check.Orientation()), (BRepCheck_NoError, BRepCheck_NoError))

    def test_a_hole_that_touches_the_boundary_closes_for_every_first_edge(self):
        for (reversed_face, reverse_wires), refused in REFUSED.items():
            for first in range(6):
                with self.subTest(reversed_face=reversed_face, reverse_wires=reverse_wires, first=first):
                    c, solid = self.convert(block(first, reversed_face=reversed_face, reverse_wires=reverse_wires))
                    self.assert_block(c, solid)
                    # Only the refused shell is sewn again; every other one keeps its wire.
                    self.assertEqual(len(c.touching_wire_faces), int(first == refused))
                    self.assertEqual(len(children(self.top_of(c, solid))), 2 if first == refused else 1)

    def test_the_hole_stays_a_hole(self):
        """After the separation: outer boundary against hole, the normal, and what the converter records."""
        from OCP.BRepTools import BRepTools
        from OCP.TopAbs import TopAbs_FORWARD
        from OCP.TopoDS import TopoDS
        for (reversed_face, reverse_wires) in REFUSED:
            with self.subTest(reversed_face=reversed_face, reverse_wires=reverse_wires):
                c, solid = self.convert(refused_block(reversed_face, reverse_wires))
                self.assert_block(c, solid)
                record, = c.touching_wire_faces
                self.assertEqual((record['shell'], record['face'], record['wires']), (2, TOP, 2))
                (point,) = record['points']
                self.assertLess(math.dist(point, (0, 0, HEIGHT)), 1e-9)
                top = self.top_of(c, solid)
                self.assertAlmostEqual(occt.Face(top).Area(), TOP_AREA, places=6)
                point, normal = oriented_normal(top)
                self.assertAlmostEqual(normal[2], 1., places=9)
                self.assertGreater(math.dist(point, (0, RADIUS, HEIGHT)), RADIUS)
                along = TopoDS.Face_s(top.Oriented(TopAbs_FORWARD))
                areas = {round(signed_area(wire_, along), 2): wire_ for wire_ in children(along)}
                self.assertEqual(sorted(areas), [round(-math.pi, 2), 2 * HALF * DEPTH])
                self.assertTrue(BRepTools.OuterWire_s(along).IsSame(areas[2 * HALF * DEPTH]))

    def test_every_face_with_a_touching_wire_is_rebuilt(self):
        """The verdict on the second one depends on the same rounding, although the kernel accepted it."""
        c, solid = self.convert(two_pits(), TWO_PIT_LOOPS)
        self.assertNotIsInstance(solid, Exception, solid)
        self.assertAlmostEqual(solid.Volume(), VOLUME - math.pi * RADIUS ** 2 * PIT / 3, places=6)
        self.assertEqual([record['face'] for record in c.touching_wire_faces], [TOP, BOTTOM])
        self.assertEqual(sorted(c.source_faces(solid).values()), list(range(3, 11)))

    def refused(self, faces, loops=None):
        """(converter, error) of a refused lump; the records are the ones of the first attempt."""
        sewn, sew = [], CadQueryConverter._sew

        def spy(converter, built, tolerance=None):
            result = sew(converter, built, tolerance)
            sewn.append(converter._sewn_faces[-len(built):])
            return result
        with mock.patch.object(CadQueryConverter, '_sew', spy):
            c, error = self.convert(faces, loops)
        self.assertIsInstance(error, CadQueryConversionError)
        self.assertEqual((error.code, str(error)), ('geometry.conversion_failed', 'shell $2: shell is invalid'))
        self.assertEqual([(k, id(face)) for k, face in c._sewn_faces], [(k, id(face)) for k, face in sewn[0]])
        self.assertEqual((c.touching_wire_faces, c.shell_closure_checks, c.nonmanifold_splits), ([], [], []))
        return c, error, len(sewn)

    def test_a_shell_that_is_invalid_for_another_reason_stays_refused(self):
        faces = {**block(first=1), BOTTOM: crossed_bottom()}
        with mock.patch('cq_acis._touching_wires.separate_touching_wires', lambda c, built: (built, [])):
            _, error, sewings = self.refused(faces)
        self.assertEqual((error.__cause__, sewings), (None, 1))
        no_contact = {**block(first=1), BOTTOM: crossed_bottom(), TOP: plain_top()}
        _, error, sewings = self.refused(no_contact)
        self.assertEqual((error.__cause__, sewings), (None, 1))

    def test_a_second_refusal_reports_the_first(self):
        _, error, sewings = self.refused({**refused_block(), BOTTOM: crossed_bottom()})
        self.assertEqual((str(error.__cause__), sewings), ('shell $2: shell is invalid', 2))
        self.assertIsNot(error.__cause__, error)

    def test_a_shell_that_is_open_as_well_reports_that_it_is_invalid(self):
        faces = refused_block()
        renumbered = {k if k < BOTTOM else k - 1: face for k, face in faces.items() if k != BOTTOM}
        loops = {k if k < BOTTOM else k - 1: loop for k, loop in LOOPS.items() if k != BOTTOM}
        _, error, sewings = self.refused(renumbered, loops)
        self.assertEqual((error.__cause__.code, sewings), ('geometry.shell_open', 2))

    def test_the_records_of_a_component_that_passed_go_with_the_refused_attempt(self):
        """Two bodies in one shell, the second one open: the closed one is checked first."""
        faces, loops = refused_block(), dict(LOOPS)
        for n, corners in enumerate(OPEN_BOX):
            faces[10 + n] = polygon(*corners)
            loops[10 + n] = [[(f'box {n} {k}', False) for k in range(4)]]
        passed, check = [], CadQueryConverter._check_shell_closure

        def spy(converter, *arguments):
            check(converter, *arguments)
            passed.append(len(converter.shell_closure_checks))
        with mock.patch.object(CadQueryConverter, '_check_shell_closure', spy):
            _, error, sewings = self.refused(faces, loops)
        self.assertEqual((error.__cause__.code, sewings, passed), ('geometry.shell_open', 2, [1]))

    def test_a_valid_shell_with_another_defect_is_not_built_again(self):
        """A closed shell that cannot be oriented is refused as before."""
        def refuse(converter, *arguments):
            raise CadQueryConversionError('orientation', code='geometry.shell_orientation')
        with mock.patch.object(CadQueryConverter, '_check_shell_closure', refuse), \
                mock.patch('cq_acis._touching_wires.separate_touching_wires') as separate:
            _, error = self.convert(block(first=1))
        self.assertEqual((error.code, separate.call_count), ('geometry.shell_orientation', 0))

    def test_a_kernel_error_leaves_the_first_refusal(self):
        with mock.patch('cq_acis._touching_wires._chain', side_effect=RuntimeError('Standard_Failure')):
            _, error, sewings = self.refused(refused_block())
        self.assertEqual((error.__cause__, sewings), (None, 1))

    def test_a_kernel_error_in_the_second_attempt_leaves_the_first_refusal(self):
        calls, closed = [], CadQueryConverter._closed_components

        def fail(converter, *arguments):
            calls.append(1)
            if len(calls) == 2:
                raise RuntimeError('Standard_Failure')
            return closed(converter, *arguments)
        with mock.patch.object(CadQueryConverter, '_closed_components', fail):
            _, error, sewings = self.refused(refused_block())
        self.assertIsInstance(error.__cause__, RuntimeError)
        self.assertEqual(sewings, 2)

    def test_the_records_of_an_earlier_shell_stay(self):
        """After a success and after a second refusal: one converter builds every shell of a body."""
        earlier = {'_sewn_faces': (99, plain_top()), 'shell_closure_checks': {'shell': 99},
                   'nonmanifold_split_refusals': {'shell': 99}, 'touching_wire_faces': {'shell': 99}}

        def used(model):
            converter = CadQueryConverter(model, backend='occt')
            for name, record in earlier.items():
                getattr(converter, name).append(record)
            return converter
        for bottom, added in (({}, (7, 1, 0, 1)), ({BOTTOM: crossed_bottom()}, (7, 0, 0, 0))):
            with self.subTest(refused=bool(bottom)):
                c, result = self.convert({**refused_block(), **bottom}, converter=used)
                self.assertEqual(isinstance(result, Exception), bool(bottom))
                for (name, record), count in zip(earlier.items(), added, strict=True):
                    self.assertIs(getattr(c, name)[0], record, name)
                    self.assertEqual(len(getattr(c, name)), 1 + count, name)

    def test_bodies_that_meet_along_an_edge_are_split_after_the_separation(self):
        c, compound = self.convert(rod_with_pit(), ROD_WITH_PIT_LOOPS)
        self.assertNotIsInstance(compound, Exception, compound)
        volumes = sorted(solid.Volume() for solid in compound.Solids())
        for volume, expected in zip(volumes, sorted((V_ROD - math.pi * PIT / 3, V_SLEEVE)), strict=True):
            self.assertAlmostEqual(volume, expected, places=6)
        # The refusal of the split belongs to the attempt that was given up.
        self.assertEqual((len(c.nonmanifold_splits), c.nonmanifold_split_refusals), (1, []))
        self.assertEqual([record['face'] for record in c.touching_wire_faces], [ROD_BOTTOM])
        self.assertEqual(sorted(c.source_faces(compound).values()), list(range(3, 11)))

    def test_a_split_refused_twice_reports_the_first_refusal(self):
        # The top of the sleeve lies too high: that body stays open.
        faces = {**rod_with_pit(), SLEEVE_TOP: disk_face(H_SLEEVE + .5, R_OUT, True, hole=R_ROD)}
        c, error, sewings = self.refused(faces, ROD_WITH_PIT_LOOPS)
        self.assertEqual((error.__cause__.code, sewings), ('geometry.shell_open', 2))
        self.assertEqual([record['reason'] for record in c.nonmanifold_split_refusals],
                         ['body 0: the sewn shell is invalid'])


class SeparationTests(unittest.TestCase):
    """What the separation does with one face, for every first edge and both senses of the face."""

    def outcomes(self, wires):
        """{the number of wires after the separation, or None for a face that stays: its contact points}"""
        found = {}
        for first in range(max(map(len, wires))):
            for reversed_face in (False, True):
                turned = [rotated(edges, first % len(edges)) for edges in wires]
                face = occt.Face(plane_face((0, 0, 0), (0, 0, 1), *turned, reversed_face=reversed_face))
                (result,), records = self.separate(face)
                if not records:
                    self.assertIs(result[1], face)
                    found.setdefault(None, set())
                    continue
                self.assertAlmostEqual(result[1].Area(), face.Area(), places=9)
                record, = records
                found.setdefault(record['wires'], set()).update(
                    tuple(round(value, 6) + 0. for value in point) for point in record['points'])
        return found

    def separate(self, face):
        from cq_acis._touching_wires import separate_touching_wires
        converter = CadQueryConverter(topology_model(LOOPS)[0], backend='occt')
        return separate_touching_wires(converter, [(7, face)])

    def test_several_contacts_give_every_hole_its_wire(self):
        middle, side = vertex((0, 2, 0)), vertex((HALF, 2, 0))
        far, near = (arc((0, 1, 0), (0, 0, 0), *part).Reversed() for part in (
            (math.pi, middle, 2 * math.pi, P), (0., P, math.pi, middle)))
        cases = {
            'two holes at one point of the boundary': (
                [[*BOX, *path(P, vertex((1, 2, 0)), vertex((2, 1, 0)), P),
                  *path(P, vertex((-2, 1, 0)), vertex((-1, 2, 0)), P)]], 3, {(0, 0, 0)}),
            'two holes at two points': (
                [[*path(P, A, side), *hole((HALF - .5, 2), side, .5), *path(side, B, C, D, P), *hole((0, 1), P, 1.)]],
                3, {(0, 0, 0), (HALF, 2, 0)}),
            'a hole at a hole at the boundary': (
                [[*BOX, far, *hole((0, 2.5), middle, .5), near]], 3, {(0, 0, 0), (0, 2, 0)}),
            'two holes away from the boundary': (
                [path(A, B, C, D, A), [*hole((0, 1.5), middle, .5), *hole((0, 3), middle, 1.)]], 3, {(0, 2, 0)}),
        }
        for name, (wires, count, points) in cases.items():
            with self.subTest(name=name):
                self.assertEqual(self.outcomes(wires), {count: points})

    def test_a_boundary_that_is_no_region_with_holes_stays(self):
        left, right, inner = vertex((-HALF, 2, 0)), vertex((HALF, 2, 0)), vertex((0, 1, 0))
        slit = line(P, vertex((0, 2, 0)))
        spur = line(right, vertex((1.5, 2, 0)))
        diamond = [vertex((0, 1, 0)), vertex((0, 3, 0))]
        cases = {
            'slit': [[*BOX, slit, slit.Reversed()]],
            'slit beside a touching hole': [[*path(P, A, right), spur, spur.Reversed(), *path(right, B, C, D, P),
                                             *hole((0, 1), P, 1.)]],
            'hole that touches both sides': [[*path(left, D, A, right), *path(right, diamond[0], left),
                                              *path(left, diamond[1], right), *path(right, B, C, left)]],
            'the same, in the other order': [[*path(left, D, A, right), *path(right, diamond[1], left),
                                              *path(left, diamond[0], right), *path(right, B, C, left)]],
            'two regions that meet in a point': [[*path(P, A, B, P), *path(P, C, D, P)]],
            'island in a hole': [path(A, B, C, D, A),
                                 [*hole((0, 2.5), inner, 1.5), hole((0, 1.8), inner, .8)[0].Reversed()]],
            'loop outside the boundary': [[*BOX, *hole((0, -1), P, 1.)]],
            'loop that runs with the boundary': [[*BOX, hole((0, 1), P, 1.)[0].Reversed()]],
            'hole that leaves the boundary': [[*BOX, *path(P, vertex((1, 6, 0)), vertex((-1, 6, 0)), P)]],
            # As two wires the kernel accepts it.
            'hole with a corner through the side': [
                [*BOX, *path(P, vertex((-1, 3, 0)), vertex((HALF + .01, 2, 0)), P)]],
        }
        for name, wires in cases.items():
            with self.subTest(name=name):
                self.assertEqual(self.outcomes(wires), {None: set()})
        # The verdict of the kernel depends on rounding at such a point; these are refused whatever it says.
        for name in list(cases)[:4]:
            with self.subTest(name=name, kernel='accepts'), \
                    mock.patch.object(occt.Shape, 'isValid', lambda shape: True):
                self.assertEqual(self.outcomes(cases[name]), {None: set()})

    def test_a_wire_that_is_not_one_chain_stays(self):
        from OCP.TopAbs import TopAbs_INTERNAL
        outline, rim = BOX, hole((0, 1), P, 1.)
        other = vertex((0, 0, 0))  # the same place, but not the same vertex
        cases = {'edges out of order': [outline[1], outline[0], *outline[2:], *rim],
                 'gap': [*outline[:-1], *rim],
                 'other vertex': [*outline, *hole((0, 1), other, 1.)],
                 'edge inside the face': [*outline, *rim, rim[0].Oriented(TopAbs_INTERNAL)],
                 'inner edge alone': [*outline, rim[0].Oriented(TopAbs_INTERNAL)]}
        for name, edges in cases.items():
            for reversed_face in (False, True):
                face = occt.Face(plane_face((0, 0, 0), (0, 0, 1), edges, reversed_face=reversed_face))
                with self.subTest(name=name, reversed_face=reversed_face), \
                        mock.patch.object(occt.Shape, 'isValid', lambda shape: True):
                    (result,), records = self.separate(face)
                    self.assertEqual((records, result[1] is face), ([], True))

    def test_a_face_with_an_inner_vertex_stays(self):
        from OCP.BRep import BRep_Builder
        from OCP.TopAbs import TopAbs_INTERNAL
        shape = block()[TOP]
        BRep_Builder().Add(shape, vertex((2, 4, HEIGHT)).Oriented(TopAbs_INTERNAL))
        face = occt.Face(shape)
        (result,), records = self.separate(face)
        self.assertEqual((records, result[1] is face), ([], True))

    def test_the_edges_and_the_surface_stay_the_same(self):
        from OCP.BRep import BRep_Tool
        from OCP.TopoDS import TopoDS
        for reversed_face, reverse_wires in REFUSED:
            with self.subTest(reversed_face=reversed_face, reverse_wires=reverse_wires):
                face = occt.Face(block(reversed_face=reversed_face, reverse_wires=reverse_wires)[TOP])
                before = [edge for wire_ in children(face.wrapped) for edge in children(wire_)]
                tolerances = [BRep_Tool.Tolerance_s(TopoDS.Edge_s(edge)) for edge in before]
                ((index, result),), _ = self.separate(face)
                after = [edge for wire_ in children(result.wrapped) for edge in children(wire_)]
                self.assertEqual((index, len(after)), (7, len(before)))
                self.assertTrue(all(sum(edge.IsEqual(other) for other in after) == 1 for edge in before))
                self.assertEqual([BRep_Tool.Tolerance_s(TopoDS.Edge_s(edge)) for edge in before], tolerances)
                self.assertEqual(result.wrapped.Orientation(), face.wrapped.Orientation())
                self.assertTrue(BRep_Tool.Surface_s(result.wrapped) == BRep_Tool.Surface_s(face.wrapped))
                self.assertEqual(BRep_Tool.Tolerance_s(result.wrapped), BRep_Tool.Tolerance_s(face.wrapped))
                self.assertEqual(len(children(face.wrapped)), 1)  # the caller's face is not changed

    def test_a_chart_seam_is_no_contact(self):
        """Both ends of the seam are passed twice, one turn apart in the chart."""
        for hole_ in (False, True):
            for first in range(6 if hole_ else 4):
                for reversed_face in (False, True):
                    with self.subTest(hole=hole_, first=first, reversed_face=reversed_face):
                        face = occt.Face(tube(hole_, first, reversed_face))
                        (result,), records = self.separate(face)
                        self.assertEqual([record['wires'] for record in records], [2] if hole_ else [])
                        self.assertTrue(result[1].isValid())
                        self.assertAlmostEqual(result[1].Area(), TUBE_AREA - (math.pi * .5 if hole_ else 0), places=6)

    def test_a_face_closed_in_both_directions_has_no_contact(self):
        """A torus: its one vertex is passed four times, at the four corners of the chart."""
        from OCP.BRep import BRep_Builder
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeTorus
        from OCP.TopAbs import TopAbs_FACE, TopAbs_FORWARD
        from OCP.TopoDS import TopoDS
        made, = explore(BRepPrimAPI_MakeTorus(3., 1.).Shape(), TopAbs_FACE)
        made = TopoDS.Face_s(made.Oriented(TopAbs_FORWARD))
        (boundary,), corner, edges = children(made), (0., 0.), []
        for _ in range(4):  # in chain order; each of the two seams is used twice
            edge, corner = next((edge, end) for edge, start, end in chart_ends(boundary, made)
                                if math.dist(start, corner) < 1e-9 and not any(edge.IsEqual(e) for e in edges))
            edges.append(edge)
        torus = TopoDS.Face_s(made.EmptyCopied())
        BRep_Builder().Add(torus, wire(edges))
        self.assertEqual(corner, (0., 0.))
        for shape in (torus, torus.Reversed()):
            self.assertTrue(occt.Face(shape).isValid())
            with mock.patch.object(occt.Shape, 'isValid', lambda shape: True):
                self.assertEqual(self.separate(occt.Face(shape))[1], [])

    def test_a_rebuilt_face_with_another_area_is_refused(self):
        face = occt.Face(block()[TOP])
        for before, after, accepted in ((2., 2. + 1.9e-9, True), (2., 2. + 2.1e-9, False), (2., 2. - 2.1e-9, False),
                                        (2., math.nan, False), (0., 0., False), (-2., -2., False)):
            with self.subTest(before=before, after=after), \
                    mock.patch('cq_acis._touching_wires._area', side_effect=(before, after)):
                self.assertEqual(len(self.separate(face)[1]), int(accepted))


if __name__ == '__main__':
    unittest.main()
