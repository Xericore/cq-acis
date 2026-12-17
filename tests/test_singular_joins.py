"""Trims that meet on a singular point of their own support."""
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement

N = a.NULL_REF
R = a.EntityRef
RADIUS = 2.0


def raw(index, name):
    return a.RawEntity(index, name, N, None)


def solid(points, curves, faces, *, resabs=1e-6):
    """A closed body from shared vertices, edges and oriented face loops.

    ``curves`` holds ``(make, start, end, start_parameter, end_parameter)``
    with ``make(index)`` building the curve entity. ``faces`` holds
    ``(make, loop)`` with ``loop`` a list of ``(edge, reversed)`` uses that
    runs counterclockwise seen from outside the body.
    """
    entries = [None] * 3
    face_at = len(entries)
    entries.extend([None] * (2 * len(faces)))                  # face, surface
    loop_at = len(entries)
    entries.extend([None] * len(faces))
    coedge_at = len(entries)
    uses = [(f, position, edge, sense) for f, (_, loop) in enumerate(faces)
            for position, (edge, sense) in enumerate(loop)]
    entries.extend([None] * len(uses))
    edge_at = len(entries)
    entries.extend([None] * (2 * len(curves)))                 # edge, curve
    vertex_at = len(entries)
    entries.extend([None] * (2 * len(points)))                 # vertex, point

    entries[0] = a.BodyEntity(raw(0, 'body'), N, R(1), N, N)
    entries[1] = a.LumpEntity(raw(1, 'lump'), N, N, R(2), R(0))
    entries[2] = a.ShellEntity(raw(2, 'shell'), N, N, N, R(face_at), N, R(1))
    by_edge = {}
    for index, (_, _, edge, _) in enumerate(uses):
        by_edge.setdefault(edge, []).append(coedge_at + index)
    first_use = {}
    for index, (f, position, edge, sense) in enumerate(uses):
        size = len(faces[f][1])
        start = index - position
        partner = next(i for i in by_edge[edge] if i != coedge_at + index)
        entries[coedge_at + index] = a.CoedgeEntity(
            raw(coedge_at + index, 'coedge'), N, R(coedge_at + start + (position + 1) % size),
            R(coedge_at + start + (position - 1) % size), R(partner), R(edge_at + 2 * edge), sense,
            R(loop_at + f), N)
        first_use.setdefault(f, coedge_at + index)
    for f, (make, _) in enumerate(faces):
        index = face_at + 2 * f
        following = R(index + 2) if f + 1 < len(faces) else N
        entries[index] = a.FaceEntity(raw(index, 'face'), N, following, R(loop_at + f), R(2), N,
                                      R(index + 1), False, False, None)
        entries[index + 1] = make(index + 1)
        entries[loop_at + f] = a.LoopEntity(raw(loop_at + f, 'loop'), N, N, R(first_use[f]), R(index))
    for e, (make, start, end, first, last) in enumerate(curves):
        index = edge_at + 2 * e
        entries[index] = a.EdgeEntity(raw(index, 'edge'), N, R(vertex_at + 2 * start), first,
                                      R(vertex_at + 2 * end), last, R(by_edge[e][0]), R(index + 1), False, None)
        entries[index + 1] = make(index + 1)
    for v, location in enumerate(points):
        index = vertex_at + 2 * v
        edge = next(e for e, curve in enumerate(curves) if v in curve[1:3])
        entries[index] = a.VertexEntity(raw(index, 'vertex'), N, R(edge_at + 2 * edge), R(index + 1))
        entries[index + 1] = a.PointEntity(raw(index + 1, 'point'), N, location)
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=resabs), tuple(entries))


def arc(normal, major):
    return lambda index: a.EllipseCurveEntity(raw(index, 'ellipse-curve'), N, a.Vec3(0, 0, 0), normal, major, 1., None)


def line(direction):
    return lambda index: a.StraightCurveEntity(raw(index, 'straight-curve'), N, a.Vec3(0, 0, 0), direction, None)


def plane(normal, u_direction):
    return lambda index: a.PlaneSurfaceEntity(raw(index, 'plane-surface'), N, a.Vec3(0, 0, 0), normal, u_direction,
                                              False, None, None)


def sphere(pole=a.Vec3(0, 0, 1), u_direction=a.Vec3(1, 0, 0)):
    return lambda index: a.SphereSurfaceEntity(raw(index, 'sphere-surface'), N, a.Vec3(0, 0, 0), RADIUS, pole,
                                               u_direction, False, None, None)


def octant(spherical=None):
    """The part of a ball in the first octant: its curved face runs through the pole."""
    r = RADIUS
    points = [a.Vec3(r, 0, 0), a.Vec3(0, r, 0), a.Vec3(0, 0, r), a.Vec3(0, 0, 0)]
    quarter = math.pi / 2
    curves = [
        (arc(a.Vec3(0, 0, 1), a.Vec3(r, 0, 0)), 0, 1, 0., quarter),     # equator, +X to +Y
        (arc(a.Vec3(1, 0, 0), a.Vec3(0, r, 0)), 1, 2, 0., quarter),     # meridian, +Y to the pole
        (arc(a.Vec3(0, 1, 0), a.Vec3(0, 0, r)), 2, 0, 0., quarter),     # meridian, the pole to +X
        (line(a.Vec3(1, 0, 0)), 3, 0, 0., r),
        (line(a.Vec3(0, 1, 0)), 3, 1, 0., r),
        (line(a.Vec3(0, 0, 1)), 3, 2, 0., r),
    ]
    faces = [
        (spherical or sphere(), [(0, False), (1, False), (2, False)]),
        (plane(a.Vec3(0, 0, -1), a.Vec3(1, 0, 0)), [(4, False), (0, True), (3, True)]),
        (plane(a.Vec3(-1, 0, 0), a.Vec3(0, 1, 0)), [(5, False), (1, True), (4, True)]),
        (plane(a.Vec3(0, -1, 0), a.Vec3(1, 0, 0)), [(3, False), (2, True), (5, True)]),
    ]
    return solid(points, curves, faces)


class SingularJoinTests(unittest.TestCase):
    def test_trims_through_a_sphere_pole_close_with_a_degenerated_edge(self):
        for backend in ('occt',):
            with self.subTest(backend=backend):
                model = octant()
                converter = a.CadQueryConverter(model, backend=backend)
                shape = converter.convert_body(model.bodies()[0])
                self.assertTrue(shape.isValid())
                self.assertEqual(len(shape.Solids()), 1)
                self.assertAlmostEqual(shape.Volume(), math.pi * RADIUS ** 3 / 6, places=9)
                self.assertAlmostEqual(shape.Area(), math.pi * RADIUS ** 2 * (0.5 + 0.75), places=9)
                record, = converter.degenerate_edges
                self.assertEqual(record['method'], 'singular_point_of_source_support')
                (u0, v0), (u1, v1) = record['uv']
                self.assertAlmostEqual(v0, math.pi / 2, places=12)
                self.assertAlmostEqual(v1, math.pi / 2, places=12)
                self.assertAlmostEqual(abs(u1 - u0), math.pi / 2, places=12)
                self.assertEqual(converter.tolerant_pcurve_joins, [])
                self.assertEqual(len(converter.source_faces(shape)), 4)

    def test_face_away_from_the_pole_needs_no_degenerated_edge(self):
        # The same body on a chart whose poles and seam lie outside the curved face.
        model = octant(sphere(pole=a.Vec3(1, -1, 0).normalized(), u_direction=a.Vec3(0, 0, -1)))
        converter = a.CadQueryConverter(model, backend='occt')
        shape = converter.convert_body(model.bodies()[0])
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), math.pi * RADIUS ** 3 / 6, places=7)
        self.assertEqual(converter.degenerate_edges, [])

    def test_only_a_shared_vertex_on_a_singular_segment_qualifies(self):
        model = octant()
        converter = a.CadQueryConverter(model, backend='occt')
        placement = _Placement(None, 1.)
        face = next(entity for entity in model.entities if isinstance(entity, a.FaceEntity))
        loop = model.resolve(face.loop)
        equator, to_pole, from_pole = converter._coedges(loop)
        surface = converter._closed_analytic_geometry(face, model.resolve(face.surface), placement).surface
        pole = math.pi / 2
        # The two meridians share the pole vertex; its whole iso-segment is one point.
        self.assertTrue(converter._singular_join(surface, (pole, pole), (0., pole), to_pole, from_pole))
        # The same vertex pair away from the pole is an ordinary gap.
        self.assertFalse(converter._singular_join(surface, (pole, 1.), (0., 1.), to_pole, from_pole))
        # A gap that also moves off the pole is not closed by the support.
        self.assertFalse(converter._singular_join(surface, (pole, pole), (0., pole - 1e-3), to_pole, from_pole))
        # Trims that end at different source vertices never qualify.
        self.assertFalse(converter._singular_join(surface, (pole, pole), (0., pole), to_pole, equator))
        self.assertFalse(converter._singular_join(surface, (pole, pole), (0., pole), None, from_pole))


if __name__ == '__main__':
    unittest.main()
