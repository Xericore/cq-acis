"""Edges that a face boundary walks out and straight back (synthetic geometry only).

Where another part of the boundary touches a face along a line, the source can store that line in the loops of the touched
face: as a spur in a loop or as a loop of its own. A slit that ends inside the face has the same form. The two coedges
enclose nothing. The faces here have areas known in closed form, with and without the line.
"""
from contextlib import contextmanager, nullcontext
from dataclasses import replace
import math
from types import SimpleNamespace
import unittest
from unittest import mock

import cq_acis as a
from cq_acis._analytic_seams import _crossing_parameter
from cq_acis._retraced_edges import _check_same_region, _with_internal_edges, cut_loop, kept_lines, seam_meets_a_line
from cq_acis.cadquery import _Placement
from test_m4_geometry import raw
from test_paired_rings import box, polyhedron
from test_periodic_chart_seams import FaceModel, cone_surface, cylinder_surface, reversed_loops
from test_sphere_charts import normal_at

N, R = a.NULL_REF, a.EntityRef
PLACEMENT = _Placement(None, 1.)
RADIUS, HEIGHT, BALL, CUT = 4., 6., 5., 3.  # The ball is cut at z = CUT, where its section has the radius 4.
BAND = 2 * math.pi * RADIUS * HEIGHT


class Face(FaceModel):
    """One face whose coedges can share an edge."""

    def __init__(self, surface):
        super().__init__(cylinder_surface(RADIUS))
        self.entries[1] = replace(surface, raw=raw(1, surface.raw.type_name))
        self.vertices = {}

    def at(self, x, y, z):
        if (x, y, z) not in self.vertices:
            self.vertices[x, y, z] = self.vertex(x, y, z)
        return self.vertices[x, y, z]

    def edge(self, curve, start, t0, end, t1):
        i = self._reserve()
        self.entries[i] = a.EdgeEntity(raw(i, 'edge'), N, start, t0, end, t1, N, curve, False, None)
        return i

    def straight(self, p, q):
        start, end = self.at(*p), self.at(*q)
        curve, length = self.line(start, end)
        return self.edge(curve, start, 0., end, length)

    def arc(self, z, t0, t1, radius=RADIUS):
        """Part of a horizontal circle around the z axis, between two angles."""
        ends = [self.at(radius * math.cos(t), radius * math.sin(t), z) for t in (t0, t1 % (2 * math.pi))]
        return self.edge(self.circle(z, radius), ends[0], t0, ends[1], t1)

    def boundary(self, *uses):
        """A loop of ``(edge, coedge reversed)``."""
        loop = self._reserve()
        first = self._reserve(len(uses))
        for j, (edge, reverse) in enumerate(uses):
            self.entries[first + j] = a.CoedgeEntity(
                raw(first + j, 'coedge'), N, R(first + (j + 1) % len(uses)), R(first + (j - 1) % len(uses)), N, R(edge),
                reverse, R(loop), N)
        self.loops.append((loop, first))

    def polygon(self, *points):
        """A loop through ``points``; a step back over the last edge uses that edge again."""
        used, uses = {}, []
        for p, q in zip(points, points[1:] + points[:1]):
            if (q, p) in used:
                uses.append((used[q, p], True))
            else:
                used[p, q] = self.straight(p, q)
                uses.append((used[p, q], False))
        self.boundary(*uses)


def on_cylinder(angle, z):
    return RADIUS * math.cos(angle), RADIUS * math.sin(angle), z


def plane():
    return a.PlaneSurfaceEntity(raw(1, 'plane-surface'), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), a.Vec3(1, 0, 0), False, None,
                                None)


def ball():
    return a.SphereSurfaceEntity(raw(1, 'sphere-surface'), N, a.Vec3(0, 0, 0), BALL, a.Vec3(0, 0, 1), a.Vec3(1, 0, 0), False,
                                 None, None)


OUTLINE = [(0., 0., 0.), (10., 0., 0.), (10., 8., 0.), (0., 8., 0.)]
HOLE = [(2., 2., 0.), (2., 6., 0.), (4., 6., 0.), (4., 2., 0.)]


def plane_with_a_spur():
    m = Face(plane())
    m.polygon(*OUTLINE, (0., 4., 0.), (3., 4., 0.), (0., 4., 0.))
    return m


def plane_with_a_nested_spur():
    m = Face(plane())
    m.polygon(*OUTLINE, (0., 4., 0.), (3., 4., 0.), (3., 5., 0.), (3., 4., 0.), (0., 4., 0.))
    return m


def plane_with_a_forked_spur():
    m = Face(plane())
    m.polygon(*OUTLINE, (0., 4., 0.), (3., 4., 0.), (3., 5., 0.), (3., 4., 0.), (3., 3., 0.), (3., 4., 0.), (0., 4., 0.))
    return m


def plane_with_a_spur_over_the_end_of_the_list():
    m = Face(plane())
    m.polygon((3., 4., 0.), (0., 4., 0.), *OUTLINE, (0., 4., 0.))
    return m


def plane_with_a_slit():
    m = Face(plane())
    m.polygon(*OUTLINE)
    m.polygon((3., 4., 0.), (7., 4., 0.))
    return m


def plane_with_a_spur_in_a_hole():
    m = Face(plane())
    m.polygon(*OUTLINE)
    m.polygon(*HOLE, (7., 2., 0.), (4., 2., 0.))
    return m


def full_rims(m, *spur):
    """The two rims of the cylinder; ``spur`` follows on the lower one, from its vertex at angle 0."""
    m.boundary((m.arc(0., 0., 2 * math.pi), False), *spur)
    m.boundary((m.arc(HEIGHT, 0., 2 * math.pi), True))


def cylinder_with_a_spur():
    m = Face(cylinder_surface(RADIUS))
    line = m.straight(on_cylinder(0., 0.), on_cylinder(0., 2.))
    full_rims(m, (line, False), (line, True))
    return m


def cylinder_window(m, *spur):
    """A hole over the angles 2 to 3 and the heights 2 to 4, clockwise; ``spur`` follows on its corner (2, 2)."""
    left = m.straight(on_cylinder(2., 2.), on_cylinder(2., 4.))
    right = m.straight(on_cylinder(3., 4.), on_cylinder(3., 2.))
    m.boundary((left, False), (m.arc(4., 2., 3.), False), (right, False), (m.arc(2., 2., 3.), True), *spur)


def cylinder_with_a_slit_beside_a_hole(*, slit=True):
    m = Face(cylinder_surface(RADIUS))
    full_rims(m)
    cylinder_window(m)
    if slit:
        m.polygon(on_cylinder(1., 2.), on_cylinder(1., 5.))
    return m


def cylinder_patch(*, spur=True):
    """A part of the cylinder over the angles .5 to 2, with a spur up from its lower arc."""
    m = Face(cylinder_surface(RADIUS))
    line = m.straight(on_cylinder(1., 0.), on_cylinder(1., 5.))
    m.boundary((m.arc(0., .5, 1.), False), *([(line, False), (line, True)] if spur else []), (m.arc(0., 1., 2.), False),
               (m.straight(on_cylinder(2., 0.), on_cylinder(2., HEIGHT)), False), (m.arc(HEIGHT, .5, 2.), True),
               (m.straight(on_cylinder(.5, HEIGHT), on_cylinder(.5, 0.)), False))
    return m


def cylinder_with_a_nested_spur_beside_a_hole():
    """The spur runs up a generator and on along an arc."""
    m = Face(cylinder_surface(RADIUS))
    line, arc = m.straight(on_cylinder(0., 0.), on_cylinder(0., 3.)), m.arc(3., 0., 1.)
    full_rims(m, (line, False), (arc, False), (arc, True), (line, True))
    cylinder_window(m)
    return m


def cylinder_with_a_nested_spur_in_a_hole():
    m = Face(cylinder_surface(RADIUS))
    full_rims(m)
    line, arc = m.straight(on_cylinder(2., 2.), on_cylinder(2., 1.)), m.arc(1., 1., 2.)
    cylinder_window(m, (line, False), (arc, True), (arc, False), (line, True))
    return m


def meridian(m, t0, t1):
    """The arc of the ball over y = 0, x > 0 between two angles above the equator."""
    i = m._reserve()
    m.entries[i] = a.EllipseCurveEntity(raw(i, 'ellipse-curve'), N, a.Vec3(0, 0, 0), a.Vec3(0, -1, 0), a.Vec3(BALL, 0, 0), 1.,
                                        None)
    ends = [m.at(BALL * math.cos(t), 0., BALL * math.sin(t)) for t in (t0, t1)]
    return m.edge(R(i), ends[0], t0, ends[1], t1)


def ball_cap_with_its_meridian():
    """The cap above z = CUT; its loop holds the arc from the rim to the pole, out and back."""
    m = Face(ball())
    low = math.asin(CUT / BALL)
    rim = m.edge(m.circle(CUT, RADIUS), m.at(BALL * math.cos(low), 0., BALL * math.sin(low)), 0.,
                 m.at(BALL * math.cos(low), 0., BALL * math.sin(low)), 2 * math.pi)
    line = meridian(m, low, math.pi / 2)
    m.boundary((rim, False), (line, False), (line, True))
    return m


def ball_with_a_slit():
    """The whole ball: its only loop is a line."""
    m = Face(ball())
    line = meridian(m, .2, .9)
    m.boundary((line, False), (line, True))
    return m


# The area, a point on the line, a point of the face and the normal of the surface there.
UP, SIDE = ((8., 1., 0.), (0., 0., 1.)), (on_cylinder(5., 3.), on_cylinder(5., 0.))
BEHIND = BAND - RADIUS * 1. * 2.  # The band without the window.
FORMS = {
    plane_with_a_slit: (80., (5., 4., 0.), *UP),
    cylinder_patch: (1.5 * RADIUS * HEIGHT, on_cylinder(1., 3.), on_cylinder(1.5, 3.), on_cylinder(1.5, 0.)),
    cylinder_with_a_slit_beside_a_hole: (BEHIND, on_cylinder(1., 4.), *SIDE),
    cylinder_with_a_nested_spur_beside_a_hole: (BEHIND, on_cylinder(.5, 3.), *SIDE),
    cylinder_with_a_nested_spur_in_a_hole: (BEHIND, on_cylinder(1.5, 1.), *SIDE),
    ball_cap_with_its_meridian: (2 * math.pi * BALL * (BALL - CUT), None, (0., -3., 4.), (0., -3., 4.)),
    ball_with_a_slit: (4 * math.pi * BALL ** 2, None, (0., -3., 4.), (0., -3., 4.)),
}
# The default constructions build these with the line in the source.
ACCEPTED = {
    plane_with_a_spur: 80., plane_with_a_nested_spur: 80., plane_with_a_forked_spur: 80.,
    plane_with_a_spur_over_the_end_of_the_list: 80., plane_with_a_spur_in_a_hole: 72., cylinder_with_a_spur: BAND,
}


def convert(model, placement=PLACEMENT, **options):
    """(converter, face or the error)."""
    c = a.CadQueryConverter(model, backend='occt', **options)
    try:
        return c, c._face(model.entities[0], placement)
    except a.CadQueryConversionError as error:
        return c, error


def boundary_distance(face, point):
    """The distance of a point from the edges of the face, its chart seam included."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    return min(BRepExtrema_DistShapeShape(vertex, edge.wrapped).Value() for edge in face.Edges())


def records(c):
    """The rows a conversion left, without those of this fallback."""
    return {name: rows for name, rows in vars(c).items()
            if isinstance(rows, list) and not name.startswith(('retraced_edge', '_sewn_faces'))}


def without_the_fallback(c, build):
    """The error of ``build`` when no line is found in any loop."""
    with mock.patch('cq_acis._retraced_edges._reduced_loops', return_value=None):
        try:
            return build(c)
        except a.CadQueryConversionError as error:
            return error


class CutTests(unittest.TestCase):
    def cut(self, *uses):
        """The positions left of ``uses``: an edge number, negative for the opposite sense."""
        coedges = [SimpleNamespace(edge=SimpleNamespace(index=abs(use)), reversed=use < 0, at=k) for k, use in enumerate(uses)]
        left, cut = cut_loop(coedges)
        self.assertEqual(sorted([*left, *cut], key=lambda c: c.at), coedges)
        return [coedge.at for coedge in left]

    def test_neighbours_that_use_one_edge_in_opposite_senses_are_cut(self):
        self.assertEqual(self.cut(1, 2, -2, 3), [0, 3])
        self.assertEqual(self.cut(1, 2, 3, -3, -2, 4), [0, 5])
        self.assertEqual(self.cut(1, 2, 3, -3, 4, -4, -2), [0])
        self.assertEqual(self.cut(-2, 1, 3, 2), [1, 2])
        self.assertEqual(self.cut(-3, -2, 1, 2, 3), [2])
        self.assertEqual(self.cut(1, -1), [])

    def test_other_loops_stay_whole(self):
        for uses in ((1,), (1, 2), (1, 1), (1, 2, 3), (1, 2, -1, 3), (1, 2, 1, 2)):
            with self.subTest(uses=uses):
                self.assertEqual(self.cut(*uses), list(range(len(uses))))


class FaceTests(unittest.TestCase):
    def test_a_line_walked_out_and_back_is_left_out_of_the_face(self):
        for form, (area, line, point, normal) in FORMS.items():
            with self.subTest(form=form.__name__):
                model = form().model()
                first = without_the_fallback(a.CadQueryConverter(model, backend='occt'),
                                             lambda c: c._face(model.entities[0], PLACEMENT))
                self.assertEqual((first.code, str(first)), ('geometry.face_invalid', 'face $0: face is invalid'))
                c, face = convert(model)
                self.assertNotIsInstance(face, Exception, c.retraced_edge_refusals)
                self.assertTrue(face.isValid())
                self.assertAlmostEqual(face.Area(), area, delta=1e-6 * area)
                self.assertGreater(sum(x * y for x, y in zip(normal_at(face, point), normal)), .999 * math.hypot(*normal))
                if line is not None:  # On the ball the chart seam can run along the same meridian.
                    self.assertGreater(boundary_distance(face, line), .1)
                record, = c.retraced_edge_faces
                self.assertEqual((record['face'], c.retraced_edge_refusals), (0, []))
                cut = {model.entities[i].edge.index for i in record['coedges']}
                self.assertEqual((sorted(cut), len(record['coedges'])), (record['edges'], 2 * len(cut)))

    def test_a_reversed_face_keeps_its_side(self):
        m = cylinder_patch()
        reversed_loops(m)
        c, face = convert(m.model(reversed_face=True))
        self.assertEqual(len(c.retraced_edge_faces), 1)
        x, y, _ = normal_at(face, on_cylinder(1.5, 3.))
        self.assertLess(x * math.cos(1.5) + y * math.sin(1.5), -.999)

    def test_a_face_that_the_default_constructions_build_is_left_alone(self):
        for form, area in ACCEPTED.items():
            with self.subTest(form=form.__name__):
                c, face = convert(form().model())
                self.assertAlmostEqual(face.Area(), area, delta=1e-6 * area)
                self.assertEqual((c.retraced_edge_faces, c.retraced_edge_refusals), ([], []))

    def test_the_records_are_those_of_the_face_without_the_line(self):
        c, face = convert(cylinder_patch().model())
        plain, _ = convert(cylinder_patch(spur=False).model())
        self.assertTrue(plain.pcurve_checks)
        self.assertEqual({name: len(rows) for name, rows in records(c).items()},
                         {name: len(rows) for name, rows in records(plain).items()})
        self.assertFalse({row['coedge'] for row in c.pcurve_checks} & set(c.retraced_edge_faces[0]['coedges']))
        self.assertEqual((c.pcurve_count, c.pcurve_max_deviation), (plain.pcurve_count, plain.pcurve_max_deviation))

    def test_the_records_of_a_stored_fit_that_the_face_keeps_stay(self):
        """They are written when the curve is read first. The second build uses it and does not write them again."""
        def band(slit):
            m = cylinder_with_a_slit_beside_a_hole(slit=slit)
            rim = next(i for i, e in enumerate(m.entries) if isinstance(e, a.EdgeEntity) and e.end_parameter == 2 * math.pi
                       and m.entries[e.curve.index].center.z == HEIGHT)
            m.entries[rim] = replace(m.entries[rim], curve=m.stored_fit_circle(HEIGHT, RADIUS))
            return m.model()
        c, face = convert(band(True))
        plain, _ = convert(band(False))
        self.assertAlmostEqual(face.Area(), BEHIND, delta=1e-3 * BEHIND)
        self.assertEqual(len(c.retraced_edge_faces), 1, c.retraced_edge_refusals)
        self.assertEqual((len(c.approximations), len(plain.approximations)), (1, 1))

    def assert_first_refusal(self, model, reason, placement=PLACEMENT, code='geometry.face_invalid', patch=nullcontext()):
        """The face stays refused as without the fallback, with the same records and one refusal more."""
        plain = a.CadQueryConverter(model, backend='occt')
        first = without_the_fallback(plain, lambda c: c._face(model.entities[0], placement))
        with patch:
            c, error = convert(model, placement)
        self.assertEqual((error.code, str(error)), (first.code, str(first)))
        self.assertEqual(error.code, code)
        self.assertEqual(records(c), records(plain))
        self.assertEqual((c.pcurve_count, c.pcurve_max_deviation), (plain.pcurve_count, plain.pcurve_max_deviation))
        self.assertEqual(c.retraced_edge_faces, [])
        refusal, = c.retraced_edge_refusals
        self.assertEqual(refusal['face'], 0)
        self.assertIn(reason, refusal['reason'])

    def test_a_line_that_crosses_another_loop_stays(self):
        m = Face(cylinder_surface(RADIUS))
        full_rims(m)
        cylinder_window(m)
        m.polygon(on_cylinder(2.5, 1.), on_cylinder(2.5, 3.))
        self.assert_first_refusal(m.model(), 'two boundary loops touch')

    def test_a_line_that_ends_on_another_loop_stays(self):
        m = Face(plane())
        m.polygon(*OUTLINE)
        m.polygon((3., 4., 0.), (10., 4., 0.))
        self.assert_first_refusal(m.model(), 'two boundary loops touch')

    def test_a_line_that_joins_two_places_of_its_loop_stays(self):
        m = Face(cylinder_surface(RADIUS))
        line = m.straight(on_cylinder(1., 0.), on_cylinder(1., HEIGHT))
        m.boundary((m.arc(0., .5, 1.), False), (line, False), (line, True), (m.arc(0., 1., 2.), False),
                   (m.straight(on_cylinder(2., 0.), on_cylinder(2., HEIGHT)), False), (m.arc(HEIGHT, 1., 2.), True),
                   (m.arc(HEIGHT, .5, 1.), True), (m.straight(on_cylinder(.5, HEIGHT), on_cylinder(.5, 0.)), False))
        self.assert_first_refusal(m.model(), 'joins two places of the boundary')

    def test_a_closed_edge_walked_twice_stays(self):
        """It is no line: it parts the face in two."""
        m = Face(cylinder_surface(RADIUS))
        full_rims(m)
        cylinder_window(m)
        ring = m.arc(5., 0., 2 * math.pi)
        m.boundary((ring, False), (ring, True))
        self.assert_first_refusal(m.model(), 'closes a ring')

    def test_edges_that_close_a_ring_stay(self):
        m = Face(plane())
        m.polygon(*OUTLINE)
        p, q, r = (3., 3., 0.), (6., 3., 0.), (6., 6., 0.)
        ring = [m.straight(*ends) for ends in ((p, q), (q, r), (r, p))]
        m.boundary(*((edge, False) for edge in ring), *((edge, True) for edge in reversed(ring)))
        self.assert_first_refusal(m.model(), 'closes a ring')

    def test_two_edges_on_one_line_stay(self):
        """The way back is another edge record: which edge the neighbour uses cannot be told."""
        m = Face(cylinder_surface(RADIUS))
        full_rims(m)
        cylinder_window(m)
        p, q = on_cylinder(1., 2.), on_cylinder(1., 5.)
        m.boundary((m.straight(p, q), False), (m.straight(q, p), False))
        c, error = convert(m.model())
        self.assertEqual((error.code, c.retraced_edge_faces, c.retraced_edge_refusals), ('geometry.face_invalid', [], []))

    def test_a_saved_chart_range_stays_refused(self):
        m = cylinder_patch()
        m.entries[1] = replace(m.entries[1], u_range=a.ParameterRange(0., 1.))
        self.assert_first_refusal(m.model(), 'saved chart range')

    def test_a_mirrored_placement_stays_refused(self):
        transform = a.TransformEntity(raw(0, 'transform'), (1., 0., 0., 0., 1., 0., 0., 0., -1., 0., 0., 0.), 1., False, True,
                                      False)
        self.assert_first_refusal(cylinder_patch().model(), 'mirrored placement', _Placement(transform, 1.))

    def test_a_line_on_a_stored_fit_stays(self):
        """Without the line nothing would use the fit, and a fit in the records has to be used."""
        m = Face(cylinder_surface(RADIUS))
        line = m.straight((RADIUS, 0., 0.), (RADIUS, 0., 3.))
        arc = m.edge(m.stored_fit_circle(3., RADIUS), m.at(RADIUS, 0., 3.), 0., m.at(0., RADIUS, 3.), math.pi / 2)
        full_rims(m, (line, False), (arc, False), (arc, True), (line, True))
        cylinder_window(m)
        # The repair of fitted faces builds this one. The rule is for the faces that it cannot repair.
        with mock.patch.object(a.CadQueryConverter, '_heal_approximated_face', lambda c, face, result: result):
            self.assert_first_refusal(m.model(), 'no exact source curve')

    def test_a_line_with_a_saved_uv_curve_stays(self):
        model = cylinder_patch().model()
        entities = list(model.entities)
        spur = next(i for i, e in enumerate(entities) if isinstance(e, a.CoedgeEntity) and e.reversed
                    and entities[e.edge.index].curve == entities[entities[i - 1].edge.index].curve)
        entities[spur] = replace(entities[spur], pcurve=R(len(entities)))
        entities.append(a.RawEntity(len(entities), 'pcurve', N, None))
        model = a.AcisModel(model.metadata, tuple(entities))
        self.assert_first_refusal(model, 'saved UV curve')

    def test_a_second_build_that_fails_leaves_the_first_refusal(self):
        real = a.CadQueryConverter._face_of_loops

        def crossed(c, face, placement, loops=None):
            result = real(c, face, placement, loops)
            return result if loops is None else None
        self.assert_first_refusal(cylinder_patch().model(), 'invalid without the line as well',
                                  patch=mock.patch.object(a.CadQueryConverter, '_face_of_loops', crossed))

    def test_an_error_of_the_kernel_leaves_the_first_refusal(self):
        for error in (RuntimeError('kernel'), a.CadQueryConversionError('no', code='geometry.other')):
            with self.subTest(error=error):
                self.assert_first_refusal(cylinder_patch().model(), str(error), patch=second_build(error))

    def test_running_out_of_memory_is_no_refusal(self):
        model = cylinder_patch().model()
        with second_build(MemoryError()), self.assertRaises(MemoryError):
            a.CadQueryConverter(model, backend='occt')._face(model.entities[0], PLACEMENT)

    def test_a_cylinder_without_another_loop_has_no_region(self):
        m = Face(cylinder_surface(RADIUS))
        m.polygon(on_cylinder(1., 2.), on_cylinder(1., 5.))
        c, error = convert(m.model())
        self.assertIsInstance(error, a.CadQueryConversionError)
        self.assertEqual(c.retraced_edge_faces, [])

    def test_a_plane_without_another_loop_has_no_region(self):
        m = Face(plane())
        m.polygon((3., 4., 0.), (7., 4., 0.))
        c, error = convert(m.model())
        self.assertIsInstance(error, a.CadQueryConversionError)
        self.assertEqual(c.retraced_edge_faces, [])


@contextmanager
def second_build(result):
    """Every build of a face without its line raises ``result``, or returns what it makes of the built face."""
    real = a.CadQueryConverter._face_of_loops

    def build(c, face, placement, loops=None):
        built = real(c, face, placement, loops)
        if loops is None:
            return built
        if isinstance(result, BaseException):
            raise result
        return result(c, built)
    with mock.patch.object(a.CadQueryConverter, '_face_of_loops', build):
        yield


def slab_and_ridge():
    """A slab below z = 0 and a prism that stands on it with one edge, which is a loop of its own in the top of the slab."""
    slab = box((-3., -3., -1.), (3., 3., 0.))
    slab[1].append([(-1., 0., 0.), (1., 0., 0.)])
    (a0, b0, c0), (a1, b1, c1) = ([(x, y, z) for y, z in ((0., 0.), (1., 1.), (-1., 1.))] for x in (-1., 1.))
    return slab + [[[a0, c0, b0]], [[a1, b1, c1]], [[a0, a1, c1, c0]], [[a1, a0, b0, b1]], [[b0, c0, c1, b1]]]


class Body(Face):
    """One shell whose faces share edges; the faces are listed in the order they are added."""

    def __init__(self):
        self.entries, self.vertices, self.faces, self.loops = [None] * 3, {}, [], []

    def face(self, surface, *loops, reversed_face=False):
        self.loops = []
        for uses in loops:
            self.boundary(*uses)
        s, f = self._reserve(2), len(self.entries) - 1
        self.entries[s] = replace(surface, raw=raw(s, surface.raw.type_name))
        for k, (loop, first) in enumerate(self.loops):
            following = R(self.loops[k + 1][0]) if k + 1 < len(self.loops) else N
            self.entries[loop] = a.LoopEntity(raw(loop, 'loop'), N, following, R(first), R(f))
        self.faces.append((f, R(self.loops[0][0]), R(s), reversed_face))

    def model(self, order=None):
        faces = [self.faces[k] for k in order or range(len(self.faces))]
        for (f, loop, surface, reversed_face), following in zip(faces, [R(face[0]) for face in faces[1:]] + [N]):
            self.entries[f] = a.FaceEntity(raw(f, 'face'), N, following, loop, R(2), N, surface, reversed_face, False, None)
        rings = {}
        for i, entity in enumerate(self.entries):
            if isinstance(entity, a.CoedgeEntity):
                rings.setdefault(entity.edge.index, []).append(i)
        for ring in rings.values():
            for i, partner in zip(ring, ring[1:] + ring[:1]):
                self.entries[i] = replace(self.entries[i], partner_coedge=R(partner))
        self.entries[0] = a.BodyEntity(raw(0, 'body'), N, R(1), N, N)
        self.entries[1] = a.LumpEntity(raw(1, 'lump'), N, N, R(2), R(0))
        self.entries[2] = a.ShellEntity(raw(2, 'shell'), N, N, N, R(faces[0][0]), N, R(1))
        return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(self.entries))


def flat(point, normal):
    x = (0., 0., 1.) if abs(normal[2]) < .9 else (1., 0., 0.)
    return replace(plane(), origin=a.Vec3(*point), normal=a.Vec3(*normal).normalized(), u_direction=a.Vec3(*x))


def rod_and_ridge(angle=0., low=0., high=2., *, slit=False, base=0., m=None):
    """A rod around the z axis and a prism whose edge lies on it, from the height ``low`` to ``high`` at ``angle``.

    With ``slit`` the side of the rod has a second spur, down from its upper rim, that no other face uses. The rod stands on
    the height ``base``. With ``m`` the faces are added to that body.
    """
    m, low, high, top = m or Body(), base + low, base + high, base + HEIGHT
    line = m.straight(*(on_cylinder(angle, z) for z in (low, high)))
    rims = [m.arc(z, start, start + 2 * math.pi) for z, start in ((base, angle), (top, angle + 2 if slit else angle))]
    other = m.straight(on_cylinder(angle + 2, top), on_cylinder(angle + 2, top - 1.))
    m.face(cylinder_surface(RADIUS), [(rims[0], False), (line, False), (line, True)],
           [(rims[1], True), *([(other, False), (other, True)] if slit else [])])
    m.face(flat((0, 0, base), (0, 0, -1)), [(rims[0], True)])
    m.face(flat((0, 0, top), (0, 0, 1)), [(rims[1], False)])
    ridge(m, line, angle, low, high)
    return m


def ridge(m, line, angle, low, high):
    """A prism over a triangle, whose edge ``line`` lies on the cylinder at ``angle``."""
    at = [on_cylinder(angle, z) for z in (low, high)]
    out, along = (math.cos(angle), math.sin(angle)), (-math.sin(angle), math.cos(angle))
    far = [[(RADIUS * out[0] + 2 * out[0] + s * along[0], RADIUS * out[1] + 2 * out[1] + s * along[1], z) for z in (low, high)]
           for s in (-1., 1.)]
    left, right = m.straight(*far[0]), m.straight(*far[1])
    ends = [[m.straight(at[k], far[0][k]), m.straight(far[0][k], far[1][k]), m.straight(far[1][k], at[k])] for k in (0, 1)]
    m.face(flat(at[0], (0, 0, -1)), [(edge, True) for edge in reversed(ends[0])])
    m.face(flat(at[1], (0, 0, 1)), [(edge, False) for edge in ends[1]])
    m.face(flat(at[0], (2 * along[0] * -1 - out[0], 2 * along[1] * -1 - out[1], 0)),
           [(ends[0][0], False), (left, False), (ends[1][0], True), (line, True)])
    m.face(flat(far[0][0], (*out, 0)), [(ends[0][1], False), (right, False), (ends[1][1], True), (left, True)])
    m.face(flat(at[0], (2 * along[0] - out[0], 2 * along[1] - out[1], 0)),
           [(ends[0][2], False), (line, False), (ends[1][2], True), (right, True)])


def collar(m, line, z, t0, t1):
    """A ring sector over a triangle, whose inner edge ``line`` is the arc of the cylinder at ``z`` between two angles."""
    p, q, s = ([(r * math.cos(t), r * math.sin(t), h) for t in (t0, t1 % (2 * math.pi))]
               for r, h in ((RADIUS, z), (5.5, z), (5.5, z + 2.)))
    outer, upper = m.arc(z, t0, t1, 5.5), m.arc(z + 2., t0, t1, 5.5)
    pq, qs, ps = ([m.straight(one[k], two[k]) for k in (0, 1)] for one, two in ((p, q), (q, s), (p, s)))
    m.face(flat((0, 0, z), (0, 0, -1)), [(line, False), (pq[1], False), (outer, True), (pq[0], True)])
    m.face(cylinder_surface(5.5), [(outer, False), (qs[1], False), (upper, True), (qs[0], True)])
    m.face(replace(cone_surface(), center=a.Vec3(0, 0, z)), [(ps[0], False), (upper, False), (ps[1], True), (line, True)],
           reversed_face=True)
    m.face(flat(p[0], (math.sin(t0), -math.cos(t0), 0)), [(pq[0], False), (qs[0], False), (ps[0], True)])
    m.face(flat(p[1], (-math.sin(t1), math.cos(t1), 0)), [(ps[1], False), (qs[1], True), (pq[1], True)])


def rod_with_lines(ridges=(), collars=(), *, spur=False, fit=False, halves=True):
    """A rod whose side holds the line of every ridge ``(angle, low, high)`` and collar ``(z, angle, angle)``.

    Each line is a loop of its own; with ``spur`` there is one more ridge up from the lower rim, whose line is a spur in the
    loop of that rim. With ``fit`` the upper rim is a stored fit. The rims start at the angle 0. The lower one is made of two
    arcs, unless ``halves`` is off: a band between two full circles with one line in it is built with its seam on the line.
    """
    m = Body()
    lower = [m.arc(0., 0., math.pi), m.arc(0., math.pi, 2 * math.pi)] if halves else [m.arc(0., 0., 2 * math.pi)]
    upper = m.arc(HEIGHT, 0., 2 * math.pi)
    if fit:
        end = m.at(RADIUS, 0., HEIGHT)
        upper = m.edge(m.stored_fit_circle(HEIGHT, RADIUS), end, 0., end, 2 * math.pi)
    lines = ([m.straight(on_cylinder(t, low), on_cylinder(t, high)) for t, low, high in ridges]
             + [m.arc(z, t0, t1) for z, t0, t1 in collars])
    up = [m.straight(on_cylinder(0., 0.), on_cylinder(0., 2.))] if spur else []
    m.face(cylinder_surface(RADIUS), [*((edge, False) for edge in lower), *((edge, back) for edge in up for back in (False, True))],
           [(upper, True)], *([(line, False), (line, True)] for line in lines))
    m.face(flat((0, 0, 0), (0, 0, -1)), [(edge, True) for edge in reversed(lower)])
    m.face(flat((0, 0, HEIGHT), (0, 0, 1)), [(upper, False)])
    for line, row in zip(lines, ridges):
        ridge(m, line, *row)
    for line, row in zip(lines[len(ridges):], collars):
        collar(m, line, *row)
    for line in up:
        ridge(m, line, 0., 0., 2.)
    return m.model(), lines + up


def slab_and_arch():
    """One body: an arch that stands on the slab with one leg and touches it along a line beside that."""
    slab = box((-3., -3., -1.), (3., 3., 0.))
    slab[1] += [[(-1., 0., 0.), (1., 0., 0.)], [(-1., 1.5, 0.), (-1., 2., 0.), (1., 2., 0.), (1., 1.5, 0.)]]
    section = [(2., 0.), (2., 2.), (-1., 2.), (-1., 1.), (0., 0.), (1., 1.), (1.5, 1.), (1.5, 0.)]
    low, high = ([(x, y, z) for y, z in section] for x in (-1., 1.))
    sides = [[[low[k], high[k], high[(k + 1) % 8], low[(k + 1) % 8]][::-1]] for k in range(7)]
    return slab + [[low[::-1]], [high]] + sides


def convert_shell(model, **options):
    c = a.CadQueryConverter(model, backend='occt', **options)
    try:
        return c, c.convert()[0]
    except a.CadQueryConversionError as error:
        return c, error


ROD, RIDGE = math.pi * RADIUS ** 2 * HEIGHT, 4.
OPEN = [4, 1, 5, 2, 0, 3, 7, 6]  # An order of the faces for which sewing leaves the rod with the ridge open.
CLOSED = [3, 6, 1, 5, 7, 0, 4, 2]  # And one for which it closes it.


class ShellTests(unittest.TestCase):
    def volumes(self, shape):
        self.assertNotIsInstance(shape, Exception, shape)
        return sorted(solid.Volume() for solid in shape.Solids())

    def first_refusal(self, model):
        c = a.CadQueryConverter(model, backend='occt')
        return c, without_the_fallback(c, lambda c: c.convert())

    def test_a_slit_along_a_contact_is_left_out_of_its_face(self):
        model, rings = polyhedron(slab_and_ridge())
        self.assertEqual(self.first_refusal(model)[1].code, 'geometry.face_invalid')
        c, shape = convert_shell(model)
        for volume, expected in zip(self.volumes(shape), (2., 36.), strict=True):
            self.assertAlmostEqual(volume, expected, places=6)
        self.assertEqual([(row['face'], row['edges']) for row in c.retraced_edge_faces], [(4, list(rings))])

    def test_a_spur_along_a_contact_that_sewing_joins_wrongly_is_left_out(self):
        for angle in (0., .7):
            with self.subTest(angle=angle):
                model = rod_and_ridge(angle).model(OPEN)
                self.assertEqual(self.first_refusal(model)[1].code, 'geometry.shell_open')
                c, shape = convert_shell(model)
                for volume, expected in zip(self.volumes(shape), (RIDGE, ROD), strict=True):
                    self.assertAlmostEqual(volume, expected, places=6)
                record, = c.retraced_edge_faces
                self.assertEqual(c.retraced_edge_refusals, [])
                # The rows of the first build and of the refused sewing are gone, those of the face in the shell stay.
                checked = [row['coedge'] for row in c.pcurve_checks]
                self.assertEqual(len(checked), len(set(checked)))
                self.assertFalse(set(checked) & set(record['coedges']))
                self.assertEqual({row['shell'] for row in c.shell_closure_checks}, {2})
                self.assertEqual(len(c.shell_closure_checks), 2)
                self.assertEqual(len(c._sewn_faces), len(c._built_faces[2]))
                self.assertEqual(sorted(c.source_faces(shape).values()), sorted(index for index, _ in c._built_faces[2]))

    def test_a_shell_that_is_not_refused_keeps_its_line(self):
        c, shape = convert_shell(rod_and_ridge().model(CLOSED))
        self.assertAlmostEqual(sum(self.volumes(shape)), ROD + RIDGE, places=6)
        self.assertEqual((c.retraced_edge_faces, c.retraced_edge_refusals), ([], []))

    def test_only_the_line_of_the_contact_is_left_out(self):
        """The second spur has two coedges, both of one face. Sewing leaves them free, and nothing touches the face there."""
        self.assert_first_refusal(['geometry.shell_open'], rod_and_ridge(slit=True).model(OPEN))

    def test_a_line_that_no_other_face_uses_does_not_explain_an_open_shell(self):
        m = Body()  # A rod without its upper end. The line has two coedges.
        line, rims = m.straight(on_cylinder(0., 0.), on_cylinder(0., 2.)), [m.arc(z, 0., 2 * math.pi) for z in (0., HEIGHT)]
        m.face(cylinder_surface(RADIUS), [(rims[0], False), (line, False), (line, True)], [(rims[1], True)])
        m.face(flat((0, 0, 0), (0, 0, -1)), [(rims[0], True)])
        c, error = convert_shell(m.model())
        self.assertEqual(error.code, 'geometry.shell_open')
        self.assertEqual((c.retraced_edge_faces, c.retraced_edge_refusals), ([], []))

    def assert_first_refusal(self, reasons, model=None, patch=nullcontext()):
        model = model or rod_and_ridge().model(OPEN)
        plain, first = self.first_refusal(model)
        with patch:
            c, error = convert_shell(model)
        self.assertIsInstance(error, a.CadQueryConversionError)
        self.assertEqual((error.code, str(error)), (first.code, str(first)))
        self.assertEqual({name: len(rows) for name, rows in records(c).items()},
                         {name: len(rows) for name, rows in records(plain).items()})
        self.assertEqual((c.pcurve_count, c.pcurve_max_deviation), (plain.pcurve_count, plain.pcurve_max_deviation))
        self.assertEqual(c.retraced_edge_faces, [])
        self.assertEqual(len(c.retraced_edge_refusals), len(reasons), c.retraced_edge_refusals)
        for row, reason in zip(c.retraced_edge_refusals, reasons):
            self.assertIn(reason, row['reason'])
        return c

    def test_a_new_face_that_is_not_the_first_one_leaves_the_first_refusal(self):
        none = 'no face could be built without its line'

        def band(radius, low, high):
            def build(c, built):
                from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
                from OCP.Geom import Geom_CylindricalSurface
                from OCP.gp import gp_Ax3
                return c.cq.Face(BRepBuilderAPI_MakeFace(
                    Geom_CylindricalSurface(gp_Ax3(), radius), 0., 2 * math.pi, low, high, 1e-7).Face())
            return build
        for name, other, reason in (
                ('turned round', lambda c, built: c._reverse_face(built), 'looks to the other side'),
                ('smaller', band(RADIUS, 0., 5.), 'the area changes'),
                ('elsewhere', band(RADIUS, 1., HEIGHT + 1.), 'covers another region'),
                ('on another surface', band(RADIUS * 2, 0., HEIGHT / 2), 'covers another region')):
            with self.subTest(name):
                c = self.assert_first_refusal([reason, none], patch=second_build(other))
                self.assertEqual([sorted(row) for row in c.retraced_edge_refusals], [['face', 'reason'], ['reason', 'shell']])

    def test_a_second_shell_that_is_refused_leaves_the_first_refusal(self):
        real, attempts = a.CadQueryConverter._sewn_shell, []

        def refused(c, shell, faces, built):
            attempts.append(built)
            real(c, shell, faces, built)  # Raises at the first attempt.
            raise a.CadQueryConversionError('second', code='geometry.shell_orientation')
        c = self.assert_first_refusal(['geometry.shell_orientation: second'],
                                      patch=mock.patch.object(a.CadQueryConverter, '_sewn_shell', refused))
        first, second = attempts
        self.assertIsNot(first, second)
        self.assertIs(c._built_faces[2], first)

    def test_a_face_beside_the_first_one_is_not_the_same_region(self):
        def rectangle(x):
            m = Face(plane())
            m.polygon((x, 0., 0.), (x + 2., 0., 0.), (x + 2., 1., 0.), (x, 1., 0.))
            return convert(m.model())
        c, first = rectangle(0.)
        _check_same_region(c, first, rectangle(0.)[1])
        for x in (1., 5.):
            with self.subTest(x=x), self.assertRaisesRegex(Exception, 'covers another region'):
                _check_same_region(c, first, rectangle(x)[1])

    def test_a_face_whose_second_build_is_refused_keeps_its_line(self):
        """Two rods in one shell. Sewing closes the upper one with its line, and its new face looks to the wrong side."""
        m = rod_and_ridge()
        rod_and_ridge(base=10., m=m)
        model = m.model(OPEN + [8 + k for k in CLOSED])
        self.assertEqual(self.first_refusal(model)[1].code, 'geometry.shell_open')
        upper, firsts = m.faces[8][0], {}

        def build(c, face, placement, loops=None, real=a.CadQueryConverter._face_of_loops):
            built = real(c, face, placement, loops)
            if loops is None:
                firsts[face.index] = built
                return built
            return c._reverse_face(built) if face.index == upper else built
        with mock.patch.object(a.CadQueryConverter, '_face_of_loops', build):
            c, shape = convert_shell(model)
        # With its line in the face, the upper rod and its ridge are joined there in one solid.
        for volume, expected in zip(self.volumes(shape), (RIDGE, ROD, ROD + RIDGE), strict=True):
            self.assertAlmostEqual(volume, expected, places=6)
        self.assertEqual([row['face'] for row in c.retraced_edge_faces], [m.faces[0][0]])
        refusal, = c.retraced_edge_refusals
        self.assertEqual((refusal['face'], refusal['reason']), (upper, 'the face looks to the other side'))
        self.assertIs(dict(c._built_faces[2])[upper], firsts[upper])

    def test_a_face_of_which_no_point_could_be_compared_is_refused(self):
        c, face = convert(cylinder_patch(spur=False).model())
        with mock.patch('cq_acis._retraced_edges._SAMPLES', 0), self.assertRaisesRegex(Exception, 'no point of the face'):
            _check_same_region(c, face, face)

    def test_an_error_of_the_kernel_leaves_the_first_refusal(self):
        self.assert_first_refusal(['RuntimeError: kernel', 'no face'], patch=second_build(RuntimeError('kernel')))

    def test_running_out_of_memory_is_no_refusal(self):
        model = rod_and_ridge().model(OPEN)
        with second_build(MemoryError()), self.assertRaises(MemoryError):
            a.CadQueryConverter(model, backend='occt').convert()

    def test_the_rings_of_the_source_still_count_the_line(self):
        from cq_acis._nonmanifold_split import coedge_rings
        c, _ = convert_shell(rod_and_ridge().model(OPEN))
        edge, = c.retraced_edge_faces[0]['edges']
        faces = [entity for entity in c.model.entities if isinstance(entity, a.FaceEntity)]
        self.assertEqual(len(coedge_rings(c, faces)[edge]), 4)


def on_line(row, point):
    """Whether a point lies on the line of a ridge or a collar of ``rod_with_lines``, by its numbers."""
    x, y, z = point
    if len(row) == 4:  # a collar, marked by a fourth entry
        height, t0, t1, _ = row
        turn = (math.atan2(y, x) - t0) % (2 * math.pi)
        return (abs(math.hypot(x, y) - RADIUS) < 1e-6 and abs(z - height) < 1e-6
                and min(turn, 2 * math.pi - turn, max(0., turn - (t1 - t0))) < 1e-6)
    angle, low, high = row
    return math.dist((x, y), on_cylinder(angle, 0.)[:2]) < 1e-6 and low - 1e-6 < z < high + 1e-6


def mesh_nodes(shape, deflection=.1):
    """The mesh nodes of every face of ``shape``."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopLoc import TopLoc_Location
    BRepMesh_IncrementalMesh(shape.wrapped, deflection, False, .3, False)
    rows = []
    for face in shape.Faces():
        mesh = BRep_Tool.Triangulation_s(face.wrapped, TopLoc_Location())
        rows.append([mesh.Node(k).Coord() for k in range(1, mesh.NbNodes() + 1)])
    return rows


def internal_edges(shape):
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_INTERNAL
    from OCP.TopExp import TopExp_Explorer
    found, explorer = 0, TopExp_Explorer(shape.wrapped, TopAbs_EDGE)
    while explorer.More():
        found += explorer.Current().Orientation() == TopAbs_INTERNAL
        explorer.Next()
    return found


class KeptLineTests(unittest.TestCase):
    def test_only_a_reduced_loop_names_lines(self):
        self.assertEqual(kept_lines((SimpleNamespace(kept=(1,)),)), ())

    def test_a_seam_meets_a_line_that_ends_on_it(self):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.gp import gp_Pnt
        m = Face(cylinder_surface(RADIUS))
        full_rims(m)
        _, face = convert(m.model())  # Its seam is at the angle 0.
        for angle, meets in ((0., True), (1e-3, False), (3., False)):
            line = BRepBuilderAPI_MakeEdge(gp_Pnt(*on_cylinder(angle, 1.)), gp_Pnt(*on_cylinder(angle, 2.))).Edge()
            self.assertEqual(seam_meets_a_line(face, (line,)), meets)
        self.assertFalse(seam_meets_a_line(face, ()))

    def test_a_seam_that_crosses_holes_keeps_clear_of_a_line(self):
        chart, third = SimpleNamespace(radius=lambda v: 4.), 2 * math.pi / 3
        loops = [dict(vertices=[(0., 0.)])]
        holes = [dict(span=(k * third, k * third + 3.), samples=[(0., 0.)]) for k in range(3)]
        free = _crossing_parameter(loops, holes, chart, 1e-4)
        self.assertIsNotNone(free)
        inside = [(free - .1, free + .1)]
        self.assertGreater(abs(_crossing_parameter(loops, holes, chart, 1e-4, inside) - free), .1)
        self.assertIsNone(_crossing_parameter(loops, holes, chart, 1e-4, [(0., 7.)]))

    def test_a_reversed_face_over_the_start_of_the_chart_keeps_its_side_and_its_line(self):
        """The UV curve of the line has to be in the period of the face."""
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve2d
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.BRepTools import BRepTools
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_INTERNAL, TopAbs_REVERSED
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Pnt
        for turned in (False, True):
            m = Face(cylinder_surface(RADIUS))
            m.boundary((m.arc(0., 5.5, 7.), False), (m.straight(on_cylinder(7., 0.), on_cylinder(7., HEIGHT)), False),
                       (m.arc(HEIGHT, 5.5, 7.), True), (m.straight(on_cylinder(5.5, HEIGHT), on_cylinder(5.5, 0.)), False))
            if turned:
                reversed_loops(m)
            c, face = convert(m.model(reversed_face=turned))
            for angle in (5.8, 6.7):
                line = BRepBuilderAPI_MakeEdge(gp_Pnt(*on_cylinder(angle, 1.)), gp_Pnt(*on_cylinder(angle, 2.))).Edge()
                kept = _with_internal_edges(c, face, (line,))
                self.assertEqual(kept.wrapped.Orientation() == TopAbs_REVERSED, turned)
                self.assertAlmostEqual(kept.Area(), 1.5 * RADIUS * HEIGHT, places=6)
                low, high, *_ = BRepTools.UVBounds_s(face.wrapped)
                explorer = TopExp_Explorer(kept.wrapped, TopAbs_EDGE)
                while explorer.Current().Orientation() != TopAbs_INTERNAL:
                    explorer.Next()
                edge = TopoDS.Edge_s(explorer.Current())
                u = BRepAdaptor_Curve2d(edge, kept.wrapped).Value(BRep_Tool.Range_s(edge)[0]).X()
                self.assertTrue(low < u < high, (low, u, high))


class ContactLineTests(unittest.TestCase):
    """``keep_contact_lines``: the line where another body touches the face stays in it as an internal edge."""

    def converted(self, model, **options):
        c, shape = convert_shell(model, **options)
        self.assertNotIsInstance(shape, Exception, shape)
        self.assertTrue(shape.isValid())
        return c, shape

    def assert_kept(self, model, lines, volumes, rows=(), same_rows=True):
        """One face keeps the edges ``lines``; nothing else differs from the conversion without the option."""
        plain, first = self.converted(model)
        c, shape = self.converted(model, keep_contact_lines=True)
        (row,), (old,) = c.retraced_edge_faces, plain.retraced_edge_faces
        self.assertEqual((row['contact_edges'], row['internal_edges'], c.retraced_edge_refusals), (lines, lines, []))
        self.assertEqual((old['contact_edges'], old['internal_edges'], plain.retraced_edge_refusals), (lines, [], []))
        self.assertEqual((internal_edges(first), internal_edges(shape)), (0, len(lines)))
        for one, two, expected in zip(sorted(s.Volume() for s in first.Solids()), sorted(s.Volume() for s in shape.Solids()),
                                      volumes, strict=True):
            self.assertAlmostEqual(one, expected, places=6)
            self.assertAlmostEqual(two, expected, places=6)
        if same_rows:
            self.assertEqual({name: len(entries) for name, entries in records(c).items()},
                             {name: len(entries) for name, entries in records(plain).items()})
        built, before = (dict(k._built_faces[2])[row['face']] for k in (c, plain))
        self.assertAlmostEqual(built.Area(), before.Area(), delta=1e-9 * before.Area())
        self.assertEqual(built.wrapped.Orientation(), before.wrapped.Orientation())
        # The touched face is the only one the converter names, and the mesh has the same nodes on both sides of a line.
        (number, source), = c.faces_with_contact_lines(shape).items()
        self.assertEqual((source, plain.faces_with_contact_lines(first)), (row['face'], {}))
        self.assertEqual(c.source_faces(shape)[number], source)
        faces = mesh_nodes(shape)
        for line in rows:
            nodes = [{tuple(round(x, 6) + 0. for x in p) for p in face if on_line(line, p)} for face in faces]
            touching = [on for k, on in enumerate(nodes, 1) if len(on) > 1 and k != number]
            self.assertGreater(len(nodes[number - 1]), 1)
            self.assertEqual(len(touching), 2)
            self.assertTrue(all(on == nodes[number - 1] for on in touching), (line, nodes[number - 1], touching))
        return c, shape

    def test_a_line_on_a_plane_is_kept(self):
        model, rings = polyhedron(slab_and_ridge())
        self.assert_kept(model, list(rings), (2., 36.))

    def test_lines_on_two_generators_are_kept(self):
        rows = [(2., 1., 3.), (4., 2., 5.)]
        model, lines = rod_with_lines(rows)
        c, _ = self.assert_kept(model, lines, (RIDGE, 1.5 * RIDGE, ROD), rows)
        # The default seam is at the angle 0, clear of the lines, and stays.
        self.assertTrue(c.periodic_seam_faces[0]['method'].startswith('cylinder chart seam'))

    def test_many_lines_are_kept(self):
        rows = [(.5 + .8 * k, 1., 3.) for k in range(7)]
        model, lines = rod_with_lines(rows)
        self.assert_kept(model, lines, (*[RIDGE] * 7, ROD), rows)

    def test_the_chart_seam_is_moved_off_a_line(self):
        """The angle 0 is where the kernel puts the seam of a cylinder by default."""
        rows = [(0., 1., 3.), (4., 2., 5.)]
        model, lines = rod_with_lines(rows)
        real = a.CadQueryConverter._wire

        def wire(c, loop, *args):  # A row for every wire: the seam starts from new ones, which leave none.
            c.degenerate_edges.append(loop.index)
            return real(c, loop, *args)
        with mock.patch.object(a.CadQueryConverter, '_wire', wire):
            c, shape = self.assert_kept(model, lines, (RIDGE, 1.5 * RIDGE, ROD), rows)
        self.assertEqual(len(c.periodic_seam_faces), 1)

    def test_the_seam_of_a_repaired_face_is_moved_off_a_line(self):
        for angle in (0., 1.):
            with self.subTest(angle=angle):
                rows = [(angle, 1., 3.), (4., 2., 5.)]
                model, lines = rod_with_lines(rows, fit=True)
                c, shape = self.converted(model, keep_contact_lines=True)
                self.assertEqual(c.retraced_edge_faces[0]['internal_edges'], lines, c.retraced_edge_refusals)

    def test_a_line_along_an_arc_is_kept(self):
        rows = [(2., 1., 2.5)]
        model, lines = rod_with_lines(collars=rows)
        self.assert_kept(model, lines, (7.5 * 1.5, ROD), [(*rows[0], 'arc')])

    def test_the_seam_of_a_band_between_two_circles_is_moved_off_an_arc(self):
        rows = [(2., 6., 7.)]
        model, lines = rod_with_lines(collars=rows, halves=False)
        c, shape = self.assert_kept(model, lines, (7.5, ROD), [(*rows[0], 'arc')], same_rows=False)
        self.assertEqual(len(c.periodic_seam_faces), 1)

    def test_the_seam_keeps_clear_of_the_whole_arc(self):
        rows = [(2., 6., 11.)]  # Over the angle 0 and past the middles between the vertices of the rims.
        model, lines = rod_with_lines(collars=rows)
        self.assert_kept(model, lines, (7.5 * 5., ROD), [(*rows[0], 'arc')])

    def assert_built_without(self, model, reason, volumes, contact, **options):
        c, shape = self.converted(model, keep_contact_lines=True, **options)
        self.assertEqual(internal_edges(shape), 0)
        for row in c.retraced_edge_faces:
            self.assertEqual((row['internal_edges'], row['contact_edges']), ([], contact))
        for volume, expected in zip(sorted(s.Volume() for s in shape.Solids()), volumes, strict=True):
            self.assertAlmostEqual(volume, expected, places=6)
        if reason is None:
            self.assertEqual(c.retraced_edge_refusals, [])
        else:
            refusal, = c.retraced_edge_refusals
            self.assertIn('contact line not kept: ', refusal['reason'])
            self.assertIn(reason, refusal['reason'])
        self.assertEqual(c.faces_with_contact_lines(shape), {})
        return c

    def test_lines_that_leave_the_seam_no_place_are_not_kept(self):
        model, lines = rod_with_lines(collars=[(1., 0., 3.5), (3.5, 3., 6.5)])
        self.assert_built_without(model, 'the chart seam meets the line', sorted((7.5 * 3.5, 7.5 * 3.5, ROD)), lines)

    def test_a_spur_is_kept(self):
        """It ends in the vertex of the rim it hangs on, which the seam avoids."""
        rows = [(2., 1., 3.), (0., 0., 2.)]
        model, lines = rod_with_lines(rows[:1], spur=True)
        self.assert_kept(model, sorted(lines), (RIDGE, RIDGE, ROD), rows)

    def test_a_spur_that_ends_beside_the_vertex_of_the_rim_is_not_kept(self):
        """The kernel does not accept an internal edge that touches a boundary wire anywhere but in a common vertex."""
        model, lines = rod_with_lines(spur=True, ridges=[(2., 1., 3.)])
        with mock.patch('cq_acis._retraced_edges._on_boundary_vertices', lambda face, lines: lines):
            self.assert_built_without(model, 'invalid with the line as an internal edge', (RIDGE, RIDGE, ROD), sorted(lines))

    def test_one_line_that_cannot_be_kept_leaves_out_all(self):
        from cq_acis import _retraced_edges
        real, seen = _retraced_edges._attach_uv_curve, []

        def second(c, face, line):
            seen.append(line)
            if len(seen) == 2:
                raise RuntimeError('second line')
            return real(c, face, line)
        model, lines = rod_with_lines([(2., 1., 3.), (4., 1., 3.)])
        with mock.patch('cq_acis._retraced_edges._attach_uv_curve', second):
            self.assert_built_without(model, 'second line', (RIDGE, RIDGE, ROD), sorted(lines))

    def test_a_face_that_does_not_qualify_with_its_line_is_built_without(self):
        model, rings = polyhedron(slab_and_ridge())
        real = 'cq_acis._retraced_edges.'
        for name, patch, reason in (
                ('kernel', mock.patch(real + '_attach_uv_curve', side_effect=RuntimeError('kernel')), 'RuntimeError: kernel'),
                ('off the surface', mock.patch('cq_acis._supported_curves.deviation', return_value=1e-3), 'off the surface'),
                ('no deviation', mock.patch('cq_acis._supported_curves.deviation', return_value=math.nan), 'off the surface'),
                ('area', mock.patch('cq_acis._touching_wires._area', side_effect=[36., 36.1]), 'the area changes'),
                ('seam', mock.patch(real + 'seam_meets_a_line', return_value=True), 'the chart seam meets the line')):
            with self.subTest(name), patch:
                self.assert_built_without(model, reason, (2., 36.), list(rings))

    def test_an_attempt_that_failed_leaves_no_row_behind(self):
        model, lines = rod_with_lines([(2., 1., 3.), (4., 1., 3.)])
        plain, _ = self.converted(model)
        with mock.patch('cq_acis._retraced_edges._with_internal_edges', side_effect=RuntimeError('kernel')):
            c, _ = self.converted(model, keep_contact_lines=True)
        self.assertEqual(len(c.retraced_edge_refusals), 1)
        self.assertEqual({name: len(rows) for name, rows in records(c).items()},
                         {name: len(rows) for name, rows in records(plain).items()})
        self.assertEqual((c.pcurve_count, c.pcurve_max_deviation), (plain.pcurve_count, plain.pcurve_max_deviation))

    def test_running_out_of_memory_is_no_refusal(self):
        model, _ = polyhedron(slab_and_ridge())
        with mock.patch('cq_acis._retraced_edges._with_internal_edges', side_effect=MemoryError()):
            with self.assertRaises(MemoryError):
                a.CadQueryConverter(model, backend='occt', keep_contact_lines=True)._face(model.entities[4], PLACEMENT)

    def test_the_line_of_a_refused_shell_is_kept_too(self):
        for angle in (0., .7):
            with self.subTest(angle=angle):
                model = rod_and_ridge(angle).model(OPEN)
                self.assert_kept(model, convert_shell(model)[0].retraced_edge_faces[0]['edges'], (RIDGE, ROD),
                                 [(angle, 0., 2.)], same_rows=False)

    def test_the_new_face_of_a_refused_shell_is_compared_without_its_lines(self):
        with second_build(lambda c, built: c._reverse_face(built)):
            c, error = convert_shell(rod_and_ridge().model(OPEN), keep_contact_lines=True)
        self.assertEqual(error.code, 'geometry.shell_open')
        self.assertIn('the face looks to the other side', c.retraced_edge_refusals[0]['reason'])

    def test_a_line_of_the_same_body_is_not_kept(self):
        model, rings = polyhedron(slab_and_arch())
        self.assertEqual(len(rings), 1)
        with mock.patch('cq_acis._retraced_edges._with_internal_edges', side_effect=RuntimeError('tried')):
            c = self.assert_built_without(model, None, (36. + 2. * 4.5,), [])
        self.assertEqual(c.retraced_edge_faces[0]['edges'], list(rings))


if __name__ == '__main__':
    unittest.main()
