"""Shells with an edge on which four faces meet (synthetic geometry only).

Two bodies that touch along an edge, or one body that touches itself there, can be stored as one shell whose edge has four
coedges. Sewing sees four coincident free edges and joins them two by two by distance alone, so the order of the faces
decides whether it joins two coedges of the same sense. Every model here is a complete ACIS polyhedron with real points,
lines and planes; its coedge rings run counterclockwise around their edge, as a modeler stores them.
"""
import math
import unittest
from contextlib import nullcontext
from itertools import pairwise
from random import Random
from unittest import mock

import cq_acis as a
import test_touching_wires as touching
from test_nonmanifold_split import LUMP, PLACEMENT, explore, face_side_effect, topology_model

N, R = a.NULL_REF, a.EntityRef


def box(low, high):
    (x0, y0, z0), (x1, y1, z1) = low, high
    return prism([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z0, z1)


def prism(outline, z0, z1):
    """The faces of a prism over a counterclockwise outline; each face is a list of loops, seen from outside."""
    low, high = [(x, y, z0) for x, y in outline], [(x, y, z1) for x, y in outline]
    ring = list(range(len(outline)))
    return [[low[::-1]], [high]] + [[[low[i], low[j], high[j], high[i]]] for i, j in zip(ring, ring[1:] + ring[:1])]


def two_boxes():
    """Two boxes that touch along one edge."""
    return box((-1, -1, 0), (0, 0, 2)) + box((0, 0, 0), (3, 1, 2))


def box_over_a_notch():
    """A box over the notch of an L-shaped plate: they touch along two edges that share a corner."""
    return box((0, 0, 0), (1, 1, 1)) + prism([(-1, -1), (1, -1), (1, 0), (0, 0), (0, 1), (-1, 1)], -1, 0)


def two_towers():
    """One body: two towers on a common base that touch along one edge above it."""
    base, leg = box((-3, -3, -2), (3, 3, -1)), box((-.75, -.75, -1), (-.25, -.25, 0))
    short, tall = box((-1, -1, 0), (0, 0, 2)), box((0, 0, -1), (1, 1, 3))
    corner, contact = [(0, 0, -1), (0, 0, 3)], [(0, 0, 0), (0, 0, 2)]
    split = []  # the edge of the tall tower has a vertex at both ends of the contact
    for (loop,) in tall[1:]:
        at = next((k for k, pair in enumerate(pairwise(loop + loop[:1])) if set(pair) == set(corner)), None)
        middle = contact if at is None or loop[at] == corner[0] else contact[::-1]
        split.append([loop if at is None else loop[:at + 1] + middle + loop[at + 1:]])
    # The lower loop of a prism, seen from below, is the hole that it leaves in the face it stands on.
    return [base[0], base[1] + tall[0] + leg[0], *base[2:], *leg[2:], short[0] + leg[1], *short[1:], *split]


def towers_and_a_box():
    """The two towers, and a box that touches the short one along another edge."""
    return two_towers() + box((-2, 0, 0), (-1, 1, 2))


def boxes_and_one_apart():
    return two_boxes() + box((8, 0, 0), (9, 1, 1))


# The faces that are joined: around the material for one body, around the void to keep several in one shell.
AROUND = {two_boxes: 'void', box_over_a_notch: 'void', two_towers: 'material', towers_and_a_box: 'void'}
# Orders of the faces for which sewing joins the right faces, and for which it does not.
RIGHT = {two_boxes: 0, box_over_a_notch: 0, two_towers: 0, towers_and_a_box: 0}
WRONG = {two_boxes: (2, 4), box_over_a_notch: (1, 2, 7), two_towers: (1,), towers_and_a_box: (2, 6, 20, 24),
         boxes_and_one_apart: (3, 10)}
VOLUMES = {two_boxes: [2., 6.], box_over_a_notch: [1., 3.], two_towers: [42.25], towers_and_a_box: [2., 42.25]}


def subtract(p, q):
    return tuple(x - y for x, y in zip(p, q))


def cross(p, q):
    return p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]


def dot(p, q):
    return sum(x * y for x, y in zip(p, q))


def unit(p):
    return tuple(x / math.hypot(*p) for x in p)


def mirrored(faces):
    return [[[(-x, y, z) for x, y, z in reversed(loop)] for loop in face] for face in faces]


def polyhedron(faces, *, reversed_faces=False, turned_edges=False, transform=None, ring_order=None):
    """(model, {edge index: face indices of its ring}): body, lump and shell, then the faces from index 3 on.

    ``reversed_faces``: every plane looks into the material and its face is reversed. ``turned_edges``: every edge runs the
    other way. ``ring_order(ring)`` changes the order of the partners of a ring of four.
    """
    entities = [None] * (3 + len(faces))

    def add(make):
        entities.append(None)
        entities[-1] = make(len(entities) - 1)
        return len(entities) - 1

    def raw(index, name):
        return a.RawEntity(index, name, N, None)
    vertices, edges, uses = {}, {}, {}
    for face in faces:
        for loop in face:
            for p in loop:
                if p not in vertices:
                    point = add(lambda i, p=p: a.PointEntity(raw(i, 'point'), N, a.Vec3(*p)))
                    vertices[p] = add(lambda i, at=point: a.VertexEntity(raw(i, 'vertex'), N, N, R(at)))
    # The area vector of the outer loop, which may have straight and inner corners.
    normals = [unit([sum(terms) for terms in zip(*map(cross, face[0], face[0][1:] + face[0][:1]))]) for face in faces]
    for number, face in enumerate(faces):
        side = tuple(-x for x in normals[number]) if reversed_faces else normals[number]
        along = unit(subtract(face[0][1], face[0][0]))
        surface = add(lambda i: a.PlaneSurfaceEntity(raw(i, 'plane-surface'), N, a.Vec3(*face[0][0]), a.Vec3(*side),
                                                     a.Vec3(*along), False, None, None))
        loops = [add(lambda i: None) for _ in face]
        for k, loop in enumerate(face):
            coedges = [add(lambda i: None) for _ in loop]
            following = R(loops[k + 1]) if k + 1 < len(loops) else N
            entities[loops[k]] = a.LoopEntity(raw(loops[k], 'loop'), N, following, R(coedges[0]), R(3 + number))
            for j, (index, p, q) in enumerate(zip(coedges, loop, loop[1:] + loop[:1])):
                start, end = sorted((p, q), reverse=turned_edges)
                if (start, end) not in edges:
                    direction, length = unit(subtract(end, start)), math.dist(start, end)
                    curve = add(lambda i, s=start, d=direction: a.StraightCurveEntity(
                        raw(i, 'straight-curve'), N, a.Vec3(*s), a.Vec3(*d), None))
                    edges[start, end] = add(lambda i, c=curve, s=start, e=end, t=length: a.EdgeEntity(
                        raw(i, 'edge'), N, R(vertices[s]), 0., R(vertices[e]), t, N, R(c), False, None))
                entities[index] = [R(coedges[(j + 1) % len(coedges)]), R(coedges[j - 1]), p != start, R(loops[k])]
                # The direction from the edge into its face, for the order of the ring.
                uses.setdefault((start, end), []).append((index, number, cross(normals[number], subtract(q, p))))
        entities[3 + number] = a.FaceEntity(
            raw(3 + number, 'face'), N, R(4 + number) if number + 1 < len(faces) else N, R(loops[0]), R(2), N, R(surface),
            reversed_faces, False, None)
    rings = {}
    for (start, end), ring in uses.items():
        x = unit(ring[0][2])
        y = cross(unit(subtract(end, start)), x)
        ring.sort(key=lambda use: math.atan2(dot(use[2], y), dot(use[2], x)) % (2 * math.pi - 1e-9))
        if len(ring) == 4:
            rings[edges[start, end]] = [3 + number for _, number, _ in ring]
            ring = ring_order(ring) if ring_order else ring
        for (index, *_), (partner, *_) in zip(ring, ring[1:] + ring[:1]):
            following, previous, reverse, loop = entities[index]
            entities[index] = a.CoedgeEntity(raw(index, 'coedge'), N, following, previous, R(partner),
                                             R(edges[start, end]), reverse, loop, N)
    placed = add(lambda i: a.TransformEntity(raw(i, 'transform'), *transform)) if transform else None
    entities[0] = a.BodyEntity(raw(0, 'body'), N, R(1), N, R(placed) if placed else N)
    entities[1] = a.LumpEntity(raw(1, 'lump'), N, N, R(2), R(0))
    entities[2] = a.ShellEntity(raw(2, 'shell'), N, N, N, R(3), N, R(1))
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entities)), rings


def orders(faces, count=25):
    """The faces in ``count`` different orders; sewing depends on them."""
    for seed in range(count):
        shuffled = list(faces)
        Random(seed).shuffle(shuffled)
        yield seed, shuffled


def convert(model):
    converter = a.CadQueryConverter(model, backend='occt')
    try:
        return converter, converter.convert_body(model.entities[0])
    except a.CadQueryConversionError as error:
        return converter, error


def without_pairs():
    """The converter as it is without the second sewing."""
    return mock.patch('cq_acis._paired_rings.same_sense_joins', lambda *arguments: [])


def edge_owners(shape):
    """The faces of every edge of a shape: [(face number, edge orientation in the solid), ...] per edge."""
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
    from OCP.TopExp import TopExp, TopExp_Explorer
    from OCP.TopTools import TopTools_IndexedMapOfShape
    faces, edges, owners = TopTools_IndexedMapOfShape(), TopTools_IndexedMapOfShape(), {}
    TopExp.MapShapes_s(shape.wrapped, TopAbs_FACE, faces)
    for k in range(1, faces.Extent() + 1):
        explorer = TopExp_Explorer(faces.FindKey(k), TopAbs_EDGE)
        while explorer.More():
            owners.setdefault(edges.Add(explorer.Current()), []).append((k, explorer.Current().Orientation()))
            explorer.Next()
    return list(owners.values())


def parts(shape, rings, sources):
    """Volumes of the bodies of a solid: its faces joined by the edges that no four faces share, the flux through each.

    Taken from the faces as they are oriented in the solid, so a body that sewing turned inside out counts negative.
    """
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS
    from ocp_helpers import face_normal_at
    contact = [set(ring) for ring in rings.values()]
    faces = explore(shape.wrapped, TopAbs_FACE)
    root = list(range(len(faces) + 1))

    def find(k):
        while root[k] != k:
            k = root[k]
        return k
    for owners in edge_owners(shape):
        one, two = (k for k, _ in owners)
        if not any({sources[one], sources[two]} <= ring for ring in contact):
            root[find(one)] = find(two)
    volume = {}
    for k, face in enumerate(faces, start=1):
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, properties)
        normal, point = face_normal_at(TopoDS.Face_s(face))
        volume[find(k)] = volume.get(find(k), 0.) + properties.Mass() * dot(normal, point) / 3
    return sorted(round(v, 6) for v in volume.values())


class PairedRingTests(unittest.TestCase):
    def assert_bodies(self, build, converter, shape, rings):
        """Every body the right way round, every edge used once in each direction, all faces named."""
        self.assertNotIsInstance(shape, Exception, shape)
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), sum(VOLUMES[build]), places=6)
        for owners in edge_owners(shape):
            self.assertEqual(len({sense for _, sense in owners}), 2)
        sources, count = converter.source_faces(shape), len(build())
        self.assertEqual(sorted(sources.values()), list(range(3, 3 + count)))
        self.assertEqual(parts(shape, rings, sources), VOLUMES[build])
        # Only the entries of the shell that was kept. Bodies that sewing kept apart are solids of their own.
        self.assertEqual((len(converter.shell_closure_checks), len(converter._sewn_faces)), (len(shape.Solids()), count))

    def assert_recovered(self, build, converter, shape, rings, around):
        self.assert_bodies(build, converter, shape, rings)
        self.assertEqual((len(shape.Solids()), converter.paired_ring_refusals), (1, []))
        record, = converter.paired_ring_shells
        self.assertEqual((record['shell'], record['around'], len(record['pairs'])), (2, around, 2 * len(rings)))
        self.assertTrue(record['edges'] and set(record['edges']) <= set(rings), record)
        for ring, pairs in zip((rings[edge] for edge in sorted(rings)), zip(*[iter(record['pairs'])] * 2)):
            # Neighbours around the edge, and every face of the ring once.
            self.assertEqual(sorted(sum(pairs, ())), sorted(ring))
            self.assertTrue(all((ring.index(one) - ring.index(two)) % 2 for one, two in pairs))

    def recovered(self, build, count=25, **options):
        """The orders of the faces that are sewn again; every order has to give the bodies."""
        found = []
        for seed, faces in orders(build(), count):
            with self.subTest(build=build.__name__, seed=seed, **options):
                model, rings = polyhedron(faces, **options)
                converter, shape = convert(model)
                if converter.paired_ring_shells:
                    found.append(seed)
                    self.assert_recovered(build, converter, shape, rings, AROUND[build])
                else:
                    self.assert_bodies(build, converter, shape, rings)
        return found

    def test_sewing_alone_gives_a_wrong_solid(self):
        """The defect itself: a refused shell, or a valid solid with a body turned inside out."""
        for build, volumes in VOLUMES.items():
            outcomes = set()
            for _, faces in orders(build()):
                with without_pairs():
                    _, shape = convert(polyhedron(faces)[0])
                if isinstance(shape, Exception):
                    self.assertEqual(shape.code, 'geometry.shell_orientation')
                    outcomes.add('refused')
                else:
                    self.assertTrue(shape.isValid())
                    outcomes.add(round(shape.Volume(), 6))
            with self.subTest(build=build.__name__):
                self.assertIn(sum(volumes), outcomes)
                expected = {'refused'} if len(volumes) == 1 else {volumes[1] - volumes[0], volumes[0] - volumes[1]}
                self.assertLessEqual(expected, outcomes)

    def test_every_order_of_the_faces_gives_the_bodies(self):
        for build in VOLUMES:
            found = self.recovered(build)
            with self.subTest(build=build.__name__):
                self.assertTrue(0 < len(found) < 25, found)  # and a shell with the right faces joined is left alone

    def test_the_senses_of_faces_and_edges_do_not_matter(self):
        for build in VOLUMES:
            for options in ({'reversed_faces': True}, {'turned_edges': True}):
                self.assertTrue(self.recovered(build, 10, **options))

    def test_mirrored_bodies(self):
        """Mirrored in the source, and by the placement of the body."""
        reflection = (-1., 0., 0., 0., 1., 0., 0., 0., 1., 5., 0., 0.), 1., False, True, False
        for build in VOLUMES:
            found = 0
            for seed, faces in orders(build(), 8):
                for name, model, rings in (('source', *polyhedron(mirrored(faces))),
                                           ('placement', *polyhedron(faces, transform=reflection))):
                    with self.subTest(build=build.__name__, seed=seed, mirrored=name):
                        converter, shape = convert(model)
                        self.assert_bodies(build, converter, shape, rings)
                        found += len(converter.paired_ring_shells)
            with self.subTest(build=build.__name__):
                self.assertGreater(found, 0)

    def test_a_shell_with_the_right_faces_joined_is_sewn_once(self):
        for build, seed in RIGHT.items():
            model, _ = polyhedron(dict(orders(build()))[seed])
            with self.subTest(build=build.__name__), mock.patch('cq_acis._paired_rings._sew_pairs') as again:
                converter, _ = convert(model)
                self.assertEqual((again.call_count, converter.paired_ring_shells, converter.paired_ring_refusals),
                                 (0, [], []))

    def refused(self, build, reason, patch=None, **options):
        """A refused second sewing leaves the converter and its result as without one, apart from the recorded reason."""
        for seed in WRONG[build]:
            model, rings = polyhedron(dict(orders(build()))[seed], **options)
            earlier = {'_sewn_faces': (99, object()), 'shell_closure_checks': {'shell': 99},
                       'paired_ring_refusals': {'shell': 99}, 'paired_ring_shells': {'shell': 99}}
            results = []
            for change in (without_pairs(), patch or nullcontext()):
                converter, sewn, sew = a.CadQueryConverter(model, backend='occt'), [], a.CadQueryConverter._sew

                def spy(self, built, tolerance=None):
                    result = sew(self, built, tolerance)
                    sewn.append(self._sewn_faces[-len(built):])
                    return result
                for name, record in earlier.items():
                    getattr(converter, name).append(record)
                with change, mock.patch.object(a.CadQueryConverter, '_sew', spy):
                    try:
                        shape = converter._shell(model.entities[2], converter._body_placement(model.entities[0]))
                        outcome = [round(component.Area(), 6) for component in shape]
                    except a.CadQueryConversionError as error:
                        outcome = (error.code, str(error))
                kept = converter._sewn_faces[1:]
                self.assertEqual([(k, id(face)) for k, face in kept], [(k, id(face)) for k, face in sewn[0]])
                for name, record in earlier.items():
                    self.assertIs(getattr(converter, name)[0], record)
                self.assertEqual(len(converter.paired_ring_shells), 1)
                results.append((outcome, len(converter.shell_closure_checks), len(converter.nonmanifold_split_refusals)))
                refusals = converter.paired_ring_refusals[1:]
            with self.subTest(build=build.__name__, seed=seed, reason=reason):
                self.assertEqual(results[0], results[1])
                (refusal,) = refusals
                self.assertEqual(refusal['shell'], 2)
                self.assertTrue(refusal['edges'] and set(refusal['edges']) <= set(rings))
                self.assertRegex(refusal['reason'], reason)

    def test_partners_that_are_no_alternating_ring_are_refused(self):
        def crossed(ring):
            return [ring[0], ring[2], ring[1], ring[3]]
        for build in VOLUMES:
            self.refused(build, r'^edge \$\d+: the partners are no ring of alternating senses$', ring_order=crossed)

    def test_partners_that_leave_the_ring_are_refused(self):
        from cq_acis import _paired_rings
        read = _paired_rings._partners

        def two_by_two(partner):
            """Every ring of four falls apart into two rings of two."""
            paired = dict(partner)
            for coedge in partner:
                around = [coedge]
                while len(around) < 4:
                    around.append(partner[around[-1]])
                if min(around) == coedge:
                    paired.update({around[1]: around[0], around[3]: around[2]})
            return paired

        def one_leaves(partner, position):
            """One link of every ring of four leads to another edge."""
            rings = {tuple(sorted({k, partner[k], partner[partner[k]], partner[partner[partner[k]]]})) for k in partner}
            return {**partner, **{ring[position]: -5 for ring in rings if len(ring) == 4}}
        cases = {'itself': lambda partner: {coedge: coedge for coedge in partner}, 'pairs': two_by_two}
        cases.update({f'link {k}': lambda partner, k=k: one_leaves(partner, k) for k in range(4)})
        for name, links in cases.items():
            with self.subTest(partner=name):
                self.refused(two_boxes, 'no ring of alternating senses', mock.patch(
                    'cq_acis._paired_rings._partners', lambda *arguments, links=links: links(read(*arguments))))

    def test_bodies_that_no_edge_connects_are_refused(self):
        self.refused(boxes_and_one_apart, '^the source pairs do not leave one shell$')

    def test_an_edge_with_another_number_of_coedges_is_refused(self):
        """A third box on an edge of the second one makes a ring of six."""
        from cq_acis import _paired_rings
        for ring in ([(1, 3, False), (2, 4, True), (5, 3, True), (6, 5, False)],  # one face twice
                     [(n, n + 3, bool(n % 2)) for n in range(6)],
                     [(n, n % 4 + 3, bool(n % 2)) for n in range(6)]):  # six coedges on four faces
            rings = {7: [(n, n + 3, bool(n % 2)) for n in range(4)], 8: ring}
            with self.subTest(ring=len(ring)), self.assertRaisesRegex(_paired_rings._Refused, 'more than two coedges'):
                _paired_rings.source_pairs(None, [], rings)

    def test_a_pair_that_does_not_hold_is_refused(self):
        same = 'cq_acis._paired_rings._sew_pairs'
        for build in VOLUMES:
            # Without the pairs the second sewing repeats the first one.
            self.refused(build, '^two coedges of the same sense are joined again$',
                         mock.patch(same, lambda converter, built, pairs: built))

    def test_other_pairs_than_the_source_ones_are_refused(self):
        from cq_acis import _paired_rings
        sew = _paired_rings._sew_pairs

        def other(converter, built, pairs):
            (a1, b1), (a2, b2) = pairs
            return sew(converter, built, [(a1, b2), (a2, b1)])
        self.refused(two_towers, '^a source pair is not joined$',
                     mock.patch('cq_acis._paired_rings._sew_pairs', other))

    def test_pairs_that_leave_two_shells_are_refused(self):
        self.refused(two_boxes, '^the pairs give 2 shells$',
                     mock.patch('cq_acis._paired_rings._connected', lambda *arguments: True))

    def test_a_kernel_error_leaves_the_first_shell(self):
        for build in VOLUMES:
            self.refused(build, '^RuntimeError: Standard_Failure$',
                         mock.patch('cq_acis._paired_rings._sew_pairs', side_effect=RuntimeError('Standard_Failure')))


def block_with_a_neighbour(seed):
    """(loops, faces) of a block whose pit touches an edge of its top, and a box that touches the block along an edge."""
    h, z = touching.HALF, touching.HEIGHT
    names = ['front', 'box left', 'box back', 'right', 'top', 'bottom', 'back', 'left', 'cone', 'box front', 'box right',
             'box top', 'box bottom']
    order = list(range(len(names)))
    Random(seed).shuffle(order)
    # The model links the partners by the index of their faces: here in the order around the edge.
    order[:4] = sorted(order[:4])
    index = {name: 3 + k for name, k in zip(names, order)}
    old = {touching.TOP: 'top', touching.BOTTOM: 'bottom', touching.FRONT: 'front', touching.RIGHT: 'right',
           touching.BACK: 'back', touching.LEFT: 'left', touching.CONE: 'cone'}
    loops = {index[name]: touching.LOOPS[k] for k, name in old.items()}
    faces = {index[name]: face for (k, name), face in zip(old.items(), map(touching.refused_block().get, old))}
    bottom, top, front, right, back, left = box((h, -1, 0), (h + 2, 0, z))
    parts = {'box bottom': bottom, 'box top': top, 'box front': front, 'box right': right, 'box back': back,
             'box left': left}
    known = {((h, 0, 0), (h, 0, z)): 'v1'}  # the edge of the block that the box touches
    for name, (loop,) in parts.items():
        uses = []
        for p, q in pairwise(loop + loop[:1]):
            start, end = sorted((p, q))
            uses.append((known.setdefault((start, end), f'n{len(known)}'), p != start))
        loops[index[name]] = [uses]
        normal = unit(cross(subtract(loop[1], loop[0]), subtract(loop[2], loop[1])))
        faces[index[name]] = touching.polygon(loop[0], normal, *loop)
    return loops, faces


class TouchingWireTests(unittest.TestCase):
    """A shell that is refused for a hole at the boundary of its face, and that has a four-coedge edge as well."""

    def convert(self, seed, crossed=False):
        loops, faces = block_with_a_neighbour(seed)
        if crossed:  # a third defect, which stays
            bottom = next(k for k, loop in loops.items() if loop is touching.LOOPS[touching.BOTTOM])
            faces[bottom] = touching.crossed_bottom()
        model, _ = topology_model(loops)
        converter = a.CadQueryConverter(model, backend='occt')
        with mock.patch.object(converter, '_face', side_effect=face_side_effect(converter, faces)):
            try:
                return converter, converter._lump(model.entities[LUMP], PLACEMENT)
            except a.CadQueryConversionError as error:
                return converter, error

    def test_both_defects_in_one_shell(self):
        volume, both = touching.VOLUME + 2 * touching.HEIGHT, 0
        for seed in range(8, 12):  # sewing joins the wrong faces for seed 10
            with self.subTest(seed=seed):
                with without_pairs():
                    _, before = self.convert(seed)
                converter, solid = self.convert(seed)
                self.assertNotIsInstance(solid, Exception, solid)
                self.assertTrue(solid.isValid())
                self.assertAlmostEqual(solid.Volume(), volume, places=6)
                self.assertEqual(len(converter.touching_wire_faces), 1)
                # The refusal of the first attempt is dropped with the rest of its entries.
                self.assertEqual((converter.paired_ring_refusals, len(converter._sewn_faces)), ([], 13))
                self.assertEqual(sorted(converter.source_faces(solid).values()), list(range(3, 16)))
                if converter.paired_ring_shells:
                    both += 1
                    self.assertTrue(isinstance(before, Exception) or abs(before.Volume() - volume) > 1)
                else:
                    self.assertAlmostEqual(before.Volume(), volume, places=6)
        self.assertTrue(0 < both < 4, both)

    def test_a_second_refusal_reports_the_first(self):
        unpaired = 0
        for seed in range(8, 12):
            with self.subTest(seed=seed):
                converter, error = self.convert(seed, crossed=True)
                self.assertEqual((error.code, str(error)), ('geometry.conversion_failed', 'shell $2: shell is invalid'))
                self.assertEqual(str(error.__cause__), 'shell $2: shell is invalid')
                self.assertEqual((converter.paired_ring_shells, converter.touching_wire_faces), ([], []))
                self.assertEqual((len(converter._sewn_faces), converter.shell_closure_checks), (13, []))
                reasons = [refusal['reason'] for refusal in converter.paired_ring_refusals]
                self.assertLessEqual(len(reasons), 1)
                if reasons:
                    unpaired += 1
                    self.assertEqual(reasons, ['CadQueryConversionError: shell $2: shell is invalid'])
        self.assertGreater(unpaired, 0)


if __name__ == '__main__':
    unittest.main()
