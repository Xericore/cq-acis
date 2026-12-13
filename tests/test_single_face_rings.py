"""A body of one face that closes on itself: a ring bounded by its own seams."""
import math
import unittest
from dataclasses import replace

import cq_acis as a

N, R = a.NULL_REF, a.EntityRef


def raw(index, name):
    return a.RawEntity(index, name, N, None)


def ring(major=5., minor=1., order=('a+', 'b+', 'a-', 'b-'), *, free=False):
    """A torus whose one face has a loop of its two seam circles, each used twice.

    ``a`` is the outer equator and ``b`` the circle of the tube through the
    same vertex. ``order`` gives the coedges of the loop; ``free`` drops the
    partners of ``a``, as a face that is cut open along it would have them.
    """
    entries = [
        a.BodyEntity(raw(0, 'body'), N, R(1), N, N),
        a.LumpEntity(raw(1, 'lump'), N, N, R(2), R(0)),
        a.ShellEntity(raw(2, 'shell'), N, N, N, R(3), N, R(1)),
        a.FaceEntity(raw(3, 'face'), N, N, R(5), R(2), N, R(4), False, False, None),
        a.TorusSurfaceEntity(raw(4, 'torus-surface'), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1), major, minor,
                             a.Vec3(1, 0, 0), False, None, None),
        a.LoopEntity(raw(5, 'loop'), N, N, R(6), R(3)),
        None, None, None, None,
        a.EdgeEntity(raw(10, 'edge'), N, R(14), 0., R(14), 2 * math.pi, R(6), R(11), False, None),
        a.EllipseCurveEntity(raw(11, 'ellipse-curve'), N, a.Vec3(0, 0, 0), a.Vec3(0, 0, 1),
                             a.Vec3(major + minor, 0, 0), 1., None),
        a.EdgeEntity(raw(12, 'edge'), N, R(14), 0., R(14), 2 * math.pi, R(7), R(13), False, None),
        a.EllipseCurveEntity(raw(13, 'ellipse-curve'), N, a.Vec3(major, 0, 0), a.Vec3(0, -1, 0),
                             a.Vec3(minor, 0, 0), 1., None),
        a.VertexEntity(raw(14, 'vertex'), N, R(10), R(15)),
        a.PointEntity(raw(15, 'point'), N, a.Vec3(major + minor, 0, 0)),
    ]
    edge_of = {'a': 10, 'b': 12}
    uses = [(6 + position, name[0], name[1] == '-') for position, name in enumerate(order)]
    for position, (index, name, reverse) in enumerate(uses):
        partner = next(other for other, other_name, _ in uses if other_name == name and other != index)
        entries[index] = a.CoedgeEntity(
            raw(index, 'coedge'), N, R(uses[(position + 1) % 4][0]), R(uses[position - 1][0]),
            N if free and name == 'a' else R(partner), R(edge_of[name]), reverse, R(5), N)
    return a.AcisModel(a.AcisMetadata(units_mm=1., resabs=1e-6), tuple(entries))


class SingleFaceRingTests(unittest.TestCase):
    def test_a_ring_bounded_by_its_own_seams_is_a_solid(self):
        for major, minor in ((5., 1.), (53., 2.)):
            for order in (('a+', 'b+', 'a-', 'b-'), ('a+', 'b-', 'a-', 'b+'), ('b+', 'a+', 'b-', 'a-')):
                model = ring(major, minor, order)
                converter = a.CadQueryConverter(model, backend='occt')
                with self.subTest(major=major, order=order):
                    shape = converter.convert_body(model.entities[0])
                    self.assertTrue(shape.isValid())
                    self.assertEqual((len(shape.Solids()), len(shape.Faces())), (1, 1))
                    self.assertAlmostEqual(shape.Volume(), 2 * math.pi ** 2 * major * minor ** 2,
                                           delta=1e-6 * major * minor ** 2)
                    self.assertEqual(converter.shell_closure_checks[0]['shell'], 2)
                    self.assertEqual(dict(converter.source_faces(shape)), {1: 3})

    def test_a_face_with_a_free_edge_is_not_closed_into_a_solid(self):
        model = ring(free=True)
        with self.assertRaises(a.CadQueryConversionError) as raised:
            a.CadQueryConverter(model, backend='occt').convert_body(model.entities[0])
        self.assertEqual(raised.exception.code, 'geometry.sewing_no_shell')

    def test_the_faces_of_the_ring_are_still_one_face(self):
        model = ring()
        result = a.CadQueryConverter(model, backend='occt').convert_body_faces(model.entities[0])
        self.assertEqual((len(result.faces), len(result.failures)), (1, 0))
        self.assertAlmostEqual(result.shape.Area(), 4 * math.pi ** 2 * 5, delta=1e-6)

    def test_a_torus_without_a_loop_stays_a_solid(self):
        model = ring()
        entries = list(model.entities)
        entries[3] = replace(entries[3], loop=N)
        model = replace(model, entities=tuple(entries[:5]))
        shape = a.CadQueryConverter(model, backend='occt').convert_body(model.entities[0])
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), 2 * math.pi ** 2 * 5, delta=1e-6)


if __name__ == '__main__':
    unittest.main()
