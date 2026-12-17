"""Planar faces whose boundary reaches the stored plane only within resabs.

The kernel accepts a boundary as planar at the tolerance of its own edges. A
source kernel can keep a vertex off the plane by less than the model
resolution; the face is then built on the stored plane.
"""
from dataclasses import replace
import unittest

import cq_acis as a
from ocp_helpers import author, box_solid, plate_with_hole

BACKENDS = ('occt',)
# The authored models use centimetres with resabs 1e-6: 1e-5 mm.
WITHIN = 4e-7
BEYOND = 1e-4


def lifted(shape, offset):
    """``shape`` as a model whose highest corner sits ``offset`` source units above its planes."""
    model = author(shape)
    entities = list(model.entities)
    corner = max((e for e in entities if isinstance(e, a.PointEntity)),
                 key=lambda p: p.location.x + p.location.y + p.location.z)
    entities[corner.index] = replace(corner, location=a.Vec3(
        corner.location.x, corner.location.y, corner.location.z + offset))
    vertex = next(e for e in entities
                  if isinstance(e, a.VertexEntity) and e.point.index == corner.index)

    def location(reference):
        return entities[entities[reference.index].point.index].location

    # The straight edges at the corner follow it, so every loop stays closed.
    for edge in [e for e in entities if isinstance(e, a.EdgeEntity)]:
        if vertex.index not in (edge.start_vertex.index, edge.end_vertex.index):
            continue
        line = entities[edge.curve.index]
        if not isinstance(line, a.StraightCurveEntity):
            raise AssertionError('the lifted corner must join straight edges')
        start, end = location(edge.start_vertex), location(edge.end_vertex)
        span = edge.end_parameter - edge.start_parameter
        entities[line.index] = replace(line, origin=start, direction=a.Vec3(
            (end.x - start.x) / span, (end.y - start.y) / span, (end.z - start.z) / span))
    return replace(model, entities=tuple(entities))


def convert(model, backend):
    converter = a.CadQueryConverter(model, backend=backend)
    body = next(e for e in model.entities if isinstance(e, a.BodyEntity))
    return converter, converter.convert_body(body)


def top_face(model):
    """The source face on the plane of largest height."""
    planes = {e.index: e for e in model.entities
              if isinstance(e, a.PlaneSurfaceEntity) and abs(e.normal.z) > .5}
    faces = [e for e in model.entities
             if isinstance(e, a.FaceEntity) and e.surface.index in planes]
    return max(faces, key=lambda f: planes[f.surface.index].origin.z)


class PlaneResolutionTests(unittest.TestCase):
    def test_exact_boundary_keeps_the_usual_construction(self):
        for backend in BACKENDS:
            converter, solid = convert(lifted(box_solid(13, 17, 23), 0.), backend)
            self.assertTrue(solid.isValid())
            self.assertEqual(converter.plane_resolution_faces, [])

    def test_boundary_within_resolution_is_built_on_the_stored_plane(self):
        box = box_solid(13, 17, 23)
        model = lifted(box, WITHIN)
        for backend in BACKENDS:
            converter, solid = convert(model, backend)
            self.assertTrue(solid.isValid())
            self.assertEqual(len(solid.Solids()), 1)
            self.assertEqual(len(solid.Faces()), 6)
            self.assertEqual(len(solid.Edges()), 12)
            self.assertEqual(len(solid.Vertices()), 8)
            self.assertAlmostEqual(solid.Volume(), box.Volume(), delta=1e-3)
            # Only the face on the stored plane needed it. The two side faces
            # at the corner follow the lifted vertex in their own planes.
            (entry,) = converter.plane_resolution_faces
            self.assertEqual(entry['face'], top_face(model).index)
            self.assertAlmostEqual(entry['deviation'], WITHIN * 10., delta=1e-9)
            self.assertLessEqual(entry['deviation'], converter.tolerance)

    def test_face_with_a_hole_keeps_both_wires(self):
        plate = plate_with_hole(40, 30, 12, 7)
        model = lifted(plate, WITHIN)
        for backend in BACKENDS:
            converter, solid = convert(model, backend)
            self.assertTrue(solid.isValid())
            self.assertEqual(len(solid.Faces()), len(plate.Faces()))
            self.assertEqual(len(solid.Edges()), len(plate.Edges()))
            self.assertAlmostEqual(solid.Volume(), plate.Volume(), delta=1e-3)
            (entry,) = converter.plane_resolution_faces
            self.assertEqual(entry['face'], top_face(model).index)
            top = max(solid.Faces(), key=lambda f: f.Center().z)
            self.assertEqual(len(top.Wires()), 2)

    def test_boundary_beyond_resolution_is_still_rejected(self):
        model = lifted(box_solid(13, 17, 23), BEYOND)
        for backend in BACKENDS:
            with self.assertRaisesRegex(a.CadQueryConversionError, 'could not build the planar face') as raised:
                convert(model, backend)
            self.assertEqual(raised.exception.code, 'geometry.conversion_failed')


if __name__ == '__main__':
    unittest.main()
