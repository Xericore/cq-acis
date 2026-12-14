"""Edges that end within the model resolution of a tolerant vertex still join.

The curve of an edge at a tolerant vertex ends where the source kernel left
it, which can be off the saved vertex by less than the model resolution and by
more than the distance at which OCCT takes two points for one. The edges that
meet there would not join into a wire, so their ends are put on the vertex.
"""
from dataclasses import replace
import math
import unittest
from unittest import mock

import cadquery as cq
import cq_acis as a
import cq_acis.cadquery as module
from test_m4_topology import raw

N = a.NULL_REF
# The authored models use centimetres with resabs 1e-6: 1e-5 mm.
WITHIN = 4e-7
BEYOND = 4e-4
SIZE = (4.0, 3.0, 2.0)


def beside(offset):
    """A box whose top corner is a tolerant vertex and whose upright edge there runs ``offset`` beside it.

    The edge keeps its own line, moved by ``offset`` source units along X: it
    leaves both of its vertices and the plane of one of its two faces.
    """
    model = a.from_cadquery(cq.Workplane("XY").box(*SIZE)).model.to_model()
    entities = list(model.entities)
    corner = max((e for e in entities if isinstance(e, a.PointEntity)),
                 key=lambda p: p.location.x + p.location.y + p.location.z)
    vertex = next(e for e in entities
                  if isinstance(e, a.VertexEntity) and e.point.index == corner.index)
    entities[vertex.index] = raw(vertex.index, "tvertex-vertex",
                                 (N, vertex.edge, 1, vertex.point, -1., 2e-6, 2e-6, 0))
    upright = next(e for e in entities if isinstance(e, a.EdgeEntity)
                   and vertex.index in (e.start_vertex.index, e.end_vertex.index)
                   and abs(entities[e.curve.index].direction.normalized().z) > .5)
    line = entities[upright.curve.index]
    entities[line.index] = replace(line, origin=line.origin + a.Vec3(offset, 0, 0))
    return replace(model, entities=tuple(entities)), corner.location


def convert(model):
    converter = a.CadQueryConverter(model, backend="occt")
    body = next(e for e in model.entities if isinstance(e, a.BodyEntity))
    return converter, converter.convert_body(body)


class TolerantVertexWithinResolutionTests(unittest.TestCase):
    def test_edges_meet_at_the_vertex_and_the_body_closes(self):
        model, corner = beside(WITHIN)
        converter, shape = convert(model)
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), SIZE[0] * SIZE[1] * SIZE[2], places=4)
        self.assertEqual(len(shape.Faces()), 6)
        # The corner is one vertex, on the saved point, with the model resolution.
        millimetres = model.metadata.units_mm
        target = (corner.x * millimetres, corner.y * millimetres, corner.z * millimetres)
        near = [v for v in shape.Vertices() if math.dist(v.Center().toTuple(), target) < 1e-3]
        self.assertEqual(len(near), 1)
        self.assertLess(math.dist(near[0].Center().toTuple(), target), 1e-9)
        from OCP.BRep import BRep_Tool
        self.assertLessEqual(BRep_Tool.Tolerance_s(near[0].wrapped), converter.tolerance * (1 + 1e-9))
        self.assertGreaterEqual(BRep_Tool.Tolerance_s(near[0].wrapped), WITHIN * millimetres)
        # The face whose plane the edge leaves is built on that plane, and
        # the edge takes the model resolution there.
        self.assertTrue(converter.plane_resolution_faces)
        self.assertLessEqual(max(item["deviation"] for item in converter.plane_resolution_faces),
                             converter.tolerance)

    def test_an_edge_on_its_vertices_is_left_as_it_is(self):
        model, _ = beside(0.0)
        converter, shape = convert(model)
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), SIZE[0] * SIZE[1] * SIZE[2], places=9)
        self.assertEqual(converter.plane_resolution_faces, [])

    def test_without_the_placement_the_wire_stays_open(self):
        model, _ = beside(WITHIN)
        with mock.patch.object(module, "_VERTEX_PRECISION", float("inf")):
            with self.assertRaises(a.CadQueryConversionError):
                convert(model)

    def test_an_edge_beyond_the_resolution_is_still_turned_down(self):
        model, _ = beside(BEYOND)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            convert(model)
        self.assertEqual(caught.exception.code, "geometry.tolerant_endpoint_mismatch")


if __name__ == "__main__":
    unittest.main()
