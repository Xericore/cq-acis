"""ACIS data of drawing entities: the save versions between 20800 and 21800,
and bodies that are not solids.

AutoCAD stores the data of a 3DSOLID, REGION or surface entity as binary in a
DWG file and as text in a DXF file, in the save version of the drawing format:
21200 for the 2007 format and 21500 for the 2010 format. The fixtures are the
data of two entities of a public sample drawing; see tests/fixtures/README.md.
"""

from __future__ import annotations

import dataclasses
import importlib.util
from pathlib import Path
import re
import unittest

from cq_acis import (
    BodyFaces,
    CadQueryConversionError,
    CadQueryConverter,
    CoedgeEntity,
    EntityDecodeError,
    FaceEntity,
    NULL_REF,
    AcisModel,
    NativeModel,
    PointEntity,
    RawEntity,
    VertexEntity,
    convert_model,
    parse_sab_model,
    parse_sat_model,
)

FIXTURES = Path(__file__).resolve().parent / "fixtures"
OCP_AVAILABLE = importlib.util.find_spec("OCP") is not None
CADQUERY_AVAILABLE = importlib.util.find_spec("cadquery") is not None
BACKENDS = ("occt",) + (("cadquery",) if CADQUERY_AVAILABLE else ())

# The solid is a cube with an edge of 5 drawing units of one inch.
EDGE_MM = 5 * 25.4


def typed(model, kind):
    return [entity for entity in model.entities if isinstance(entity, kind)]


def unsupported_layouts(model):
    return {
        model.entities[diagnostic.entity_index].type_name
        for diagnostic in model.diagnostics
        if diagnostic.code == "sab.entity_schema_unsupported"
    }


def relabelled(data: bytes, save_version: int) -> bytes:
    return data[:15] + save_version.to_bytes(4, "little") + data[19:]


class TestDrawingBinaryVersions(unittest.TestCase):
    def test_21200_and_21500_records_are_decoded(self) -> None:
        for version in (21200, 21500):
            with self.subTest(version=version):
                path = FIXTURES / f"acadsharp_cube_{version}.sab"
                data = path.read_bytes()
                model = parse_sab_model(data, source_id=path.name)
                self.assertEqual(model.metadata.save_version, version)
                self.assertEqual(model.metadata.units_mm, 25.4)
                self.assertEqual(len(model.bodies()), 1)
                self.assertEqual(unsupported_layouts(model), set())
                self.assertEqual(
                    (len(typed(model, FaceEntity)), len(typed(model, CoedgeEntity)),
                     len(typed(model, VertexEntity)), len(typed(model, PointEntity))),
                    (6, 24, 8, 8),
                )
                for coedge in typed(model, CoedgeEntity):
                    self.assertTrue(coedge.pcurve.is_null)
                    self.assertEqual(model.resolve(coedge.partner_coedge).edge, coedge.edge)
                for vertex in typed(model, VertexEntity):
                    self.assertIsInstance(model.resolve(vertex.point), PointEntity)
                for entity in model.entities:
                    raw = entity if isinstance(entity, RawEntity) else entity.raw
                    self.assertEqual(
                        raw.raw_data, data[raw.source.start_offset:raw.source.end_offset])

    def test_vertex_and_coedge_fields_follow_the_save_version(self) -> None:
        # A vertex has a flag in front of its point from 21200 on, and a coedge
        # a selector in front of its pcurve from 21800 on. Data of one version
        # read as another shows which records differ.
        data = (FIXTURES / "acadsharp_cube_21200.sab").read_bytes()
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(data, 21500))), set())
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(data, 20800))), {"vertex"})
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(data, 21800))), {"coedge"})
        older = (FIXTURES / "mitred_cylinder_20800.sab").read_bytes()
        self.assertEqual(unsupported_layouts(parse_sab_model(older)), set())
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(older, 21200))), {"vertex"})
        self.assertEqual(
            unsupported_layouts(parse_sab_model(relabelled(older, 21800))), {"coedge", "vertex"})

    def test_versions_between_the_observed_ones_are_read_and_marked(self) -> None:
        # A save version of the band that was not read from a file before is
        # read with the layouts of its neighbours, and the model says so.
        data = (FIXTURES / "acadsharp_cube_21200.sab").read_bytes()
        codes = lambda model: [d.code for d in model.diagnostics]
        self.assertNotIn("version.unverified", codes(parse_sab_model(data)))
        for version in (21300, 21700):
            with self.subTest(version=version):
                model = parse_sab_model(relabelled(data, version))
                self.assertEqual(codes(model).count("version.unverified"), 1)
                self.assertEqual(codes(model)[0], "version.unverified")
                self.assertIn(str(version), model.diagnostics[0].message)
                self.assertEqual(unsupported_layouts(model), set())
                self.assertEqual(model.metadata.save_version, version)
                self.assertEqual(len(model.bodies()), 1)
                self.assertEqual(len(typed(model, VertexEntity)), 8)
        # The layout gates still apply inside the band.
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(data, 20900))), {"vertex"})
        self.assertEqual(unsupported_layouts(parse_sab_model(relabelled(data, 21900))), {"coedge"})
        # Numbers outside the bands of the container are refused.
        for version in (20700, 22000, 1100):
            with self.subTest(version=version):
                with self.assertRaisesRegex(ValueError, f"unsupported SAB save version {version}"):
                    parse_sab_model(relabelled(data, version))

    def test_text_between_the_observed_versions_is_read_and_marked(self) -> None:
        text = (FIXTURES / "acadsharp_cube_21200.sat").read_text("ascii")
        for version in (21300, 21700):
            with self.subTest(version=version):
                model = parse_sat_model(text.replace("21200", str(version), 1))
                self.assertEqual([d.code for d in model.diagnostics], ["version.unverified"])
                self.assertIn(str(version), model.diagnostics[0].message)
                self.assertEqual(len(typed(model, VertexEntity)), 8)
                self.assertEqual(model.as_acis_model().diagnostics, model.diagnostics)
        for version in (20700, 10000, 104):
            with self.subTest(version=version):
                with self.assertRaisesRegex(ValueError, f"unsupported SAT save version {version}"):
                    parse_sat_model(text.replace("21200", str(version), 1))

    def test_text_of_the_same_versions_is_decoded(self) -> None:
        for version in (21200, 21500):
            with self.subTest(version=version):
                model = parse_sat_model((FIXTURES / f"acadsharp_cube_{version}.sat").read_bytes())
                self.assertEqual(model.metadata.save_version, version)
                self.assertEqual(model.metadata.units_mm, 25.4)
                self.assertEqual(len(model.bodies()), 1)
                self.assertEqual(model.diagnostics, ())
                self.assertEqual(
                    (len(typed(model, FaceEntity)), len(typed(model, CoedgeEntity)),
                     len(typed(model, VertexEntity)), len(typed(model, PointEntity))),
                    (6, 24, 8, 8),
                )
                binary = parse_sab_model((FIXTURES / f"acadsharp_cube_{version}.sab").read_bytes())
                self.assertEqual(
                    sorted((p.location.x, p.location.y, p.location.z)
                           for p in typed(model, PointEntity)),
                    sorted((p.location.x, p.location.y, p.location.z)
                           for p in typed(binary, PointEntity)),
                )

    def test_text_coedge_has_a_selector_from_21800_on(self) -> None:
        # ShapeManager text has the fields of the binary form. The 21200 text
        # read as 21800 lacks the selector in front of the pcurve of a coedge.
        lines = (FIXTURES / "acadsharp_cube_21200.sat").read_text("ascii").split("\n")
        lines[0] = lines[0].replace("21200", "21800", 1)
        with self.assertRaisesRegex(EntityDecodeError, r"\(coedge\).*expected integer"):
            parse_sat_model("\n".join(lines))
        with_selector = [
            re.sub(r" (\$-?\d+) #$", r" 0 \1 #", line) if line.startswith("coedge ") else line
            for line in lines
        ]
        model = parse_sat_model("\n".join(with_selector))
        self.assertEqual(model.metadata.save_version, 21800)
        self.assertEqual(len(typed(model, CoedgeEntity)), 24)
        self.assertEqual(len(typed(model, VertexEntity)), 8)
        nonzero = [
            re.sub(r" (\$-?\d+) #$", r" 1 \1 #", line) if line.startswith("coedge ") else line
            for line in lines
        ]
        with self.assertRaisesRegex(EntityDecodeError, "unsupported coedge selector"):
            parse_sat_model("\n".join(nonzero))

    def test_a_text_model_can_be_copied_into_a_native_model(self) -> None:
        # The converter does this when a record needs the extension decoders.
        model = parse_sat_model((FIXTURES / "acadsharp_cube_21200.sat").read_bytes())
        self.assertEqual(len(NativeModel.from_model(model)), len(model))
        older = parse_sat_model((FIXTURES / "mitred_cylinder_700.sat").read_bytes())
        self.assertEqual(older.diagnostics, ())
        self.assertEqual(len(NativeModel.from_model(older)), len(older))


@unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
class TestDrawingSolids(unittest.TestCase):
    def test_binary_and_text_give_the_same_cube(self) -> None:
        for name, parse in [
            ("acadsharp_cube_21200.sab", parse_sab_model),
            ("acadsharp_cube_21500.sab", parse_sab_model),
            ("acadsharp_cube_21200.sat", parse_sat_model),
            ("acadsharp_cube_21500.sat", parse_sat_model),
        ]:
            for backend in BACKENDS:
                with self.subTest(name=name, backend=backend):
                    shape, = convert_model(parse((FIXTURES / name).read_bytes()), backend=backend)
                    self.assertTrue(shape.isValid())
                    self.assertEqual(
                        (len(shape.Faces()), len(shape.Edges()), len(shape.Vertices())), (6, 12, 8))
                    self.assertAlmostEqual(shape.Volume(), EDGE_MM ** 3, places=4)
                    self.assertAlmostEqual(shape.Area(), 6 * EDGE_MM ** 2, places=5)
                    bounds = shape.BoundingBox()
                    for length in (bounds.xlen, bounds.ylen, bounds.zlen):
                        self.assertAlmostEqual(length, EDGE_MM, places=7)


def polygon_area(model, face: FaceEntity) -> float:
    """Area of a planar face with one loop of straight edges, from its points."""
    loop = model.resolve(face.loop)
    first = coedge = model.resolve(loop.coedge)
    points = []
    while True:
        edge = model.resolve(coedge.edge)
        vertex = edge.end_vertex if coedge.reversed else edge.start_vertex
        points.append(model.resolve(model.resolve(vertex).point).location)
        coedge = model.resolve(coedge.next_coedge)
        if coedge.index == first.index:
            break
    # The region lies in a plane of constant z.
    doubled = sum(a.x * b.y - b.x * a.y for a, b in zip(points, points[1:] + points[:1]))
    return abs(doubled) / 2


@unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
class TestBodyFaces(unittest.TestCase):
    def test_a_region_is_refused_as_a_solid_and_returned_as_faces(self) -> None:
        model = parse_sab_model((FIXTURES / "acadsharp_region_21200.sab").read_bytes())
        body, = model.bodies()
        face, = typed(model, FaceEntity)
        expected = polygon_area(model, face) * model.metadata.units_mm ** 2
        self.assertGreater(expected, 1.0)
        for backend in BACKENDS:
            with self.subTest(backend=backend):
                converter = CadQueryConverter(model, backend=backend)
                with self.assertRaises(CadQueryConversionError):
                    converter.convert_body(body)
                result = converter.convert_body_faces(body)
                self.assertIsInstance(result, BodyFaces)
                self.assertEqual(result.faces, (face.index,))
                self.assertEqual(result.failures, ())
                self.assertTrue(result.shape.isValid())
                self.assertEqual(len(result.shape.Faces()), 1)
                self.assertEqual(len(result.shape.Edges()), 7)
                self.assertAlmostEqual(result.shape.Area(), expected, places=6)
                self.assertEqual(converter.source_faces(result.shape), {1: face.index})

    def test_faces_that_cannot_be_built_are_reported_and_the_others_kept(self) -> None:
        source = parse_sab_model((FIXTURES / "acadsharp_cube_21200.sab").read_bytes())
        faces = typed(source, FaceEntity)
        broken = faces[2]
        entities = list(source.entities)
        entities[broken.index] = dataclasses.replace(broken, surface=NULL_REF)
        model = AcisModel(source.metadata, tuple(entities), source.diagnostics)
        body, = model.bodies()
        for backend in BACKENDS:
            with self.subTest(backend=backend):
                converter = CadQueryConverter(model, backend=backend)
                with self.assertRaises(CadQueryConversionError) as refused:
                    converter.convert_body(body)
                self.assertEqual(refused.exception.code, "geometry.surface_unsupported")
                result = converter.convert_body_faces(body)
                kept = [face.index for face in faces if face.index != broken.index]
                self.assertEqual(sorted(result.faces), sorted(kept))
                self.assertEqual([index for index, _error in result.failures], [broken.index])
                self.assertEqual(result.failures[0][1].code, "geometry.surface_unsupported")
                self.assertEqual(len(result.shape.Faces()), 5)
                self.assertAlmostEqual(result.shape.Area(), 5 * EDGE_MM ** 2, places=5)
                # Faces of the compound are in the order of ``faces``.
                self.assertEqual(
                    converter.source_faces(result.shape),
                    {position: index for position, index in enumerate(result.faces, start=1)},
                )

    def test_a_solid_body_can_also_be_returned_as_faces(self) -> None:
        model = parse_sab_model((FIXTURES / "acadsharp_cube_21500.sab").read_bytes())
        body, = model.bodies()
        result = CadQueryConverter(model, backend="occt").convert_body_faces(body)
        self.assertEqual(len(result.faces), 6)
        self.assertEqual(result.failures, ())
        self.assertAlmostEqual(result.shape.Area(), 6 * EDGE_MM ** 2, places=5)
        # Not sewn: every face keeps its own four edges.
        self.assertEqual(len(result.shape.Edges()), 24)

    def test_a_body_without_a_face_that_can_be_built_is_an_error(self) -> None:
        source = parse_sab_model((FIXTURES / "acadsharp_region_21200.sab").read_bytes())
        face, = typed(source, FaceEntity)
        entities = list(source.entities)
        entities[face.index] = dataclasses.replace(face, surface=NULL_REF)
        model = AcisModel(source.metadata, tuple(entities), source.diagnostics)
        body, = model.bodies()
        with self.assertRaisesRegex(CadQueryConversionError, "none of its 1 faces could be built"):
            CadQueryConverter(model, backend="occt").convert_body_faces(body)

        entities = list(source.entities)
        entities[body.index] = dataclasses.replace(source.bodies()[0], lump=NULL_REF)
        empty = AcisModel(source.metadata, tuple(entities), source.diagnostics)
        with self.assertRaisesRegex(CadQueryConversionError, "has no face"):
            CadQueryConverter(empty, backend="occt").convert_body_faces(empty.bodies()[0])


if __name__ == "__main__":
    unittest.main()
