from pathlib import Path
import unittest
from cq_acis import CoedgeEntity, RawEntity, VertexEntity, convert_model, parse_sab_model

ROOT = Path(__file__).resolve().parents[1]


class TestSab(unittest.TestCase):
    def test_20800_topology_and_source_spans(self):
        # ODA File Converter saved our companion SAT solid as an ACAD2004 DWG.
        # The fixture is the 3DSOLID acis_data extracted by LibreDWG dwgread.
        path = ROOT / 'tests/fixtures/mitred_cylinder_20800.sab'
        data = path.read_bytes()
        model = parse_sab_model(data, source_id=path.name)
        self.assertEqual(model.metadata.save_version, 20800)
        self.assertEqual(len(model.bodies()), 1)
        self.assertEqual([e.type_name for e in model.entities if isinstance(e, RawEntity)], ['asmheader'])
        coedges = [e for e in model.entities if isinstance(e, CoedgeEntity)]
        vertices = [e for e in model.entities if isinstance(e, VertexEntity)]
        self.assertEqual((len(coedges), len(vertices)), (8, 3))
        for use in coedges:
            self.assertTrue(use.pcurve.is_null)
            self.assertEqual(model.resolve(use.partner_coedge).edge, use.edge)
        for vertex in vertices:
            self.assertEqual(model.resolve(vertex.point).raw.type_name, 'point')
        for entity in model.entities:
            raw = entity if isinstance(entity, RawEntity) else entity.raw
            self.assertEqual(raw.source.source_id, path.name)
            self.assertEqual(raw.raw_data, data[raw.source.start_offset:raw.source.end_offset])

        # Relabelling these older records as 21800 must expose the missing fields.
        newer = parse_sab_model(data[:15] + (21800).to_bytes(4, 'little') + data[19:])
        self.assertEqual({newer.entities[d.entity_index].type_name for d in newer.diagnostics
                          if d.code == 'sab.entity_schema_unsupported'}, {'coedge', 'vertex'})
        with self.assertRaisesRegex(ValueError, 'unsupported SAB save version 20800'):
            parse_sab_model(b'ASM BinaryFile4' + data[15:])

    def test_public_cubes_geometry_and_exact_source_spans(self):
        for version in (21800, 22300):
            path = ROOT / f'corpus/data/ezdxf/cube_asm_sab_{version}.sab'
            if not path.exists():
                self.skipTest('Populate the ezdxf corpus to run public SAB checks')
            data = path.read_bytes()
            model = parse_sab_model(data, source_id=path.name)
            self.assertEqual(len(model), 115)
            self.assertEqual(len(model.bodies()), 1)
            self.assertEqual(model.metadata.save_version, version)
            self.assertFalse(any(d.code == 'sab.entity_schema_unsupported' for d in model.diagnostics))
            for e in model.entities:
                raw = e if isinstance(e, RawEntity) else e.raw
                self.assertIsNone(raw.record)
                self.assertEqual(raw.source.source_id, path.name)
                self.assertEqual(raw.raw_data, data[raw.source.start_offset:raw.source.end_offset])
            shape = convert_model(model, backend='occt')[0]
            self.assertTrue(shape.isValid())
            self.assertEqual((len(shape.Faces()), len(shape.Edges()), len(shape.Vertices())), (6, 12, 8))
            self.assertAlmostEqual(shape.Volume(), 777**3, places=4)
            bounds = shape.BoundingBox()
            for v in (bounds.xlen, bounds.ylen, bounds.zlen):
                self.assertAlmostEqual(v, 777, places=7)

    def test_header_facts_that_are_reported_instead_of_refused(self):
        path = ROOT / 'corpus/data/ezdxf/cube_asm_sab_22300.sab'
        data = path.read_bytes()
        codes = lambda model: [d.code for d in model.diagnostics]
        plain = parse_sab_model(data)
        self.assertEqual(plain.metadata.units_mm, 1.0)
        self.assertEqual(codes(plain).count('version.unverified') + codes(plain).count('units.unset'), 0)

        # A save version of the band that was not read from a file before.
        marked = parse_sab_model(data[:15] + (22100).to_bytes(4, 'little') + data[19:])
        self.assertEqual(codes(marked)[0], 'version.unverified')
        self.assertIn('22100', marked.diagnostics[0].message)
        self.assertEqual(len(marked.bodies()), 1)

        # A unit of -1 is no unit; lengths are then read as stored.
        import struct
        scale = data.index(struct.pack('<d', 1.0))
        unset = parse_sab_model(data[:scale] + struct.pack('<d', -1.0) + data[scale + 8:])
        self.assertIsNone(unset.metadata.units_mm)
        self.assertIn('units.unset', codes(unset))
        self.assertAlmostEqual(convert_model(unset, backend='occt')[0].Volume(), 777**3, places=4)

        # A product name in another code page keeps its bytes one to one.
        product = plain.metadata.product_id.encode('ascii')
        start = data.index(product)
        renamed = parse_sab_model(data[:start] + b'\x93\xfa' + data[start + 2:])
        self.assertEqual(renamed.metadata.product_id, '\x93\xfa' + plain.metadata.product_id[2:])
        self.assertIn('sab.string_not_utf8', codes(renamed))
        self.assertEqual(len(renamed.bodies()), 1)

    def test_binary_boundary_errors_are_python_exceptions(self):
        with self.assertRaisesRegex(ValueError, 'signature'):
            parse_sab_model(b'not a SAB')
        with self.assertRaises(TypeError):
            parse_sab_model('not bytes')
        with self.assertRaises(ValueError):
            parse_sab_model(b'', source_id='')
