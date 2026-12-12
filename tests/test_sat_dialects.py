"""Text (SAT, SMT) of every family of save formats: headers, record layouts,
tolerant topology, stored splines, and what the reader reports instead of
refusing.

The layouts differ between ACIS up to 7.0, ACIS 11 and later, and Autodesk
ShapeManager; see docs/sat-support.md. The fixtures are a public cube saved in
format 700 and records rewritten from it into the layout of another family.
"""

from __future__ import annotations

import importlib.util
import re
import unittest
from pathlib import Path

from cq_acis import (
    AcisContainer,
    BodyEntity,
    CadQueryConverter,
    CoedgeEntity,
    CountedString,
    EdgeEntity,
    EntityDecodeError,
    EntityRef,
    FaceEntity,
    NativeModel,
    RawEntity,
    SatGraphError,
    SatParseError,
    VertexEntity,
    build_entity_graph,
    decode_sat_model,
    parse_sat,
    parse_sat_header,
    parse_sat_model,
    tokenize_record,
)
from cq_acis.extensions import TolerantCoedge, TolerantEdge, TolerantVertex

ROOT = Path(__file__).resolve().parents[1]
CUBE_700 = (ROOT / "corpus" / "data" / "ezdxf" / "cube_sat_700.sat").read_text("ascii")
CUBE_400 = (ROOT / "corpus" / "data" / "ezdxf" / "cube_sat_400.sat").read_text("ascii")
FIXTURES = Path(__file__).resolve().parent / "fixtures"
OCP_AVAILABLE = importlib.util.find_spec("OCP") is not None
SIDE = 777.0

HEADER_700 = "700 0 1 0\n@4 Test @8 ACIS 7.0 @4 date\n1 1e-06 1e-10\n"
#: Records that carry a pattern reference, and with it the fields of later formats.
PATTERNED = re.compile(
    r"^(body|lump|shell|face|loop|coedge|edge|vertex|point|[a-z]+-curve|[a-z]+-surface) "
)
#: What ACIS 11 and later append to a record: an absent bounding box, and more.
TAILS = {"body": "F", "lump": "F", "shell": "F", "face": "F F", "loop": "F unknown", "edge": "F"}


def codes(model) -> list[str]:
    return [diagnostic.code for diagnostic in model.diagnostics]


def records(text: str) -> tuple[list[str], list[str]]:
    """The three header lines and the records of the cube."""
    lines = [line.rstrip() for line in text.splitlines() if line.strip()]
    assert lines[-1] == "End-of-ACIS-data"
    return lines[:3], lines[3:-1]


def as_later_acis(text: str, version: int, *, extension: str | None = None) -> str:
    """Rewrite the format 700 cube into the layout of ACIS 11 and later."""
    header, body = records(text)
    out = [header[0].replace("700", str(version), 1), header[1], header[2]]
    if extension is not None:
        out.append(extension)
    for line in body:
        match = PATTERNED.match(line)
        if match:
            kind = match.group(1)
            fields = line[: -len(" #")].split(" ")
            # type, attribute, id | extension integer | pattern ...
            fields.insert(3, "4")
            if kind == "body" and version >= 2700:
                fields.insert(5, "0")
            if kind in TAILS:
                fields.append(TAILS[kind])
            line = " ".join(fields) + " #"
        out.append(line)
    out.append("End-of-ACIS-data")
    return "\n".join(out) + "\n"


def replace_record(text: str, pattern: str, replacement: str, count: int) -> str:
    changed, found = re.subn(pattern, replacement, text, flags=re.MULTILINE)
    assert found == count, (pattern, found)
    return changed


def volume(model) -> float:
    converter = CadQueryConverter(model, backend="occt")
    shapes = converter.convert()
    assert len(shapes) == 1
    assert shapes[0].isValid()
    return shapes[0].Volume()


class TestHeaders(unittest.TestCase):
    def test_an_unset_unit_is_reported_and_not_used_as_a_scale(self) -> None:
        header, body = records(CUBE_700)
        text = "\n".join([header[0], header[1], "-1 1e-06 1e-10", *body]) + "\n"
        parsed = parse_sat_header(text)
        self.assertEqual((parsed.units_mm, parsed.scale), (None, -1.0))
        model = parse_sat_model(text)
        self.assertIsNone(model.metadata.units_mm)
        self.assertEqual(codes(model), ["units.unset"])
        self.assertEqual(codes(model.as_acis_model()), ["units.unset"])
        if OCP_AVAILABLE:
            # Lengths are read as stored.
            self.assertAlmostEqual(volume(model), SIDE ** 3, delta=1e-3)

    def test_the_stored_scale_is_kept_beside_the_unit(self) -> None:
        header = parse_sat_header(HEADER_700.replace("\n1 1e-06", "\n25.4 1e-06"))
        self.assertEqual((header.units_mm, header.scale, header.extension), (25.4, 25.4, None))
        old = parse_sat_header("105 3 1 0\nbody $-1 $-1 $-1 $-1 #\n")
        self.assertEqual((old.units_mm, old.scale, old.line_count), (None, None, 1))

    def test_later_acis_formats_have_a_header_extension_line(self) -> None:
        for line, extension in (("T @9 12 345 67", "12 345 67"), ("F", None), (None, None)):
            with self.subTest(line=line):
                text = as_later_acis(CUBE_700, 2700, extension=line)
                header = parse_sat_header(text)
                self.assertEqual(header.extension, extension)
                self.assertEqual(header.line_count, 3 + (line is not None))
                model = parse_sat_model(text)
                self.assertEqual(len(model.bodies()), 1)
                self.assertEqual(codes(model), [])

    def test_text_and_bytes_give_the_same_model(self) -> None:
        self.assertEqual(parse_sat_model(CUBE_700), parse_sat_model(CUBE_700.encode("ascii")))
        self.assertEqual(parse_sat_model(bytearray(CUBE_400.encode("ascii"))), parse_sat_model(CUBE_400))

    def test_strings_keep_their_bytes_one_to_one(self) -> None:
        # A name saved in another code page is not UTF-8; no encoding is guessed.
        name = "\x93\xfa\x96{"
        data = (HEADER_700 + f"name_attrib-gen-attrib $-1 -1 $-1 $-1 $-1 @4 {name} #\n").encode("latin-1")
        model = parse_sat_model(data)
        self.assertEqual(model.entities[0].values[-1], CountedString(name, 4))
        self.assertEqual(model.entities[0].record.text.encode("latin-1"), data[len(HEADER_700):-3])
        # Text outside Latin-1 has no byte; its characters are read as "?".
        text = HEADER_700 + "name_attrib-gen-attrib $-1 -1 $-1 $-1 $-1 @2 日本 #\n"
        self.assertEqual(parse_sat_model(text).entities[0].values[-1], CountedString("??", 2))


class TestFraming(unittest.TestCase):
    def test_a_terminator_stands_alone(self) -> None:
        text = HEADER_700 + "note $-1 -1 a#b #c d# @3 # # {x}y #\npoint $-1 -1 $-1 1 2 3 #\n"
        document = parse_sat(text)
        self.assertEqual([record.entity_type for record in document.records], ["note", "point"])
        self.assertEqual(
            tokenize_record(document.records[0].text),
            ("note", EntityRef(-1), -1, "a#b", "#c", "d#", CountedString("# #", 3), "{", "x", "}", "y"),
        )
        self.assertFalse(document.has_end_marker)
        self.assertEqual(document.diagnostics, ())

    def test_both_end_markers_history_and_trailing_data(self) -> None:
        point = "point $-1 -1 $-1 1 2 3 #\n"
        for marker in ("End-of-ACIS-data", "End-of-ASM-data"):
            document = parse_sat(HEADER_700 + point + marker + "\n")
            self.assertTrue(document.has_end_marker)
            self.assertEqual(document.diagnostics, ())
        trailing = HEADER_700 + point + "End-of-ACIS-data\nmore text\n"
        model = parse_sat_model(trailing, source_id="part.sat")
        self.assertEqual(codes(model), ["sat.trailing_data"])
        source = model.diagnostics[0].source
        self.assertEqual(source.source_id, "part.sat")
        self.assertEqual(trailing[source.start_offset:source.end_offset], "more text\n")
        history = HEADER_700 + point + "Begin-of-ACIS-History-Data 1 #\npoint $-1 -1 $-1 9 9 9 #\n"
        model = parse_sat_model(history)
        self.assertEqual((len(model), codes(model)), (1, ["sat.history_opaque"]))
        self.assertTrue(history[model.diagnostics[0].source.start_offset:].startswith("Begin-of-ACIS-History"))
        self.assertEqual(parse_sat(history).diagnostics, model.diagnostics)

    def test_stage_errors_keep_their_classes(self) -> None:
        for text, error, message in (
            ("700 0 1 0\n", SatParseError, "three-line"),
            (HEADER_700 + "point $-1 -1 $-1 1 2 3\n", SatParseError, "unterminated"),
            (HEADER_700.replace("700", "104", 1) + "point $-1 1 2 3 #\n", SatParseError,
             "unsupported SAT save version 104"),
            (HEADER_700 + "point $-2 -1 $-1 1 2 3 #\n", SatParseError, "negative SAT reference"),
            (HEADER_700 + "-3 point $-1 -1 $-1 1 2 3 #\n", SatGraphError, "declares sequence 3"),
            (HEADER_700 + "point $-1 x $-1 1 2 3 #\n", SatGraphError, "no integer entity ID"),
            (HEADER_700 + "point $-1 -1 $4 1 2 3 #\n", SatGraphError, "outside 0..0"),
            (HEADER_700 + "point $-1 -1 $-1 1 2 #\n", EntityDecodeError,
             r"record 0 \(point\) token 3: missing entity field"),
            (HEADER_700 + "point $-1 -1 $-1 1 2 3 4 #\n", EntityDecodeError,
             r"record 0 \(point\) token 4: 1 unconsumed entity fields"),
        ):
            with self.subTest(text=text[len(HEADER_700):]):
                with self.assertRaisesRegex(error, message) as raised:
                    parse_sat_model(text)
                self.assertIs(type(raised.exception), error)

    def test_piecewise_and_one_call_reading_agree(self) -> None:
        texts = [CUBE_700, CUBE_400, as_later_acis(CUBE_700, 2700)]
        texts += [(FIXTURES / name).read_text("ascii")
                  for name in ("acadsharp_cube_21200.sat", "mitred_cylinder_700.sat")]
        for text in texts:
            whole = parse_sat_model(text)
            parts = decode_sat_model(build_entity_graph(parse_sat(text)))
            self.assertEqual(parts, whole)
            for model in (whole, parts):
                for raw, entity in zip(model.graph.entities, model.entities):
                    self.assertIs(raw, entity if isinstance(entity, RawEntity) else entity.raw)
                    self.assertEqual(raw.record.text.split()[0], raw.type_name)
            self.assertEqual(len(NativeModel.from_model(whole)), len(whole))


class TestFamilies(unittest.TestCase):
    def test_the_same_cube_is_read_from_every_family(self) -> None:
        reference = parse_sat_model(CUBE_700)
        counts = [
            sum(isinstance(entity, kind) for entity in reference.entities)
            for kind in (BodyEntity, FaceEntity, CoedgeEntity, EdgeEntity, VertexEntity)
        ]
        self.assertEqual(counts, [1, 6, 24, 12, 8])
        variants = {
            400: CUBE_400,
            1100: as_later_acis(CUBE_700, 1100),
            2600: as_later_acis(CUBE_700, 2600),
            2700: as_later_acis(CUBE_700, 2700),
            3100: as_later_acis(CUBE_700, 3100, extension="F"),
        }
        for version, text in variants.items():
            with self.subTest(version=version):
                model = parse_sat_model(text)
                self.assertEqual(model.metadata.save_version, version)
                self.assertEqual(codes(model), [])
                self.assertEqual(
                    [sum(isinstance(entity, kind) for entity in model.entities)
                     for kind in (BodyEntity, FaceEntity, CoedgeEntity, EdgeEntity, VertexEntity)],
                    counts,
                )
                edge = next(e for e in model.entities if isinstance(e, EdgeEntity))
                self.assertEqual(edge.start_parameter is None, version < 500)
                self.assertEqual(edge.raw.entity_id is None, version < 700)
                if OCP_AVAILABLE:
                    self.assertAlmostEqual(volume(model), SIDE ** 3, delta=1e-3)

    def test_fields_of_one_family_are_not_read_as_another(self) -> None:
        later = as_later_acis(CUBE_700, 2700)
        # The integer in front of the pattern belongs to ACIS 11 and later.
        with self.assertRaisesRegex(EntityDecodeError, r"\(body\).*expected reference"):
            parse_sat_model(later.replace("2700", "700", 1))
        # The integer of the body belongs to 27 and later.
        with self.assertRaisesRegex(EntityDecodeError, r"\(body\).*expected reference"):
            parse_sat_model(later.replace("2700", "2600", 1))
        with self.assertRaisesRegex(EntityDecodeError, r"\(body\).*expected integer"):
            parse_sat_model(CUBE_700.replace("700", "1100", 1))
        # ShapeManager numbers have neither, whatever their size.
        self.assertEqual(len(parse_sat_model(CUBE_700.replace("700", "20800", 1)).bodies()), 1)

    def test_an_unverified_format_is_read_with_the_layouts_of_its_band(self) -> None:
        for version, text in ((800, CUBE_700.replace("700", "800", 1)),
                              (1200, as_later_acis(CUBE_700, 1200)),
                              (3400, as_later_acis(CUBE_700, 3400))):
            with self.subTest(version=version):
                model = parse_sat_model(text)
                self.assertEqual(codes(model), ["version.unverified"])
                self.assertIn(str(version), model.diagnostics[0].message)
                self.assertEqual(len(model.bodies()), 1)


class TestTolerantText(unittest.TestCase):
    """Tolerant records of the layout that stores one tolerance."""

    @staticmethod
    def tolerant_cube() -> str:
        text = replace_record(
            CUBE_700, r"^edge (.*) forward @7 unknown #$",
            r"tedge-edge \1 forward @7 unknown 0.002 #", 12)
        text = replace_record(text, r"^vertex (.*) #$", r"tvertex-vertex \1 0.001 #", 8)
        return replace_record(
            text, r"^coedge (.*) #$", r"tcoedge-coedge \1 -388.5 388.5 #", 24)

    def test_layout_views_of_text_records(self) -> None:
        model = parse_sat_model(self.tolerant_cube())
        native = NativeModel.from_model(model)
        views = {kind: [] for kind in (TolerantVertex, TolerantEdge, TolerantCoedge)}
        for entity in model.entities:
            if isinstance(entity, RawEntity) and entity.type_name.startswith("t"):
                # The qualified view is the one of the binary form.
                self.assertIsNone(native.tolerant_topology(entity.index))
                view = native.tolerant_boundary(entity.index)
                views[type(view)].append(view)
        self.assertEqual([len(found) for found in views.values()], [8, 12, 24])
        vertex = views[TolerantVertex][0]
        self.assertEqual((vertex.source_flag, vertex.saved_scalars), (0, (-1.0, -1.0, 0.001)))
        edge = views[TolerantEdge][0]
        self.assertEqual((edge.saved_scalar, edge.embedded_version), (0.002, 0))
        self.assertEqual((edge.edge.start_parameter, edge.edge.end_parameter), (-388.5, 388.5))
        coedge = views[TolerantCoedge][0]
        self.assertEqual(coedge.parameter_interval, (-388.5, 388.5))
        self.assertTrue(coedge.attachment.is_null)
        self.assertIsNone(coedge.inline_curve)
        self.assertEqual(coedge.extension, 0)

    def test_other_layouts_are_refused_for_the_record(self) -> None:
        from cq_acis import AcisModelError
        text = self.tolerant_cube().replace("0.002 #", "0.002 0.5 #", 1)
        model = parse_sat_model(text)
        native = NativeModel.from_model(model)
        index = next(e.index for e in model.entities
                     if isinstance(e, RawEntity) and e.type_name == "tedge-edge")
        with self.assertRaisesRegex(AcisModelError, "unconsumed"):
            native.tolerant_boundary(index)
        # Format 400 has no tolerant layout.
        self.assertIsNone(NativeModel.from_model(parse_sat_model(
            "400 0 1 0\n4 Test 8 ACIS 4.0 4 date\n1 1e-06 1e-10\ntvertex-vertex $-1 $-1 $-1 0.5 #\n"
        )).tolerant_boundary(0))

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_a_tolerant_cube_is_the_same_solid(self) -> None:
        self.assertAlmostEqual(volume(parse_sat_model(self.tolerant_cube())), SIDE ** 3, delta=1e-3)


class TestSplineText(unittest.TestCase):
    """One edge of the cube runs along a spline record instead of its line."""

    LINE = r"^straight-curve \$-1 -1 \$-1 388\.5 0 388\.5 0 1 0 I I #$"
    POLES = " ".join(f"388.5 {y} 388.5" for y in (-388.5, -129.5, 129.5, 388.5))

    def cube(self, scope: str, *, sense: str = "forward") -> str:
        return replace_record(
            CUBE_700, self.LINE, f"intcurve-curve $-1 -1 $-1 {sense} {{ {scope} }} I I #", 1)

    def spline(self, name: str, fit: str, *, closure: str = "open") -> str:
        return f"{name} full nubs 3 {closure} 2 -388.5 3 388.5 3 {self.POLES} {fit}"

    def test_the_record_stays_raw_and_resolves_to_its_spline(self) -> None:
        model = parse_sat_model(self.cube(self.spline("exactcur", "0")))
        raw = next(e for e in model.entities
                   if isinstance(e, RawEntity) and e.type_name == "intcurve-curve")
        native = NativeModel.from_model(model)
        self.assertIsNone(native.resolve_subtype(raw.index))
        self.assertIsNone(native.supported_curve(raw.index))
        geometry, kind, fit, definition, closure = native.stored_approximation(raw.index)
        self.assertEqual((kind, fit, definition, closure), ("exactcur", 0.0, None, (0, 0)))
        self.assertEqual((geometry.degree, len(geometry.poles), geometry.knots), (3, 4, (-388.5, 388.5)))
        self.assertTrue(NativeModel.stores_exact_spline(kind))
        self.assertFalse(NativeModel.stores_exact_spline("surfintcur"))

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_an_exact_spline_is_source_geometry_and_a_fit_is_reported(self) -> None:
        exact = CadQueryConverter(parse_sat_model(self.cube(self.spline("exactcur", "0"))), backend="occt")
        shapes = exact.convert()
        self.assertTrue(shapes[0].isValid())
        self.assertAlmostEqual(shapes[0].Volume(), SIDE ** 3, delta=1e-3)
        self.assertEqual(exact.approximations, [])

        fitted = CadQueryConverter(
            parse_sat_model(self.cube(self.spline("surfintcur", "0.001") + " nullbs")), backend="occt")
        shapes = fitted.convert()
        self.assertAlmostEqual(shapes[0].Volume(), SIDE ** 3, delta=1e-3)
        self.assertEqual([item["subtype"] for item in fitted.approximations], ["surfintcur"])
        self.assertEqual(fitted.approximations[0]["fit_tolerance_mm"], 0.001)
        self.assertEqual(fitted.approximations[0]["code"], "geometry.approximated_from_stored_spline")

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_a_spline_of_another_family_is_read_with_its_own_head(self) -> None:
        # ACIS 27: the serializer version in front of `full`.
        later = as_later_acis(self.cube(self.spline("exactcur", "0").replace("exactcur full", "exactcur 200 full")), 2700)
        self.assertAlmostEqual(volume(parse_sat_model(later)), SIDE ** 3, delta=1e-3)

    def cube_400(self, poles: str) -> str:
        # Format 400: the spline follows the subtype name, and an edge stores
        # no parameters.
        return replace_record(
            CUBE_400, r"^straight-curve \$-1 388\.5 0 388\.5 0 1 0 I I #$",
            f"intcurve-curve $-1 forward {{ exactcur nubs 3 open 2 -388.5 3 388.5 3 {poles} 0 }} I I #", 1)

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_an_edge_without_parameters_runs_between_its_vertices(self) -> None:
        converter = CadQueryConverter(parse_sat_model(self.cube_400(self.POLES)), backend="occt")
        shapes = converter.convert()
        self.assertTrue(shapes[0].isValid())
        self.assertAlmostEqual(shapes[0].Volume(), SIDE ** 3, delta=1e-3)
        self.assertEqual([sorted(item["interval"]) for item in converter.unsaved_spline_intervals],
                         [[-388.5, 388.5]])
        self.assertEqual(converter.approximations, [])
        # A curve that does not pass through the vertices gives no interval.
        from cq_acis import CadQueryConversionError
        away = " ".join(f"388.5 {y} 390" for y in (-388.5, -129.5, 129.5, 388.5))
        with self.assertRaises(CadQueryConversionError) as raised:
            CadQueryConverter(parse_sat_model(self.cube_400(away)), backend="occt").convert()
        self.assertEqual(raised.exception.code, "geometry.spline_parameter_unsupported")


def half_circle(sign: int) -> str:
    """Half of the circle of radius 3 at z = 0 as an exact rational spline:
    from (3, 0) round to (-3, 0) for +1, and back for -1."""
    weight = 0.5 ** 0.5
    poles = [(3, 0, 1), (3, 3, weight), (0, 3, 1), (-3, 3, weight), (-3, 0, 1)]
    if sign < 0:
        poles = [(-x, -y, w) for x, y, w in poles]
    text = " ".join(f"{x} {y} 0 {w!r}" for x, y, w in poles)
    return ("intcurve-curve $-1 -1 $-1 forward "
            f"{{ exactcur full nurbs 2 open 3 0 2 0.5 2 1 2 {text} 0 }} I I #")


class TestSplineBoundaries(unittest.TestCase):
    """Faces of analytic supports whose boundary is an exact spline.

    The spline is source geometry, but such a boundary is a general curve on
    its support: the face needs the constructions of faces bounded by stored
    fits (the seam of the chart, the apex inside the rim), held to the model
    resolution.
    """

    @staticmethod
    def cone() -> str:
        # A cone on the circle, closed by its base; the apex is a loop of one
        # edge without a curve.
        lines = [
            "body $-1 -1 $-1 $1 $-1 $-1 #",
            "lump $-1 -1 $-1 $-1 $2 $0 #",
            "shell $-1 -1 $-1 $-1 $-1 $3 $-1 $1 #",
            "face $-1 -1 $-1 $4 $5 $2 $-1 $6 forward single #",
            "face $-1 -1 $-1 $-1 $7 $2 $-1 $8 forward single #",
            "loop $-1 -1 $-1 $9 $10 $3 #",
            "cone-surface $-1 -1 $-1 0 0 0 0 0 1 3 0 0 1 I I -0.6 0.8 3 forward I I I I #",
            "loop $-1 -1 $-1 $-1 $12 $4 #",
            "plane-surface $-1 -1 $-1 0 0 0 0 0 -1 1 0 0 forward_v I I I I #",
            "loop $-1 -1 $-1 $-1 $14 $3 #",
            "coedge $-1 -1 $-1 $11 $11 $13 $15 forward $5 $-1 #",
            "coedge $-1 -1 $-1 $10 $10 $12 $16 forward $5 $-1 #",
            "coedge $-1 -1 $-1 $13 $13 $11 $16 reversed $7 $-1 #",
            "coedge $-1 -1 $-1 $12 $12 $10 $15 reversed $7 $-1 #",
            "coedge $-1 -1 $-1 $14 $14 $-1 $17 forward $9 $-1 #",
            "edge $-1 -1 $-1 $18 0 $19 1 $10 $20 forward @7 unknown #",
            "edge $-1 -1 $-1 $19 0 $18 1 $11 $21 forward @7 unknown #",
            "edge $-1 -1 $-1 $22 1 $22 0 $14 $-1 forward @7 unknown #",
            "vertex $-1 -1 $-1 $15 $23 #",
            "vertex $-1 -1 $-1 $15 $24 #",
            half_circle(+1),
            half_circle(-1),
            "vertex $-1 -1 $-1 $17 $25 #",
            "point $-1 -1 $-1 3 0 0 #",
            "point $-1 -1 $-1 -3 0 0 #",
            "point $-1 -1 $-1 0 0 4 #",
        ]
        return HEADER_700 + "\n".join(lines) + "\nEnd-of-ACIS-data\n"

    @staticmethod
    def cylinder() -> str:
        # A cylinder between the spline circle and an analytic circle: both
        # rims wind around the support, and the source has no seam edge.
        lines = [
            "body $-1 -1 $-1 $1 $-1 $-1 #",
            "lump $-1 -1 $-1 $-1 $2 $0 #",
            "shell $-1 -1 $-1 $-1 $-1 $3 $-1 $1 #",
            "face $-1 -1 $-1 $4 $6 $2 $-1 $9 forward single #",
            "face $-1 -1 $-1 $5 $7 $2 $-1 $10 forward single #",
            "face $-1 -1 $-1 $-1 $8 $2 $-1 $11 forward single #",
            "loop $-1 -1 $-1 $12 $13 $3 #",
            "loop $-1 -1 $-1 $-1 $15 $4 #",
            "loop $-1 -1 $-1 $-1 $18 $5 #",
            "cone-surface $-1 -1 $-1 0 0 0 0 0 1 3 0 0 1 I I 0 1 3 forward I I I I #",
            "plane-surface $-1 -1 $-1 0 0 0 0 0 -1 1 0 0 forward_v I I I I #",
            "plane-surface $-1 -1 $-1 0 0 4 0 0 1 1 0 0 forward_v I I I I #",
            "loop $-1 -1 $-1 $-1 $17 $3 #",
            "coedge $-1 -1 $-1 $14 $14 $16 $19 forward $6 $-1 #",
            "coedge $-1 -1 $-1 $13 $13 $15 $20 forward $6 $-1 #",
            "coedge $-1 -1 $-1 $16 $16 $14 $20 reversed $7 $-1 #",
            "coedge $-1 -1 $-1 $15 $15 $13 $19 reversed $7 $-1 #",
            "coedge $-1 -1 $-1 $17 $17 $18 $21 reversed $12 $-1 #",
            "coedge $-1 -1 $-1 $18 $18 $17 $21 forward $8 $-1 #",
            "edge $-1 -1 $-1 $22 0 $23 1 $13 $24 forward @7 unknown #",
            "edge $-1 -1 $-1 $23 0 $22 1 $14 $25 forward @7 unknown #",
            "edge $-1 -1 $-1 $26 0 $26 6.283185307179586 $18 $27 forward @7 unknown #",
            "vertex $-1 -1 $-1 $19 $28 #",
            "vertex $-1 -1 $-1 $19 $29 #",
            half_circle(+1),
            half_circle(-1),
            "vertex $-1 -1 $-1 $21 $30 #",
            "ellipse-curve $-1 -1 $-1 0 0 4 0 0 1 3 0 0 1 I I #",
            "point $-1 -1 $-1 3 0 0 #",
            "point $-1 -1 $-1 -3 0 0 #",
            "point $-1 -1 $-1 3 0 4 #",
        ]
        return HEADER_700 + "\n".join(lines) + "\nEnd-of-ACIS-data\n"

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_the_apex_of_a_cone_inside_a_spline_rim(self) -> None:
        import math
        converter = CadQueryConverter(parse_sat_model(self.cone()), backend="occt")
        (shape,) = converter.convert()
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), math.pi * 9 * 4 / 3, delta=1e-3)
        self.assertEqual(converter.approximations, [])
        self.assertEqual(
            [(item["edge"], item["method"]) for item in converter.degenerate_edges],
            [(17, "cone_apex_inside_fitted_rim")])

    @unittest.skipUnless(OCP_AVAILABLE, "OCP is not installed")
    def test_the_seam_of_a_cylinder_between_a_spline_rim_and_a_circle(self) -> None:
        import math
        converter = CadQueryConverter(parse_sat_model(self.cylinder()), backend="occt")
        (shape,) = converter.convert()
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), math.pi * 9 * 4, delta=1e-3)
        self.assertEqual(converter.approximations, [])
        self.assertEqual([item["face"] for item in converter.approximated_face_repairs], [3])


if __name__ == "__main__":
    unittest.main()
