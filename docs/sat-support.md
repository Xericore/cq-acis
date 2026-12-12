# SAT / SMT text support

`parse_sat_model(data)` accepts the text form of ACIS data (`.sat`, and `.smt`
as Autodesk ShapeManager writes it) as `bytes` or `str` and returns a
`SatModel`. Use `convert_model()` or `to_cadquery()` on the result to attempt
shape conversion; see [usage](usage.md). The binary form is described in
[SAB/ASM support](sab-support.md).

Since 0.4.8 the text is read by the Rust core (`acis_core::sat`). The record
layouts are the ones of the binary reader: both forms go through the same
layout code (`acis_core::schema`) and one table of save formats
(`acis_core::dialect`). The Python functions of earlier versions
(`parse_sat`, `build_entity_graph`, `tokenize_record`, `decode_entity`, ...)
remain and call that reader.

## Accepted save formats

A save format is the number in the first header field (`major * 100 + minor`).
Two families use it: ACIS itself, and Autodesk ShapeManager, which branched
from ACIS 7.0 and counts from 20800.

| Family | Save formats that are read | Read from files |
| --- | --- | --- |
| ACIS up to 7.0 | 105 to 1099 | 105, 106, 400, 500, 600, 700 |
| ACIS 11 and later | 1100 to 9999 | 1100, 1300, 1400, 1600, 1700, 1900, 2000, 2100, 2200, 2400, 2500, 2600, 2700, 2800, 3000, 3100 |
| ShapeManager | 20800 to 29999 | 20800, 21200, 21500, 21900, 22100, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23200 |

A number inside a band that was not read from a file before is read with the
layouts of its band, and the model carries a `version.unverified` diagnostic
that names it. A number outside the bands raises `SatParseError`
(`unsupported SAT save version N`). The lists are
`acis_core::dialect::VERIFIED_TEXT_VERSIONS`; acceptance of a format does not
imply that every geometry layout of that format converts.

## Header

```text
700 0 1 0
@33 Open Design Alliance ACIS Builder @12 ACIS 32.0 NT @24 Sat Apr 23 14:35:11 2022
1 9.9999999999999995e-007 1e-010
```

- The first line holds the save format, the record count, the entity count and
  the history flag. Save formats below 200 have no other header line.
- Then follow three counted strings (product, modeler, date), written with or
  without `@`, and three numbers: millimetres per length unit, `resabs` and
  `resnor`. The fields are read as a sequence, however they are spread over
  lines.
- A unit of `-1` means that the writer set none. `SatHeader.units_mm` and
  `AcisMetadata.units_mm` are then `None`, `SatHeader.scale` keeps the stored
  number, and the model carries a `units.unset` diagnostic. The converter reads
  lengths as stored in that case.
- Later ACIS formats add one line, `T @n text` or `F`. Its string is
  `SatHeader.extension`.

## Records

```text
-12 point $-1 -1 $-1 0 0 0 #
```

- A record ends with a `#` that stands alone. A `#` inside a word, in front
  of other characters, or inside a counted string is data.
- `$n` is a reference to record `n` (`$-1` is null), `@n` starts a string of
  `n` bytes, and `{` and `}` delimit a subtype scope even without whitespace
  around them. Strings of formats before 700 have no `@`: a length and one
  word.
- A leading `-n` is the sequence number of the record. When present it must
  equal the position of the record.
- The stream ends with `End-of-ACIS-data` or `End-of-ASM-data`, or without a
  marker. Data after the marker is not decoded (`sat.trailing_data`). A
  history section (`Begin-of-ACIS-History-Data`) is not decoded either: the
  model holds the records in front of it and a `sat.history_opaque`
  diagnostic with the byte range of the section.
- Bytes outside ASCII are kept one to one, as the characters of Latin-1. A
  name saved in another code page is therefore not decoded; no encoding is
  guessed, and offsets and string lengths stay byte counts. A `str` input may
  only hold characters of Latin-1; any other character is read as `?`, so pass
  the bytes of a file whose strings matter.

Every record starts with its type name and its attribute reference. What
follows depends on the save format:

| Field | Present in |
| --- | --- |
| Entity id after the attribute reference | 700 and later |
| Pattern reference in front of the fields of topology and geometry (not of a transform or an attribute) | 700 and later |
| One integer in front of the pattern reference | ACIS 1100 and later |
| One integer between the pattern and the lump of a `body` | ACIS 2700 and later |
| Class-specific tail (a bounding box and more) on `body`, `lump`, `shell`, `face`, `loop`, `wire` and `edge` | ACIS 1100 and later |
| First wire of a `shell` | 107 and later |
| Parameter ranges of curves and surfaces | 106 and later |
| Senses and chart flags as words; the numbers 0 and 1 before | 400 and later |
| Parameter scale of a `cone` (some writers of 400 leave it out) | 400 and later |
| End parameters and convexity of an `edge` | 500 and later |
| Flag in front of the point of a `vertex` | ShapeManager 21200 and later |
| Selector in front of the pcurve of a `coedge` | ShapeManager 21800 and later |

The tails of ACIS 1100 and later are kept in `RawEntity.values` of the typed
entity and are not interpreted.

## Typed records

`body`, `lump`, `shell`, `face`, `loop`, `coedge`, `edge`, `vertex`, `point`,
`straight-curve`, `ellipse-curve`, `plane-surface`, `cone-surface`,
`sphere-surface`, `torus-surface` and `transform` are decoded into typed
entities (`SUPPORTED_ENTITY_TYPES`). A record of one of these types that does
not match the layout of its save format raises `EntityDecodeError` naming the
record and the token, for example `record 12 (coedge) token 8: expected
integer`. Every other record stays a `RawEntity` with its tokens in `values`
and its text in `record`.

A `spline-surface` of format 700 with a direct `exactsur` in the explicit
profile of [geometry support](geometry-support.md#explicit-nurbs-profiles) is
decoded when the file is read. Every other spline record stays raw and is
resolved when a body is converted, as described next.

## Splines

`intcurve-curve` and `spline-surface` records store a B-spline inside a
subtype scope. The scope starts differently in each family:

| Save formats | Start of the scope |
| --- | --- |
| 400 | `{ exactcur nubs 3 open 4 ...` |
| 500 to 700, ACIS 1100 to 2400 | `{ exactcur full nubs 3 open 4 ...` |
| ACIS 2500 and later, ShapeManager | `{ exact_int_cur 22601 full nubs 3 open 4 ...` |

`NativeModel.stored_approximation()` reads the spline from all three, directly
or through a subtype reference (`{ ref 3 }`), with `open`, `closed` and
`periodic` closures and rational surfaces.

- The subtypes `exactcur`, `exactsur`, `exact_int_cur` and `exact_spl_sur`
  store the spline itself (`NativeModel.stores_exact_spline()`). The converter
  uses it as source geometry, and it is not listed as an approximation unless
  its saved fit tolerance exceeds the model `resabs`. A face of an analytic
  support that is bounded by such a curve is still bounded by a general curve:
  it is built with the constructions of faces bounded by stored fits (the seam
  of the chart, the apex of a cone inside its rim), held to the model `resabs`
  instead of a fit tolerance.
- Every other subtype (`surfintcur`, `parcur`, `bldcur`, `sumsur`, `rbblnsur`,
  and the ShapeManager names such as `int_int_cur` and `rb_blend_spl_sur`)
  stores a fit of procedural geometry. The converter uses it as
  [derived geometry](geometry-support.md#stored-b-spline-approximations) and
  lists it in `CadQueryConverter.approximations`.
- Only the full representation is read. A scope that stores `summary` or
  `none` instead, and a subtype saved without a spline (`lawintcur ... none`,
  helical curves and surfaces, some `sumsur`, `sweepsur` and `cyl_spl_sur`
  records), has no stored spline; the procedural definition is not evaluated
  and the record stays unsupported.

An edge of a format before 500 stores no parameters. On a spline curve its
interval is taken from its two vertices: each must be the one point of the
curve within the model tolerance of the vertex, and a closed edge takes the
whole closed curve. The intervals are listed in
`CadQueryConverter.unsaved_spline_intervals`; an edge whose ends are not found
this way is refused with `geometry.spline_parameter_unsupported`.

## Tolerant topology

`tvertex-vertex`, `tedge-edge` and `tcoedge-coedge` records stay raw.
`NativeModel.tolerant_boundary()` reads their layout in text and binary; the
converter checks every saved value against measured geometry as described in
[tolerant trims](tolerant-trims.md).

| Save formats | Vertex | Edge | Coedge |
| --- | --- | --- | --- |
| 500 to 700, ACIS 1100 and later, ShapeManager 20800 to 21700 | vertex fields, one tolerance | edge fields, one tolerance | coedge fields, two parameters |
| ShapeManager 21800 to 22400 | vertex fields, three tolerances | edge fields, tolerance, serializer version | coedge fields, two parameters, curve reference, selector and an optional inline curve |
| ShapeManager 22500 and later | as above, and a change counter | as above, and a change counter | as above, and a change counter |

In the first layout the single vertex tolerance is returned as the last of
the three saved scalars with the other two unset (`-1`), and the serializer
version of an edge is 0. ACIS 1100 and later write the bounding box of the
edge between its fields and its tolerance. ShapeManager 21500 to 21700 may
name a separate curve record after the two parameters of a coedge. The change
counter is any non-negative integer and is not interpreted. Format 400 has no
tolerant layout.

## Diagnostics

`SatModel.diagnostics` (and `as_acis_model().diagnostics`) lists what the
reader accepted without decoding or verifying. None of them is an error.

| Code | Meaning |
| --- | --- |
| `version.unverified` | The save format lies in a supported band but was not read from a file before |
| `units.unset` | The header declares no length unit |
| `sat.history_opaque` | A history section follows the records and is not decoded |
| `sat.trailing_data` | Data follows the end marker and is not decoded |

Byte ranges are given in the domain named by the `source_id` argument of
`parse_sat_model()` and `parse_sat()`.

## Limits and errors

Default limits are 256 MiB of input, 4,000,000 records, 64,000,000 tokens,
16 MiB strings, and subtype depth 64.

| Error | Raised for |
| --- | --- |
| `SatParseError` | A malformed header, an unterminated record, a malformed reference or counted string, a save format outside the bands, binary input, an exceeded limit |
| `SatGraphError` (a `SatParseError`) | A record without its attribute reference or entity id, a wrong sequence number, a reference outside the records |
| `EntityDecodeError` (a `SatGraphError`) | A supported record that does not match the layout of its save format |

Inspect the diagnostics even when parsing succeeds, then handle conversion
failures as described in [usage](usage.md). The readers and the converter are
measured on the [corpus bench](../corpus/README.md#bench).

For Rust integrations, use [acis-core](../crates/acis-core/README.md).
See [third-party notices](../THIRD_PARTY_NOTICES.md) for the format references.
