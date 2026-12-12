# SAB / ASM support

`parse_sab_model(data, source_id=...)` accepts binary bytes and returns an
`AcisModel`. Use `convert_model()` or `to_cadquery()` on the result to attempt
shape conversion; see [usage](usage.md).

## Accepted profiles

| Container | Save versions that are read | Read from files | Coverage limitation |
| --- | --- | --- | --- |
| ACIS BinaryFile, 4-byte words | 400 to 1099 | 400, 700 | The formats of ACIS 4.0 and 7.0: no `asmheader` record, and no entity id or pattern before 700 |
| ACIS BinaryFile, 4-byte words | 20800 to 21999 | 20800, 21200, 21500, 21800 | The data of solids, regions and surfaces in AutoCAD drawings; see [below](#data-of-drawing-entities) |
| ASM BinaryFile4 | 22000 to 29999 | 22000, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200 | Version acceptance does not imply support for all geometry layouts |
| ASM BinaryFile8 | Same ASM versions as above | 23200 | Synthetic framing coverage only; no native eight-byte fixture is part of the tests |

These are save-format numbers, not Inventor product release ranges.
Every input must also satisfy the supported record grammar and reference
requirements. Other signatures, and save versions outside these bands, raise
`ValueError`; the binary form of ACIS 11 and later (1100 to 9999) is not read.

Since 0.4.8 a number inside a band that was not read from a file before is
read with the layouts of its band, and the model carries a
`version.unverified` diagnostic that names it. Before, such a number was
refused. The lists are `acis_core::sab::SAB_SAVE_VERSIONS` and
`acis_core::sab::ASM_SAVE_VERSIONS`. The record layouts and the table of save
formats are shared with the [text reader](sat-support.md).

A header whose length unit is `-1` declares none. Since 0.4.8
`AcisMetadata.units_mm` is then `None` and the model carries a `units.unset`
diagnostic, as for text; before, the number was kept as the unit and every
body was refused for it.

Typed records include body, lump, shell, face, loop, coedge, edge, vertex,
point, straight, ellipse, plane, cone/cylinder, sphere, torus, and transform.
A transform is accepted both as the SAT-style text of 16 fields and as the
ASM binary form (three row vectors, the translation, the scale and the
rotate/reflect/shear flags) that Inventor's embedded ASM 22000 writes.
Names with `-curve` and `-surface` suffixes are accepted. Unknown entities,
attributes, and unfamiliar layouts remain `RawEntity`; schema limitations are
reported with `sab.entity_schema_unsupported`. See [geometry support](geometry-support.md)
for conversion and explicit NURBS profiles.

## Data of drawing entities

AutoCAD stores the shape of a 3DSOLID, REGION, BODY or surface entity as ACIS
data in the save version of the drawing format:

| Drawing format | Save version | In a DWG file | In a DXF file |
| --- | --- | --- | --- |
| 2004 | 20800 | binary | text |
| 2007 | 21200 | binary | text |
| 2010 | 21500 | binary | text |
| 2013 and later | 21800, 22300 | binary | binary |

21200 and 21500 were added in 0.4.7. Two records differ between these
versions: a `vertex` has a flag in front of its point from 21200 on, and a
`coedge` has a selector in front of its pcurve from 21800 on.
`parse_sat_model` reads the same fields in the text form, so the text of a
DXF entity of the 2007 and 2010 formats is decoded as well. Other applications
can store other versions in a drawing, including the binary form of ACIS 4.0
and 7.0; a version outside the bands above is refused.

This package reads the data only. Taking it out of a drawing, which includes
undoing the character substitution of the text in a DXF file, is left to a
DWG or DXF reader. A region or a surface is a body whose faces enclose no
volume; see [faces of a body that is not a solid](usage.md#faces-of-a-body-that-is-not-a-solid).

## String values

Record and subtype identifiers must be UTF-8. A string value inside a record
is written in the code page of the machine that saved the file, so a note or
a name typed in Japanese, for example, is not UTF-8. Since 0.4.3 such a value
no longer rejects the file. It is kept as the bytes of its whole token (tag,
length and text) in `RawEntity.values`, where a decoded string would be, and
the model carries one `sab.string_not_utf8` diagnostic with the number of such
values. No encoding is guessed, and a value kept this way is never read as one
of the format's own keywords. The record's `raw_data` is unchanged. The size
limit for strings applies to these values as well.

The three header strings (product, modeler and date) are written the same
way. Since 0.4.8 a header string that is not UTF-8 no longer rejects the
file: its bytes are kept one to one, as the characters of Latin-1, in the
metadata, and it is counted in the same diagnostic.

## Source data and history

A binary `RawEntity` retains its exact record bytes in `raw_data` and a
`SourceSpan` in the byte domain named by `source_id`. Its `record` is `None`.
All source references in the active table must resolve within that table.

History beginning at a reserved history marker is retained as an opaque
`__opaque_sab_history__` attachment. Active references cannot resolve to that
attachment. Its contents and terminal framing are not validated or replayed,
so corruption confined to the history suffix is not detected. Parsing describes
only the stored table; it does not establish the current Inventor feature,
history, or Model State result. Retained bytes alone do not prove decoded
geometry or complete conversion.

Inventor `.ipt` and other container files must be extracted separately before
passing SAT/SAB data to this API. This package does not implement Inventor
container extraction.

## Parser limits and errors

Default limits are 64 MiB of input, 500,000 records including a history
attachment, 4,000,000 tokens, 4 MiB strings, and subtype depth 64.
Unknown tags, truncated active records, invalid references, unbalanced subtypes,
and limit violations raise errors. Inspect model diagnostics even when parsing
succeeds, then handle conversion failures as described in [usage](usage.md).

For Rust integrations, use [acis-core](../crates/acis-core/README.md) and the
[Python bridge](../crates/acis-py-bridge/README.md).
See [third-party notices](../THIRD_PARTY_NOTICES.md) for attribution.
