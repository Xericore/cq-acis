# SAB / ASM support

`parse_sab_model(data, source_id=...)` accepts binary bytes and returns an
`AcisModel`. Use `convert_model()` or `to_cadquery()` on the result to attempt
shape conversion; see [usage](usage.md).

## Accepted profiles

| Container | Accepted save versions | Coverage limitation |
| --- | --- | --- |
| ACIS BinaryFile, 4-byte words | 20800, 21800 | Includes 20800 payloads from AutoCAD 2004-format DWG solids |
| ASM BinaryFile4 | 22000, 22200, 22300, 22400, 22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200 | Version acceptance does not imply support for all geometry layouts |
| ASM BinaryFile8 | Same ASM versions as above | Synthetic framing coverage only; no native eight-byte fixture validated |

These are exact save-format numbers, not Inventor product release ranges.
Every input must also satisfy the supported record grammar and reference
requirements. Other signatures or save versions raise `ValueError`.
The ASM numbers run in steps of 100, but a number is accepted only after a file
with it has been read: 22100 is refused. The list is
`acis_core::sab::ASM_SAVE_VERSIONS`; 22200, 22500, 22800 and 23000 were added
in 0.4.3, and 22400 (written by Autodesk Fusion) after it.

Typed records include body, lump, shell, face, loop, coedge, edge, vertex,
point, straight, ellipse, plane, cone/cylinder, sphere, torus, and transform.
A transform is accepted both as the SAT-style text of 16 fields and as the
ASM binary form (three row vectors, the translation, the scale and the
rotate/reflect/shear flags) that Inventor's embedded ASM 22000 writes.
Names with `-curve` and `-surface` suffixes are accepted. Unknown entities,
attributes, and unfamiliar layouts remain `RawEntity`; schema limitations are
reported with `sab.entity_schema_unsupported`. See [geometry support](geometry-support.md)
for conversion and explicit NURBS profiles.

## String values

Record and subtype identifiers and the header strings must be UTF-8. A string
value inside a record is written in the code page of the machine that saved the
file, so a note or a name typed in Japanese, for example, is not UTF-8. Since
0.4.3 such a value no longer rejects the file. It is kept as the bytes of its
whole token (tag, length and text) in `RawEntity.values`, where a decoded string
would be, and the model carries one `sab.string_not_utf8` diagnostic with the
number of such values. No encoding is guessed, and a value kept this way is
never read as one of the format's own keywords. The record's `raw_data` is
unchanged. The size limit for strings applies to these values as well.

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
