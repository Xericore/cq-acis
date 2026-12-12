"""Container detection, header and record framing of ASCII ACIS SAT data.

The reader itself is the Rust one in ``acis-core`` (the same code reads the
binary form); this module keeps the Python types and error classes.  Framing
stops before entity-specific fields and preserves every record verbatim.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterator

from .model import AcisContainer, AcisDiagnostic, SatRecord


class SatParseError(ValueError):
    """Raised when SAT container framing is malformed or incomplete."""


@dataclass(frozen=True, slots=True)
class SatHeader:
    save_version: int
    declared_record_count: int
    declared_entity_count: int
    history_flag: int
    product_id: str | None
    modeler_version: str | None
    creation_date: str | None
    #: Millimetres per length unit; ``None`` when the header stores no unit
    #: (save formats below 200) or declares it unset (see ``scale``).
    units_mm: float | None
    resabs: float | None
    resnor: float | None
    line_count: int
    data_offset: int
    #: The stored unit field as written; -1 means that the writer set no unit.
    scale: float | None = None
    #: The string of the header extension line of later ACIS formats.
    extension: str | None = None


@dataclass(frozen=True, slots=True)
class SatDocument:
    header: SatHeader
    records: tuple[SatRecord, ...]
    has_end_marker: bool
    #: What the header and the framing say about the stream: an unverified
    #: save format, an unset unit, a history section, data after the end.
    diagnostics: tuple[AcisDiagnostic, ...] = ()


_SAT_PREFIX_RE = re.compile(rb"^\s*\d+\s+-?\d+\s+-?\d+\s+-?\d+(?:\s|$)")
_STAGES = ("framing", "graph", "decode")


def _as_bytes(data: str | bytes) -> bytes:
    """The bytes of a SAT input.

    Text is read as Latin-1, one character per byte, so offsets and counted
    string lengths are those of the text.  A character outside Latin-1 has no
    byte and is read as ``?``; pass the bytes of the file to keep such strings.
    """

    if isinstance(data, str):
        return data.encode("latin-1", errors="replace")
    return bytes(data)


def _call(function, *arguments):
    """Call the native reader and raise its refusals as this package's errors."""

    try:
        return function(*arguments)
    except ValueError as error:
        details = error.args
        if (
            type(error) is not ValueError
            or len(details) != 2
            or details[0] not in _STAGES
        ):
            raise
        stage, message = details
    if stage == "framing":
        raise SatParseError(message)
    from .graph import SatGraphError

    if stage == "graph":
        raise SatGraphError(message)
    from .entities import EntityDecodeError

    raise EntityDecodeError(message)


def detect_container(data: str | bytes) -> AcisContainer:
    """Detect ASCII SAT, ACIS-prefixed SAB, or ASM-prefixed SAB data."""

    if isinstance(data, str):
        prefix = data[:256].encode("latin-1", errors="replace")
    else:
        prefix = bytes(data[:256])
    if prefix.startswith(b"ACIS BinaryFile"):
        return AcisContainer.SAB
    if prefix.startswith(b"ASM BinaryFile"):
        return AcisContainer.ASM_SAB
    if _SAT_PREFIX_RE.match(prefix):
        return AcisContainer.SAT
    raise SatParseError("data does not start with a recognized SAT/SAB header")


def parse_sat_header(data: str | bytes) -> SatHeader:
    """Parse the header: one line before save format 200, three lines after.

    The strings of the second line are counted, with or without ``@``; the
    unit may be unset (-1); later ACIS formats add an extension line.
    """

    from . import _native

    if detect_container(data) is not AcisContainer.SAT:
        raise SatParseError("expected an ASCII SAT container")
    return SatHeader(*_call(_native.sat_header, _as_bytes(data)))


def parse_sat(data: str | bytes, *, source_id: str = "sat-input") -> SatDocument:
    """Parse the SAT header and frame all records without decoding fields.

    A record ends with a ``#`` that stands alone; a ``#`` inside a word or a
    counted string is data.  The end marker is optional.  A history section
    and data after the end marker are not framed; ``diagnostics`` names them
    with byte ranges in the domain ``source_id``.
    """

    from . import _native

    header, records, has_end_marker, diagnostics = _call(
        _native.sat_frame, _as_bytes(data), source_id
    )
    return SatDocument(SatHeader(*header), records, has_end_marker, diagnostics)


def iter_sat_records(data: str | bytes) -> Iterator[SatRecord]:
    """Iterate framed SAT records."""

    yield from parse_sat(data).records
