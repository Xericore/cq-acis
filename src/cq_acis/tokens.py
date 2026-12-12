"""Schema-independent tokenization of ACIS SAT entity records."""

from __future__ import annotations

from typing import TypeAlias

from .model import CountedString, EntityRef, NULL_REF
from .sat import SatParseError, _call


SatToken: TypeAlias = EntityRef | CountedString | int | float | str

__all__ = [
    "CountedString",
    "EntityRef",
    "NULL_REF",
    "SatParseError",
    "SatToken",
    "tokenize_record",
]


def tokenize_record(text: str) -> tuple[SatToken, ...]:
    """Tokenize one record body, preserving explicit counted strings.

    ``$n`` is a reference, ``@n`` starts a counted string of ``n`` characters,
    and ``{`` and ``}`` are tokens of their own even without whitespace.
    Strings of save formats before 700 have no lexical marker and remain an
    integer length token followed by ordinary word tokens; the record layouts
    interpret those pairs later.
    """

    from . import _native

    return _call(_native.sat_tokens, text)
