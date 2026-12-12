"""Low-level SAT entities and validated record-reference graphs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import overload

from .model import AcisDiagnostic, RawEntity
from .sat import SatDocument, SatHeader, SatParseError, SatRecord, _call, parse_sat
from .tokens import EntityRef, SatToken, tokenize_record

__all__ = [
    "EntityRef",
    "RawEntity",
    "SatDocument",
    "SatEntityGraph",
    "SatGraphError",
    "SatHeader",
    "SatParseError",
    "SatRecord",
    "SatToken",
    "build_entity_graph",
    "parse_sat_graph",
    "tokenize_record",
]


class SatGraphError(SatParseError):
    """Raised when SAT records do not form a valid reference graph."""


@dataclass(frozen=True, slots=True)
class SatEntityGraph:
    header: SatHeader
    entities: tuple[RawEntity, ...]
    #: The diagnostics of the framed document this graph was built from.
    diagnostics: tuple[AcisDiagnostic, ...] = ()

    def __len__(self) -> int:
        return len(self.entities)

    @overload
    def resolve(self, reference: EntityRef) -> RawEntity | None: ...

    @overload
    def resolve(self, reference: int) -> RawEntity: ...

    def resolve(self, reference: EntityRef | int) -> RawEntity | None:
        index = reference.index if isinstance(reference, EntityRef) else reference
        if index == -1:
            return None
        if index < 0 or index >= len(self.entities):
            raise SatGraphError(
                f"SAT reference ${index} is outside 0..{len(self.entities) - 1}"
            )
        return self.entities[index]

    def bodies(self) -> tuple[RawEntity, ...]:
        return tuple(entity for entity in self.entities if entity.type_name == "body")

    def referenced_by(self, reference: EntityRef | int) -> tuple[RawEntity, ...]:
        target = reference.index if isinstance(reference, EntityRef) else reference
        return tuple(
            entity
            for entity in self.entities
            if any(item.index == target for item in entity.references())
        )


def build_entity_graph(document: SatDocument) -> SatEntityGraph:
    """Build and validate the zero-based pointer graph of a parsed SAT file.

    A record starts with its optional sequence number, its type name and its
    attribute reference; from save format 700 on an entity id follows.
    """

    from . import _native

    version = document.header.save_version
    entities: list[RawEntity] = []
    for index, record in enumerate(document.records):
        attributes, entity_id, values = _call(
            _native.sat_record_fields, record, index, version
        )
        entities.append(
            RawEntity(
                index=index,
                type_name=record.entity_type,
                attributes=attributes,
                entity_id=entity_id,
                values=values,
                record=record,
            )
        )

    graph = SatEntityGraph(document.header, tuple(entities), document.diagnostics)
    for entity in graph.entities:
        for reference in entity.references():
            graph.resolve(reference)
    return graph


def parse_sat_graph(data: str | bytes) -> SatEntityGraph:
    """Parse SAT framing and return its validated raw entity graph."""

    return build_entity_graph(parse_sat(data))
