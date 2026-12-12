"""Typed decoding of the supported ACIS entity records of SAT data.

The record layouts are those of the Rust reader in ``acis-core``, which reads
the text and the binary form with the same code and one table of save formats.
This module keeps the Python model types, the SAT model and the error class.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import overload

from . import _native
from .model import (
    AcisContainer,
    AcisDiagnostic,
    AcisMetadata,
    AcisModel,
    BodyEntity,
    CoedgeEntity,
    ConeSurfaceEntity,
    BSplineSurfaceEntity,
    BSplineCurveEntity,
    TorusSurfaceEntity,
    SphereSurfaceEntity,
    DecodedEntity,
    EdgeEntity,
    EllipseCurveEntity,
    FaceEntity,
    LoopEntity,
    LumpEntity,
    ModelEntity,
    ParameterRange,
    PlaneSurfaceEntity,
    PointEntity,
    ShellEntity,
    StraightCurveEntity,
    SupportedEntity,
    TransformEntity,
    Vec3,
    VertexEntity,
)
from .graph import RawEntity, SatEntityGraph, SatGraphError, parse_sat_graph
from .sat import SatHeader, _as_bytes, _call
from .tokens import CountedString, EntityRef, NULL_REF, SatToken

__all__ = [
    "AcisContainer",
    "AcisDiagnostic",
    "AcisMetadata",
    "AcisModel",
    "BSplineCurveEntity",
    "BSplineSurfaceEntity",
    "BodyEntity",
    "CoedgeEntity",
    "ConeSurfaceEntity",
    "CountedString",
    "DecodedEntity",
    "EdgeEntity",
    "EllipseCurveEntity",
    "EntityDecodeError",
    "EntityRef",
    "FaceEntity",
    "LoopEntity",
    "LumpEntity",
    "ModelEntity",
    "NULL_REF",
    "ParameterRange",
    "PlaneSurfaceEntity",
    "PointEntity",
    "RawEntity",
    "SUPPORTED_ENTITY_TYPES",
    "SatEntityGraph",
    "SatGraphError",
    "SatModel",
    "SatToken",
    "ShellEntity",
    "SphereSurfaceEntity",
    "StraightCurveEntity",
    "SupportedEntity",
    "TorusSurfaceEntity",
    "TransformEntity",
    "Vec3",
    "VertexEntity",
    "decode_entity",
    "decode_sat_model",
    "parse_sat_graph",
    "parse_sat_model",
]


class EntityDecodeError(SatGraphError):
    """Raised when a supported entity does not match its expected SAT schema."""


#: Record types that are decoded into typed entities; every other record, and
#: a spline outside the explicit profile, stays a ``RawEntity``.
SUPPORTED_ENTITY_TYPES = frozenset(_native.SAT_ENTITY_TYPES)


def decode_entity(graph: SatEntityGraph, raw: RawEntity) -> ModelEntity:
    """Decode a supported entity, preserving unsupported records as-is.

    A record of a supported type that does not match the layout of the save
    format raises :class:`EntityDecodeError` naming the record and the token.
    """

    decoded = _call(_native.sat_entity, raw, graph.header.save_version)
    if isinstance(decoded, RawEntity):
        return raw
    return replace(decoded, raw=raw)


@dataclass(frozen=True, slots=True)
class SatModel:
    graph: SatEntityGraph
    entities: tuple[ModelEntity, ...]
    #: Facts about the stream that are not errors: a save format that was not
    #: read from a file before (``version.unverified``), an unset length unit
    #: (``units.unset``), a history section that is not decoded
    #: (``sat.history_opaque``) and data after the end marker
    #: (``sat.trailing_data``).
    diagnostics: tuple[AcisDiagnostic, ...] = ()

    @property
    def metadata(self) -> AcisMetadata:
        """Expose source facts without requiring consumers to read SAT headers."""
        header = self.graph.header
        return AcisMetadata(
            units_mm=header.units_mm,
            resabs=header.resabs,
            resnor=header.resnor,
            container=AcisContainer.SAT,
            save_version=header.save_version,
            product_id=header.product_id,
            modeler_version=header.modeler_version,
            creation_date=header.creation_date,
        )

    def as_acis_model(self) -> AcisModel:
        """Share decoded entities and original record attachments without reparsing."""
        return AcisModel(self.metadata, self.entities, self.diagnostics)

    def __len__(self) -> int:
        return len(self.entities)

    @overload
    def resolve(self, reference: EntityRef) -> ModelEntity | None: ...

    @overload
    def resolve(self, reference: int) -> ModelEntity: ...

    def resolve(self, reference: EntityRef | int) -> ModelEntity | None:
        index = reference.index if isinstance(reference, EntityRef) else reference
        if index == -1:
            return None
        self.graph.resolve(index)
        return self.entities[index]

    def bodies(self) -> tuple[BodyEntity, ...]:
        return tuple(
            entity for entity in self.entities if isinstance(entity, BodyEntity)
        )


def decode_sat_model(graph: SatEntityGraph) -> SatModel:
    """Decode all currently supported entities in a validated graph."""

    return SatModel(
        graph,
        tuple(decode_entity(graph, entity) for entity in graph.entities),
        graph.diagnostics,
    )


def parse_sat_model(data: str | bytes, *, source_id: str = "sat-input") -> SatModel:
    """Parse SAT data through framing, graph validation, and typed decoding.

    Malformed data raises :class:`~cq_acis.sat.SatParseError` or one of its
    subclasses.  A save format inside the supported bands that was not read
    from a file before is read with the layouts of its neighbours and marked
    in ``diagnostics``; byte ranges there are in the domain ``source_id``.
    """

    header, entities, diagnostics, _ = _call(
        _native.parse_sat_model, _as_bytes(data), source_id
    )
    graph = SatEntityGraph(
        SatHeader(*header),
        tuple(
            entity if isinstance(entity, RawEntity) else entity.raw
            for entity in entities
        ),
        diagnostics,
    )
    return SatModel(graph, entities, diagnostics)
