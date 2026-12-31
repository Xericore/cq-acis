"""Conversion of the supported analytic ACIS subset into CadQuery shapes."""

from __future__ import annotations

import math
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING, TypeVar

from ._native import NativeModel
from .model import (
    AcisModelView,
    BodyEntity,
    ConeSurfaceEntity,
    BSplineSurfaceEntity,
    BSplineCurveEntity,
    TorusSurfaceEntity,
    SphereSurfaceEntity,
    CoedgeEntity,
    DecodedEntity,
    EdgeEntity,
    EntityRef,
    EllipseCurveEntity,
    FaceEntity,
    LoopEntity,
    LumpEntity,
    PlaneSurfaceEntity,
    PointEntity,
    RawEntity,
    ShellEntity,
    StraightCurveEntity,
    TransformEntity,
    Vec3,
    VertexEntity,
)
from ._retraced_edges import ReducedLoop, kept_lines, seam_meets_a_line

if TYPE_CHECKING:
    import cadquery as cq

# Points checked along each edge of a planar boundary, ends included.
_PLANE_BOUNDARY_SAMPLES = 8


class CadQueryDependencyError(ImportError):
    """Raised when the optional CadQuery conversion dependency is unavailable."""


class CadQueryConversionError(RuntimeError):
    """A classified conversion failure; unsupported geometry is never dropped."""

    def __init__(self, message: str, *, code: str = "geometry.conversion_failed"):
        super().__init__(message)
        self.code = code


@dataclass(frozen=True, slots=True)
class BodyFaces:
    """The faces of one body, converted one at a time and not sewn.

    ``shape`` is a Compound of the faces that could be built. ``faces`` holds
    the entity indices of their source faces, in the order of the faces of the
    compound. ``failures`` holds, for every face that could not be built, its
    entity index and the conversion error.
    """

    shape: object
    faces: tuple[int, ...]
    failures: tuple[tuple[int, CadQueryConversionError], ...]


EntityT = TypeVar("EntityT", bound=DecodedEntity)


@dataclass(frozen=True, slots=True)
class _Placement:
    transform: TransformEntity | None
    unit_scale: float

    @property
    def orientation_sign(self) -> float:
        if self.transform is None or self.transform.linear_determinant > 0.0:
            return 1.0
        return -1.0

    @property
    def preserves_circles(self) -> bool:
        if self.transform is None:
            return True
        if self.transform.sheared:
            return False
        basis = [self.transform.transform_vector(v) for v in
                 (Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 1))]
        size = basis[0].magnitude
        return size > 0 and all(math.isclose(v.magnitude, size, rel_tol=1e-9)
                                for v in basis) and all(
            abs(basis[i].dot(basis[j])) <= 1e-9 * size * size
            for i in range(3) for j in range(i))

    def vector(self, vector: Vec3) -> Vec3:
        transformed = (
            self.transform.transform_vector(vector) if self.transform else vector
        )
        return transformed * self.unit_scale

    def oriented_direction(self, vector: Vec3) -> Vec3:
        return self.vector(vector).normalized() * self.orientation_sign

    def point_vector(self, point: Vec3) -> Vec3:
        transformed = self.transform.transform_point(point) if self.transform else point
        return transformed * self.unit_scale

    def point(self, point: Vec3) -> tuple[float, float, float]:
        transformed = self.point_vector(point)
        return transformed.x, transformed.y, transformed.z


@dataclass(frozen=True, slots=True)
class _CylinderGeometry:
    surface: object
    center: Vec3
    axis: Vec3
    x_direction: Vec3
    y_direction: Vec3
    radius: float
    tolerance: float

    def uv(self, point: Vec3) -> tuple[float, float]:
        relative = point - self.center
        u_parameter = math.atan2(
            relative.dot(self.y_direction), relative.dot(self.x_direction)
        )
        v_parameter = relative.dot(self.axis)
        radial = relative - self.axis * v_parameter
        if not math.isclose(
            radial.magnitude,
            self.radius,
            abs_tol=self.tolerance * 10.0,
            rel_tol=1e-9,
        ):
            raise CadQueryConversionError(
                "cylinder boundary point is not on the decoded surface"
            )
        return u_parameter, v_parameter


@dataclass(frozen=True, slots=True)
class _ConeGeometry(_CylinderGeometry):
    sin_half_angle: float
    cos_half_angle: float
    reference_radius: float
    # How far a boundary sample may lie off the surface (mm); see _on_surface_allowance.
    on_surface_allowance: float = 0.0

    def uv(self, point: Vec3) -> tuple[float, float]:
        relative = point - self.center
        if abs(self.cos_half_angle) <= 1e-12:
            raise CadQueryConversionError("cone surface has no axial parameter")
        v_parameter = relative.dot(self.axis)
        radial = relative - self.axis * v_parameter
        slope = self.sin_half_angle / self.cos_half_angle
        expected_radius = self.reference_radius + v_parameter * slope
        if expected_radius <= self.tolerance:
            raise CadQueryConversionError("cone boundary radius is not positive")
        if not math.isclose(
            radial.magnitude,
            expected_radius,
            abs_tol=max(self.tolerance * 10.0, self.on_surface_allowance),
            rel_tol=1e-9,
        ):
            raise CadQueryConversionError(
                "cone boundary point is not on the decoded surface"
            )
        u_parameter = math.atan2(
            radial.dot(self.y_direction), radial.dot(self.x_direction)
        )
        return u_parameter, v_parameter / self.cos_half_angle


@dataclass(frozen=True, slots=True)
class _EllipseCylinderGeometry(_CylinderGeometry):
    minor_radius: float

    def uv(self, point: Vec3) -> tuple[float, float]:
        relative = point - self.center
        x = relative.dot(self.x_direction) / self.radius
        y = relative.dot(self.y_direction) / self.minor_radius
        u, v = math.atan2(y, x), relative.dot(self.axis)
        actual = self.surface.Value(u, v)
        if (Vec3(actual.X(), actual.Y(), actual.Z()) - point).magnitude > 10 * self.tolerance:
            raise CadQueryConversionError("elliptical cylinder boundary is off surface", code="geometry.pcurve_mismatch")
        return u, v


@dataclass(frozen=True, slots=True)
class _SphereGeometry(_CylinderGeometry):
    def uv(self, point: Vec3) -> tuple[float, float]:
        relative = point - self.center
        if abs(relative.magnitude - self.radius) > self.tolerance * 10:
            raise CadQueryConversionError("sphere boundary is off surface", code="geometry.pcurve_mismatch")
        x, y, z = (relative.dot(d) for d in (self.x_direction, self.y_direction, self.axis))
        if math.hypot(x, y) <= self.tolerance:
            raise CadQueryConversionError("sphere pole requires a degenerate pcurve", code="geometry.singular_pcurve_unsupported")
        return math.atan2(y, x), math.atan2(z, math.hypot(x, y))


@dataclass(frozen=True, slots=True)
class _TorusGeometry(_CylinderGeometry):
    minor_radius: float
    # Largest latitude of the outer branch of a spindle torus, whose chart is
    # bounded by it on both sides; ``None`` for a ring torus.
    latitude_limit: float | None = None
    # How far a boundary sample may lie off the surface (mm); see _on_surface_allowance.
    on_surface_allowance: float = 0.0

    def uv(self, point: Vec3) -> tuple[float, float]:
        relative = point - self.center
        x, y, z = (relative.dot(d) for d in (self.x_direction, self.y_direction, self.axis))
        radial = math.hypot(x, y) - self.radius
        if abs(math.hypot(radial, z) - self.minor_radius) > max(self.tolerance * 10, self.on_surface_allowance):
            raise CadQueryConversionError("torus boundary is off surface", code="geometry.pcurve_mismatch")
        return math.atan2(y, x), math.atan2(z, radial)


def _load_cadquery():
    try:
        import cadquery as cq
    except ImportError as error:
        raise CadQueryDependencyError(
            "CadQuery conversion requires the optional dependency; "
            "install cq-acis[cadquery]"
        ) from error
    return cq


def _load_occt_shapes():
    """The OCCT-only wrappers; they need ``OCP`` (cq-acis[occt]) but not CadQuery."""
    try:
        from . import _occt_shapes
    except ImportError as error:
        raise CadQueryDependencyError(
            "OCCT conversion requires the optional dependency; "
            "install cq-acis[occt] or cq-acis[cadquery]"
        ) from error
    return _occt_shapes


BACKENDS = ("auto", "cadquery", "occt")
# Boundaries of a face on a stored fit are accepted within this multiple of
# the fit tolerance saved with it (plus the model tolerance).
_STORED_FIT_MARGIN = 3.0
# OCCT's BRepBuilderAPI_Sewing sews at this tolerance (mm) unless told otherwise.
_DEFAULT_SEWING_TOLERANCE = 1.0e-6
# Largest tolerance (mm) of tolerant edges at which an open shell is sewn again.
_TOLERANT_SEWING_LIMIT = 1.0e-2
# Distance (mm) below which OCCT takes two points for one (Precision::Confusion).
_VERTEX_PRECISION = 1.0e-7
# Distance (mm) within which a boundary sample of a cone or torus face counts as on the surface when ten
# times the model tolerance is smaller. Placed geometry is in mm (placements apply units_mm), so the bound
# holds in any model unit. It widens only that point-on-surface acceptance: the model tolerance, the
# isocurve selection and every built face, edge and vertex tolerance stay as they are.
_ON_SURFACE_ALLOWANCE_MM = 1.0e-3
# UV samples per boundary edge when the wires of a face on a periodic support
# are compared; the comparison only orders the wires and counts whole periods.
_PATCH_SAMPLES = 16
# Points of a full source circle measured against the isocircle that replaces it, beside the kernel's search.
_BAND_RIM_SAMPLES = 128


def _load_backend(backend: str):
    """Return ``(namespace, name)`` for the shape backend.

    ``"cadquery"`` returns the ``cadquery`` module and produces CadQuery shapes.
    ``"occt"`` returns the bare-OCP wrappers of :mod:`cq_acis._occt_shapes`,
    whose ``wrapped`` attribute is the ``TopoDS_Shape``. ``"auto"`` prefers
    CadQuery when it is installed and otherwise falls back to OCCT.
    """
    if backend == "cadquery":
        return _load_cadquery(), "cadquery"
    if backend == "occt":
        return _load_occt_shapes(), "occt"
    if backend == "auto":
        try:
            return _load_cadquery(), "cadquery"
        except CadQueryDependencyError:
            try:
                return _load_occt_shapes(), "occt"
            except CadQueryDependencyError as error:
                raise CadQueryDependencyError(
                    "Shape conversion requires an optional dependency; "
                    "install cq-acis[cadquery] or cq-acis[occt]"
                ) from error
    raise ValueError(f"unknown backend {backend!r}; expected one of {BACKENDS}")


class _ReseatRefused(Exception):
    """A seam re-seat that is not proven safe; the heal result is kept and the reason recorded."""


class CadQueryConverter:
    """Build exact analytic B-reps from a shared ACIS model.

    ``backend`` selects the shape wrappers: ``"cadquery"`` builds CadQuery
    shapes, ``"occt"`` builds bare OCCT shapes (``.wrapped`` is the
    ``TopoDS_Shape``) without importing CadQuery, and ``"auto"`` (default) uses
    CadQuery when installed and OCCT otherwise. The geometry that is accepted
    and the checks that are applied do not depend on the backend.

    ``stored_fit_margin`` scales only the allowance for trims on or of a stored fit.
    Larger values opt into approximate geometry; exact trims keep their usual checks.

    ``avoid_pinched_seams`` is for a caller that could not tessellate the result. The repair of a face bounded by
    stored fits can leave the chart seam in a vertex of a hole; the source indices of such faces are always in
    ``pinched_seam_faces``. They are valid and most of them tessellate well, so they are kept by default. With this
    option each of them gets a seam clear of its holes, if that seam qualifies.

    ``keep_contact_lines`` is for a caller that needs mesh nodes where two bodies of one shell touch along a line. A face
    that had to be built without such a line, because its boundary walks it out and straight back, is recorded in
    ``retraced_edge_faces`` with the line in ``contact_edges``. With this option the face keeps the line as an internal
    edge, if the face stays valid with it. It is off by default, because an exchange format can drop internal edges.
    """

    def __init__(self, model: AcisModelView, *, backend: str = "auto", stored_fit_margin: float = _STORED_FIT_MARGIN,
                 avoid_pinched_seams: bool = False, keep_contact_lines: bool = False):
        if type(stored_fit_margin) not in (int, float) or not 0.0 < stored_fit_margin <= 64.0:
            raise ValueError("stored_fit_margin must be a finite number in (0, 64]")
        self._stored_fit_margin = stored_fit_margin
        # CadQuery walks the same references repeatedly. Materialize the Python
        # view once instead of copying native entity fields on every lookup.
        if isinstance(model, NativeModel):
            model = model.to_model()
        self.model = model
        self.cq, self.backend = _load_backend(backend)
        unit_scale = model.metadata.units_mm or 1.0
        self.tolerance = (model.metadata.resabs or 1e-6) * unit_scale
        self.pcurve_max_deviation = 0.0
        self.pcurve_checks: list[dict] = []
        self.degenerate_edges: list[dict] = []
        self.analytic_trim_faces: list[dict] = []
        self.periodic_seam_faces: list[dict] = []
        self.periodic_patch_faces: list[dict] = []
        self.knot_period_faces: list[dict] = []
        # Spline faces built from an outer loop that the source does not list first (_bspline_face_from_outer_loop).
        self.reordered_loop_faces: list[dict] = []
        self.revolution_hole_faces: list[dict] = []
        self.periodic_seam_refusals: list[dict] = []
        # Sphere faces rebuilt on a qualified chart of the same sphere (_sphere_charts), and refusals.
        self.sphere_chart_faces: list[dict] = []
        self.sphere_chart_refusals: list[dict] = []
        # Faces built without the edges their loops walk out and straight back (_retraced_edges), and refusals.
        self.retraced_edge_faces: list[dict] = []
        self.retraced_edge_refusals: list[dict] = []
        self._keep_contact_lines = keep_contact_lines
        self._deferred_periodic_seams: dict[int, dict] = {}
        self._avoid_pinched_seams = avoid_pinched_seams
        self.pinched_seam_faces: list[int] = []
        # The last edge built for each coedge (in the coedge sense), for the boundary sense check of its face.
        self._coedge_edges: dict[int, object] = {}
        self._loop_senses_kept = False
        self.cylinder_slit_faces: list[dict] = []
        self.shell_closure_checks: list[dict] = []
        self.tolerant_endpoints: list[dict] = []
        self.edge_vertex_seats: list[dict] = []  # see _seat_edge_vertices
        self.tolerant_boundaries: list[dict] = []
        self.bounded_surface_faces: list[dict] = []
        self.saved_pcurves: list[dict] = []
        self.unresolved_saved_pcurves: list[dict] = []
        # The surface whose parameters were last inverted, with its analysis.
        self._uv_inversion = None
        self.spindle_torus_faces: list[dict] = []
        self._spindle_charts = {}
        self.source_edge_tolerances: list[dict] = []
        self.supported_curve_checks: list[dict] = []
        self.spline_endpoint_failures: list[dict] = []
        self.unfinished_band_rims: list[dict] = []
        self.associated_pcurves: list[dict] = []
        self.plane_wire_orientations: list[dict] = []
        self.plane_resolution_faces: list[dict] = []
        # Source face index and the face that sewing made of it.
        self._sewn_faces: list[tuple[int, object]] = []
        self.resewn_shells: list[dict] = []
        self.inline_pcurves: list[dict] = []
        self.inline_reparameterizations: list[dict] = []
        self.saved_pcurve_reparameterizations: list[dict] = []
        self.tolerant_vertex_envelopes: list[dict] = []
        self._vertex_envelopes = {}
        self.tolerant_vertex_bounds: list[dict] = []
        self._saved_vertex_bounds = {}
        self._incidence = None
        # Views read by the layout-only reader of ASM 22400 to 23200.
        self._boundary_views: set[int] = set()
        self.tolerant_line_trims: list[dict] = []
        self.tolerant_pcurve_joins: list[dict] = []
        self._supported_curves = {}
        self._checked_supported_curves = set()
        self.resolved_subtypes: list[dict] = []
        self.approximations: list[dict] = []
        self.approximation_failures: dict[int, str] = {}
        self.approximated_face_repairs: list[dict] = []
        self.unsaved_spline_intervals: list[dict] = []
        self._unsaved_intervals = {}
        self._approximation_tolerances: dict[int, float] = {}
        self._approximation_closures: dict[int, tuple[int, int]] = {}
        self.subtype_failures: dict[int, str] = {}
        # Partner edges split at a FixMissingSeam seam vertex (_seam_junctions), and refusals.
        self.seam_junction_splits: list[dict] = []
        self.seam_junction_refusals: list[dict] = []
        # Shells split at a > 2-coedge source edge into body-consistent solids
        # (_nonmanifold_split), and refusals.
        self.nonmanifold_splits: list[dict] = []
        self.nonmanifold_split_refusals: list[dict] = []
        # Invalid faces, and faces of an invalid shell, whose self-touching wire was separated (_touching_wires).
        self.touching_wire_faces: list[dict] = []
        # Edges that sewing left without their range flag (_sewn_ranges).
        self.same_range_edges: list[dict] = []
        # Shells sewn again in source pairs at their four-coedge edges (_paired_rings), and refusals.
        self.paired_ring_shells: list[dict] = []
        self.paired_ring_refusals: list[dict] = []
        # Shells used as sewn although the kernel turned them inside out (_sewn_orientation).
        self.shells_as_sewn: list[dict] = []
        self._built_faces: dict[int, list] = {}  # source shell index: its (source index, converted face) pairs
        self._extension_native = None
        self._geometry_cache = {}
        self._topology_views = {}
        self.pcurve_count = 0

    def _native_extensions(self):
        if self._extension_native is None:
            self._extension_native = NativeModel.from_model(self.model)
        return self._extension_native

    def _text_model(self) -> bool:
        """Whether the model was read from text (SAT, SMT)."""
        from .model import AcisContainer
        return self.model.metadata.container is AcisContainer.SAT

    def _resolve_geometry(self, reference):
        entity = self.model.resolve(reference)
        if not isinstance(entity, RawEntity):
            return entity
        if entity.index not in self._geometry_cache:
            from .model import AcisModelError
            resolved = None
            try:
                resolved = self._native_extensions().resolve_subtype(reference)
            except AcisModelError as error:
                self.subtype_failures[entity.index] = str(error)
            supported = None
            if resolved is None:
                try:
                    supported = self._native_extensions().supported_curve(reference)
                except AcisModelError as error:
                    raise CadQueryConversionError(str(error), code='geometry.supported_curve_unsupported') from error
            if supported is not None:
                self._supported_curves[entity.index] = supported
            approximation = None
            if resolved is None and supported is None:
                approximation = self._stored_approximation(entity, reference)
            self._geometry_cache[entity.index] = (
                resolved.geometry if resolved else supported.curve if supported
                else approximation if approximation is not None else entity)
            if resolved:
                definition = resolved.definition
                self.resolved_subtypes.append({
                    'entity': entity.index, 'subtype': definition.index,
                    'definition_entity': definition.entity_index,
                    'definition_value_start': definition.value_start,
                    'definition_value_end': definition.value_end,
                })
        return self._geometry_cache[entity.index]

    def _stored_approximation(self, entity, reference):
        """Use the B-spline fit that ASM saved beside a procedural curve or surface.

        The fit is derived geometry: it differs from the source by up to its
        saved fit tolerance. Every use is recorded in ``approximations`` and
        widens the checks of the edges and faces that depend on it by that
        tolerance; exact geometry is never replaced by a fit.
        """
        from .model import AcisModelError
        try:
            stored = self._native_extensions().stored_approximation(reference)
        except AcisModelError as error:
            self.approximation_failures[entity.index] = str(error)
            return None
        if stored is None:
            return None
        geometry, kind, fit_tolerance, definition_entity, closure = stored
        unit_scale = self.model.metadata.units_mm or 1.0
        if self._text_model():
            resabs = self.model.metadata.resabs or 1e-6
            if NativeModel.stores_exact_spline(kind) and fit_tolerance <= resabs:
                # The record stores this spline itself, so it is the source
                # geometry and not a fit: it is not listed in
                # ``approximations``. A curve is still a general boundary of
                # the faces it bounds, and a periodic spline is trimmed in
                # its periodic parameter. Both use the constructions of faces
                # bounded by stored fits (the seam of the chart, the apex of
                # a cone inside its rim), held to the model resolution.
                if entity.type_name == 'intcurve-curve' or 2 in tuple(closure):
                    self._approximation_tolerances[entity.index] = resabs * unit_scale
                    self._approximation_closures[entity.index] = tuple(closure)
                return geometry
            # Text writes a fit tolerance of zero for some fits; the model
            # precision is the least a fit can differ by.
            fit_tolerance = max(fit_tolerance, resabs)
        self._approximation_tolerances[entity.index] = fit_tolerance * unit_scale
        self._approximation_closures[entity.index] = tuple(closure)
        self.approximations.append({
            'entity': entity.index, 'type': entity.type_name, 'subtype': kind,
            'fit_tolerance_source_units': fit_tolerance,
            'fit_tolerance_mm': fit_tolerance * unit_scale,
            'definition_entity': definition_entity,
            'code': 'geometry.approximated_from_stored_spline',
        })
        return geometry

    def _approximation_tolerance(self, geometry) -> float:
        """Fit tolerance in mm when ``geometry`` is a stored approximation, else 0."""
        index = getattr(geometry, 'index', None)
        return self._approximation_tolerances.get(index, 0.0)

    def _require(
        self,
        reference: EntityRef | int,
        expected_type: type[EntityT],
        *,
        context: str,
    ) -> EntityT:
        entity = self.model.resolve(reference)
        if isinstance(entity, RawEntity) and expected_type in (EdgeEntity, CoedgeEntity):
            from .extensions import TolerantEdge, TolerantCoedge
            view = self._tolerant_view(entity.index, context=context)
            if expected_type is EdgeEntity and isinstance(view, TolerantEdge):
                entity = view.edge
            elif expected_type is CoedgeEntity and isinstance(view, TolerantCoedge):
                entity = view.coedge
        if not isinstance(entity, expected_type):
            if entity is None:
                actual = "null"
            elif isinstance(entity, RawEntity):
                actual = entity.type_name
            else:
                actual = entity.raw.type_name
            raise CadQueryConversionError(
                f"{context}: expected {expected_type.__name__}, got {actual}",
                code="geometry.tolerant_topology_unsupported" if actual in
                ("tvertex-vertex", "tedge-edge", "tcoedge-coedge", "tolerant-vertex", "tolerant-edge", "tolerant-coedge")
                else "geometry.conversion_failed"
            )
        return entity

    def _tolerant_view(self, reference, *, context):
        from .model import AcisModelError
        index = reference.index if isinstance(reference, EntityRef) else reference
        if index not in self._topology_views:
            native = self._native_extensions()
            strict_error = None
            try:
                view = native.tolerant_topology(index)
            except AcisModelError as error:
                view, strict_error = None, error
            if view is None:
                # The record layout of ASM 22400 to 23200. It carries no
                # qualified inline view; saved scalars are checked where used.
                try:
                    view = native.tolerant_boundary(index)
                except AcisModelError as error:
                    raise CadQueryConversionError(
                        f"{context}: {strict_error or error}", code="geometry.tolerant_topology_unsupported"
                    ) from error
                if view is None and strict_error is not None:
                    raise CadQueryConversionError(
                        f"{context}: {strict_error}", code="geometry.tolerant_topology_unsupported"
                    ) from strict_error
                if view is not None:
                    self._boundary_views.add(index)
            self._topology_views[index] = view
        return self._topology_views[index]

    def _incident_edges(self) -> dict[int, tuple[int, ...]]:
        """Edges by the vertices they end at, tolerant edges included."""
        if self._incidence is None:
            from .extensions import TolerantEdge
            incidence: dict[int, list[int]] = {}
            for entity in self.model.entities:
                edge = entity
                if isinstance(entity, RawEntity) and entity.type_name == "tedge-edge":
                    try:
                        view = self._tolerant_view(entity.index, context="edge incidence")
                    except CadQueryConversionError:
                        continue
                    edge = view.edge if isinstance(view, TolerantEdge) else None
                if not isinstance(edge, EdgeEntity):
                    continue
                for vertex in {edge.start_vertex.index, edge.end_vertex.index}:
                    incidence.setdefault(vertex, []).append(entity.index)
            self._incidence = {vertex: tuple(edges) for vertex, edges in incidence.items()}
        return self._incidence

    def _vertex_bound(self, reference: EntityRef, placement: _Placement) -> float:
        """The checked bound of a tolerant source vertex in mm, else the model resolution."""
        from ._tolerant_vertices import saved_vertex_bound
        record = saved_vertex_bound(self, reference, placement)
        return self.tolerance if record is None else record["tolerance_mm"]

    def _place_tolerant_vertices(self, shape, edge, placement, within_resolution=False, own_bounds=None) -> None:
        """Put the ends of an edge on their tolerant source points, within the checked bounds.

        With ``within_resolution`` an end that is closer to its source point
        than the model resolution is put on it as well, when OCCT would not
        take the two for one point. ``own_bounds`` are the saved own
        tolerances of the edge's vertices (``_own_vertex_bounds``); an end
        seated within one of them is recorded in ``edge_vertex_seats`` with
        that bound and the seated point.
        """
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.gp import gp_Pnt
        own_bounds = own_bounds or {}
        references = (edge.start_vertex, edge.end_vertex)
        targets = [(placement.point_vector(self._vertex_location(v, context="tolerant source vertex")),
                    max(self._vertex_bound(v, placement), own_bounds.get(v.index, 0.0)), v) for v in references]
        vertices = shape.Vertices()
        closed = edge.start_vertex.index == edge.end_vertex.index
        if len(vertices) != (1 if closed else 2) or (
                not closed and (targets[0][0] - targets[1][0]).magnitude <= 2 * max(t[1] for t in targets)):
            raise CadQueryConversionError("ambiguous tolerant endpoint pairing", code="geometry.tolerant_endpoint_mismatch")
        builder = BRep_Builder()
        seats = []
        for vertex in vertices:
            point = Vec3(*vertex.Center().toTuple())
            target, bound, reference = min(targets, key=lambda item: (item[0] - point).magnitude)
            distance = (target - point).magnitude
            if distance > bound:
                raise CadQueryConversionError("tolerant endpoint exceeds its checked bound",
                                              code="geometry.tolerant_endpoint_mismatch")
            own = own_bounds.get(reference.index)
            if own is not None and own == bound and distance > self.tolerance:
                # Seated within the vertex's own saved tolerance: the vertex
                # tolerance covers the curve's own end and no more.
                limit = min(bound, max(distance + 64 * math.ulp(max(1., abs(target.x), abs(target.y),
                                                                     abs(target.z))),
                                       BRep_Tool.Tolerance_s(vertex.wrapped)))
                builder.UpdateVertex(vertex.wrapped, gp_Pnt(target.x, target.y, target.z), limit)
                seats.append({"edge": edge.index, "vertex": reference.index, "gap_mm": distance,
                              "tolerance_mm": limit, "bound_mm": bound, "point_mm": [target.x, target.y, target.z],
                              "method": "seat edge vertex on its tolerant source vertex within that "
                              "vertex's own saved tolerance; curve and parameters unchanged"})
            elif bound > self.tolerance or (within_resolution and distance > _VERTEX_PRECISION):
                builder.UpdateVertex(vertex.wrapped, gp_Pnt(target.x, target.y, target.z), bound)
                if bound <= self.tolerance:
                    seats.append({"edge": edge.index, "vertex": reference.index, "gap_mm": distance,
                                  "tolerance_mm": bound, "method": "seat edge vertex on tolerant source vertex "
                                  "within model resolution; curve and parameters unchanged"})
        self.edge_vertex_seats.extend(seats)

    def _own_vertex_bounds(self, edge, coedge, curve, placement) -> dict:
        """{vertex index: saved own tolerance in mm} of the tolerant vertices of an ordinary line or arc.

        Only an ordinary edge and coedge on an explicit line or ellipse may end
        within the own saved tolerance of a tolerant vertex (``own_tolerance``);
        a tolerant edge or coedge, and every other vertex, keep their bounds.
        """
        if (edge.raw.type_name != "edge" or coedge.raw.type_name != "coedge"
                or not isinstance(curve, (StraightCurveEntity, EllipseCurveEntity))):
            return {}
        from ._tolerant_vertices import own_tolerance
        bounds = {}
        for reference in (edge.start_vertex, edge.end_vertex):
            bound = own_tolerance(self, reference, placement)
            if bound is not None:
                bounds[reference.index] = bound
        return bounds

    def _linked_entities(
        self,
        start: EntityRef,
        expected_type: type[EntityT],
        next_attribute: str,
        *,
        context: str,
    ) -> tuple[EntityT, ...]:
        entities: list[EntityT] = []
        seen: set[int] = set()
        current = start
        while not current.is_null:
            if current.index in seen:
                raise CadQueryConversionError(
                    f"{context}: linked list cycles at ${current.index}"
                )
            seen.add(current.index)
            entity = self._require(current, expected_type, context=context)
            entities.append(entity)
            next_reference = getattr(entity, next_attribute)
            if not isinstance(next_reference, EntityRef):
                raise CadQueryConversionError(
                    f"{context}: {next_attribute} is not an entity reference"
                )
            current = next_reference
        return tuple(entities)

    def _coedges(self, loop: LoopEntity) -> tuple[CoedgeEntity, ...]:
        if isinstance(loop, ReducedLoop):
            return loop.coedges_left
        if loop.coedge.is_null:
            raise CadQueryConversionError(f"loop ${loop.index} has no coedge")

        coedges: list[CoedgeEntity] = []
        seen: set[int] = set()
        current = loop.coedge
        while True:
            if current.is_null:
                raise CadQueryConversionError(
                    f"loop ${loop.index} coedge chain ends before closing"
                )
            if current.index in seen:
                if current.index == loop.coedge.index:
                    break
                raise CadQueryConversionError(
                    f"loop ${loop.index} coedge chain cycles at ${current.index}"
                )
            seen.add(current.index)
            coedge = self._require(
                current, CoedgeEntity, context=f"loop ${loop.index}"
            )
            if coedge.loop.index != loop.index:
                raise CadQueryConversionError(
                    f"coedge ${coedge.index} belongs to loop ${coedge.loop.index}, "
                    f"not ${loop.index}"
                )
            coedges.append(coedge)
            current = coedge.next_coedge
        if any(c.index in self._topology_views for c in coedges):
            for previous, coedge in zip(coedges[-1:] + coedges[:-1], coedges):
                if coedge.previous_coedge.index != previous.index:
                    raise CadQueryConversionError(
                        f"loop ${loop.index}: inconsistent previous coedge",
                        code="geometry.tolerant_topology_mismatch")
        return tuple(coedges)

    def _body_placement(self, body: BodyEntity) -> _Placement:
        transform = None
        if not body.transform.is_null:
            transform = self._require(
                body.transform,
                TransformEntity,
                context=f"body ${body.index} transform",
            )
            if math.isclose(transform.linear_determinant, 0.0, abs_tol=1e-15):
                raise CadQueryConversionError(
                    f"body ${body.index}: transform is singular"
                )
        unit_scale = self.model.metadata.units_mm
        if unit_scale is None:
            unit_scale = 1.0
        if unit_scale <= 0.0:
            raise CadQueryConversionError(
                f"body ${body.index}: invalid millimetre unit scale {unit_scale}"
            )
        return _Placement(transform, unit_scale)

    def _vertex_location(self, reference: EntityRef, *, context: str) -> Vec3:
        from .extensions import TolerantVertex
        entity = self.model.resolve(reference)
        view = self._tolerant_view(reference, context=context) if isinstance(entity, RawEntity) else None
        vertex = view.vertex if isinstance(view, TolerantVertex) else self._require(reference, VertexEntity, context=context)
        point = self._require(
            vertex.point, PointEntity, context=f"vertex ${vertex.index}"
        )
        return point.location

    def _vertex_point(
        self, reference: EntityRef, placement: _Placement, *, context: str
    ) -> tuple[float, float, float]:
        return placement.point(self._vertex_location(reference, context=context))

    def _reverse_edge(self, edge):
        from OCP.TopoDS import TopoDS

        return self.cq.Edge(TopoDS.Edge_s(edge.wrapped.Reversed()))

    def _straight_edge(
        self, edge: EdgeEntity, coedge: CoedgeEntity, placement: _Placement, curve=None
    ):
        if edge.start_vertex.is_null or edge.end_vertex.is_null:
            raise CadQueryConversionError(
                f"edge ${edge.index}: straight edge requires two vertices"
            )
        if curve is not None:
            from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
            from OCP.Geom import Geom_Line
            from OCP.gp import gp_Dir, gp_Pnt
            direction = placement.vector(curve.direction)
            if direction.magnitude <= 0 or not math.isfinite(direction.magnitude):
                raise CadQueryConversionError("invalid tolerant line direction",
                                              code="geometry.tolerant_parameter_mismatch")
            origin = placement.point(curve.origin)
            line = Geom_Line(gp_Pnt(*origin), gp_Dir(direction.x, direction.y, direction.z))
            sign = -1 if edge.reversed else 1
            parameters = [sign * t * direction.magnitude for t in (edge.start_parameter, edge.end_parameter)]
            builder = BRepBuilderAPI_MakeEdge(line, min(parameters), max(parameters))
            if not builder.IsDone():
                raise CadQueryConversionError("tolerant source line construction failed")
            result = self.cq.Edge(builder.Edge())
            self._seat_edge_vertices(result, edge, placement)  # saved lines between plain vertices
            return self._reverse_edge(result) if edge.reversed ^ coedge.reversed else result
        start = self._vertex_point(
            edge.start_vertex, placement, context=f"edge ${edge.index} start"
        )
        end = self._vertex_point(
            edge.end_vertex, placement, context=f"edge ${edge.index} end"
        )
        try:
            result = self.cq.Edge.makeLine(start, end)
        except Exception as error:
            raise CadQueryConversionError(
                f"edge ${edge.index}: CadQuery could not build the line"
            ) from error
        return self._reverse_edge(result) if coedge.reversed else result

    def _ellipse_parameter(self, curve: EllipseCurveEntity, point: Vec3) -> float:
        major_direction = curve.major_axis.normalized()
        minor_direction = (
            curve.normal.normalized().cross(major_direction)
            * (1.0 if curve.ratio >= 0.0 else -1.0)
        )
        relative = point - curve.center
        return math.atan2(
            relative.dot(minor_direction) / curve.minor_radius,
            relative.dot(major_direction) / curve.major_radius
        )

    def _ellipse_edge_parameters(
        self, edge: EdgeEntity, curve: EllipseCurveEntity
    ) -> tuple[float, float, bool]:
        if edge.start_vertex.is_null or edge.end_vertex.is_null:
            raise CadQueryConversionError(
                f"edge ${edge.index}: ellipse edge requires two vertices"
            )
        if edge.start_parameter is not None and edge.end_parameter is not None:
            direction = -1.0 if edge.reversed else 1.0
            start = direction * edge.start_parameter
            end = direction * edge.end_parameter
        else:
            start_location = self._vertex_location(
                edge.start_vertex, context=f"edge ${edge.index} start"
            )
            end_location = self._vertex_location(
                edge.end_vertex, context=f"edge ${edge.index} end"
            )
            start = self._ellipse_parameter(curve, start_location)
            end = self._ellipse_parameter(curve, end_location)

        full_circle = edge.start_vertex.index == edge.end_vertex.index
        if edge.reversed:
            if full_circle:
                end = start - 2.0 * math.pi
            while end >= start:
                end -= 2.0 * math.pi
            return end, start, True
        if full_circle:
            end = start + 2.0 * math.pi
        while end <= start:
            end += 2.0 * math.pi
        return start, end, False

    def _ellipse_edge(
        self,
        edge: EdgeEntity,
        coedge: CoedgeEntity,
        curve: EllipseCurveEntity,
        placement: _Placement,
    ):
        if not placement.preserves_circles:
            raise CadQueryConversionError(
                f"edge ${edge.index}: sheared ellipse placement is not supported"
            )

        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.Geom import Geom_Circle, Geom_Ellipse
        from OCP.gp import gp_Ax2, gp_Circ, gp_Dir, gp_Elips, gp_Pnt

        center = placement.point_vector(curve.center)
        normal = placement.oriented_direction(
            curve.normal * (1.0 if curve.ratio >= 0.0 else -1.0)
        )
        major_axis = placement.vector(curve.major_axis)
        radius = major_axis.magnitude
        if radius <= self.tolerance:
            raise CadQueryConversionError(
                f"edge ${edge.index}: circle radius is too small"
            )
        x_direction = major_axis.normalized()
        minor_radius = radius * abs(curve.ratio)
        if minor_radius <= self.tolerance:
            raise CadQueryConversionError(
                f"edge ${edge.index}: ellipse minor radius is too small"
            )
        first, last, reverse_for_edge = self._ellipse_edge_parameters(edge, curve)
        try:
            axis = gp_Ax2(
                gp_Pnt(center.x, center.y, center.z),
                gp_Dir(normal.x, normal.y, normal.z),
                gp_Dir(x_direction.x, x_direction.y, x_direction.z),
            )
            if curve.is_circle():
                analytic_curve = Geom_Circle(gp_Circ(axis, radius))
            else:
                if abs(curve.ratio) > 1.0:
                    raise ValueError(
                        "ellipse ratio greater than one requires axis swapping"
                    )
                ellipse_axis = gp_Ax2(
                    gp_Pnt(center.x, center.y, center.z),
                    gp_Dir(normal.x, normal.y, normal.z),
                    gp_Dir(x_direction.x, x_direction.y, x_direction.z),
                )
                analytic_curve = Geom_Ellipse(
                    gp_Elips(ellipse_axis, radius, minor_radius)
                )
            builder = BRepBuilderAPI_MakeEdge(analytic_curve, first, last)
            if not builder.IsDone():
                raise ValueError("OCP circle edge builder did not complete")
            result = self.cq.Edge(builder.Edge())
        except Exception as error:
            raise CadQueryConversionError(
                f"edge ${edge.index}: CadQuery could not build the circle arc"
            ) from error
        self._seat_edge_vertices(result, edge, placement)
        if reverse_for_edge:
            result = self._reverse_edge(result)
        if coedge.reversed:
            result = self._reverse_edge(result)
        return result

    def _seat_edge_vertices(self, result, edge: EdgeEntity, placement: _Placement) -> None:
        """Put an analytic edge's OCCT vertex on its plain source vertex when the edge built from the saved
        parameters ends more than OCCT's confusion (1e-7) but no more than the model resolution
        (``self.tolerance``, resabs) from it. The vertex tolerance becomes that gap, so the edge's own end stays
        inside it; neighbours that share the source vertex then meet within OCCT's tolerance and the loop closes.
        The curve and the parameters are unchanged; a larger gap is left alone (the loop stays open and the
        conversion fails as before). Tolerant source vertices are placed by ``_place_tolerant_vertices``.
        """
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.Precision import Precision
        from OCP.gp import gp_Pnt

        confusion = Precision.Confusion_s()
        references = (edge.start_vertex, edge.end_vertex)
        seated = set()
        for vertex in result.Vertices():
            actual = Vec3(*vertex.Center().toTuple())
            targets = [(reference, placement.point_vector(self._vertex_location(
                reference, context=f"edge ${edge.index} arc vertex"))) for reference in references]
            reference, target = min(targets, key=lambda item: (item[1] - actual).magnitude)
            gap = (target - actual).magnitude
            if (not math.isfinite(gap) or gap <= confusion or gap > self.tolerance or reference.index in seated
                    or isinstance(self.model.resolve(reference), RawEntity)):
                continue
            limit = min(self.tolerance, max(gap + 64 * math.ulp(max(1., abs(target.x), abs(target.y), abs(target.z))),
                                            BRep_Tool.Tolerance_s(vertex.wrapped)))
            BRep_Builder().UpdateVertex(vertex.wrapped, gp_Pnt(target.x, target.y, target.z), limit)
            seated.add(reference.index)
            self.edge_vertex_seats.append({"edge": edge.index, "vertex": reference.index, "gap_mm": gap,
                                          "tolerance_mm": limit, "method": "seat edge vertex on source vertex "
                                          "within model resolution; curve and parameters unchanged"})

    def _edge(self, coedge: CoedgeEntity, placement: _Placement):
        if coedge.raw.type_name == "tcoedge-coedge":
            self._tolerant_view(coedge.index, context="tolerant coedge")
        edge = self._require(
            coedge.edge, EdgeEntity, context=f"coedge ${coedge.index}"
        )
        curve = self._resolve_geometry(edge.curve)
        from .extensions import TolerantEdge, TolerantCoedge
        tolerant = (isinstance(self._topology_views.get(edge.index), TolerantEdge)
                or isinstance(self._topology_views.get(coedge.index), TolerantCoedge)
                or (isinstance(curve, (EllipseCurveEntity, StraightCurveEntity))
                    and any(isinstance(self.model.resolve(v), RawEntity)
                            for v in (edge.start_vertex, edge.end_vertex))))
        if curve is not None and curve.index in self._supported_curves:
            from ._supported_curves import validate_fit
            self.supported_curve_checks.append(validate_fit(self, self._supported_curves[curve.index], placement))
            self._checked_supported_curves.add(curve.index)
        if isinstance(curve, StraightCurveEntity):
            edge = self._tolerant_line_interval(edge, coedge, curve, placement)
            result = self._straight_edge(edge, coedge, placement, curve if tolerant else None)
        elif isinstance(curve, EllipseCurveEntity):
            result = self._ellipse_edge(edge, coedge, curve, placement)
        elif isinstance(curve, BSplineCurveEntity):
            edge = self._unsaved_spline_interval(edge, curve, placement)
            result = self._bspline_edge(edge, coedge, curve, placement)
        else:
            result = None
        if result is not None:
            inline = self._inline_curve(coedge)
            endpoint_bound = self._validate_inline_use(coedge, result, placement) if inline else None
            if tolerant:
                try:
                    deviation = self._check_tolerant_boundary(edge, coedge, curve, placement)
                    own = self._own_vertex_bounds(edge, coedge, curve, placement)
                    if deviation > self.tolerance:
                        self._place_tolerant_vertices(result, edge, placement, own_bounds=own)
                    elif deviation > _VERTEX_PRECISION:
                        # The ends are within the model resolution of their
                        # vertices, and still apart for OCCT: the edges that
                        # meet there would not join into a wire.
                        try:
                            self._place_tolerant_vertices(result, edge, placement, within_resolution=True,
                                                          own_bounds=own)
                        except CadQueryConversionError:
                            pass
                except CadQueryConversionError as error:
                    if error.code != 'geometry.tolerant_endpoint_mismatch':
                        raise
                    if endpoint_bound is None and not coedge.partner_coedge.is_null:
                        partner = self._require(coedge.partner_coedge, CoedgeEntity, context='tolerant endpoint partner')
                        if partner.partner_coedge.index == coedge.index and partner.edge == coedge.edge and self._inline_curve(partner):
                            endpoint_bound = self._validate_inline_use(partner, result, placement)
                    if endpoint_bound is None:
                        raise
                    from .extensions import TolerantVertex
                    if not all(isinstance(self._tolerant_view(v, context='tolerant endpoint'), TolerantVertex)
                               for v in (edge.start_vertex, edge.end_vertex)):
                        raise
                    self._check_tolerant_boundary(edge, coedge, curve, placement, endpoint_bound)
                    self._restore_tolerant_vertices(result, edge, placement, endpoint_bound)
            self._coedge_edges[coedge.index] = result.wrapped
            return result
        if curve is None:
            start = self._vertex_location(edge.start_vertex, context=f"edge ${edge.index} start")
            end = self._vertex_location(edge.end_vertex, context=f"edge ${edge.index} end")
            collapsed = (placement.point_vector(start) - placement.point_vector(end)).magnitude <= self.tolerance
            raise CadQueryConversionError(
                f"edge ${edge.index}: null curve with {'coincident' if collapsed else 'distinct'} vertices; "
                "a singular surface and its pcurve must establish degeneracy",
                code="geometry.null_curve_coincident" if collapsed else "geometry.null_curve_distinct")
        elif isinstance(curve, RawEntity):
            actual = curve.type_name
        else:
            actual = curve.raw.type_name
        raise CadQueryConversionError(
            f"edge ${edge.index} curve: unsupported geometry {actual}", code="geometry.curve_unsupported"
        )

    def _check_tolerant_boundary(self, edge, coedge, curve, placement, endpoint_bound=None):
        """Check the saved curve, source endpoints and oriented intervals.

        Model resabs applies by default. A local endpoint bound requires an
        independently checked inline representation and its shared TEDGE.
        An ordinary line or arc may end within the own saved tolerance of a
        tolerant vertex at that end (``own_tolerance``), never an edge's.
        Face-support UV checks remain separate.
        """
        from .extensions import TolerantCoedge
        tolerance = self.tolerance if endpoint_bound is None else endpoint_bound
        vertex_bounds = {} if endpoint_bound is not None else self._own_vertex_bounds(edge, coedge, curve, placement)
        if not isinstance(curve, (StraightCurveEntity, EllipseCurveEntity, BSplineCurveEntity)):
            raise CadQueryConversionError(
                f"edge ${edge.index}: tolerant boundary needs an explicit line, ellipse or spline",
                code="geometry.tolerant_topology_unsupported")
        parameters = (edge.start_parameter, edge.end_parameter)
        if (any(t is None or not math.isfinite(t) for t in parameters)
                or parameters[0] >= parameters[1]):
            raise CadQueryConversionError("invalid tolerant edge interval",
                                          code="geometry.tolerant_parameter_mismatch")
        if (isinstance(curve, EllipseCurveEntity)
                and parameters[1] - parameters[0] > 2 * math.pi + 64 * math.ulp(2 * math.pi)):
            raise CadQueryConversionError("multiple-turn tolerant ellipse is not qualified",
                                          code="geometry.tolerant_parameter_mismatch")
        if (isinstance(curve, EllipseCurveEntity) and edge.start_vertex == edge.end_vertex
                and abs(parameters[1] - parameters[0] - 2 * math.pi) > 1e-10):
            raise CadQueryConversionError("closed tolerant ellipse lacks a full saved turn",
                                          code="geometry.tolerant_parameter_mismatch")
        sign = -1 if edge.reversed else 1
        vertices = (edge.start_vertex, edge.end_vertex)
        expected = [placement.point_vector(self._vertex_location(v, context="tolerant boundary"))
                    for v in vertices]
        # A tolerant vertex on tolerant edges carries its own checked bound.
        limits = [max(tolerance, self._vertex_bound(v, placement), vertex_bounds.get(v.index, 0.0))
                  for v in vertices]
        deviations = []

        def check(parameter, point, tolerance):
            try:
                if curve.parameter_range is not None:
                    domain = curve.parameter_range
                    if ((domain.lower is not None and parameter < domain.lower)
                            or (domain.upper is not None and parameter > domain.upper)):
                        raise ValueError("tolerant trim outside saved curve domain")
                source_point = (curve.origin + curve.direction * parameter
                                if isinstance(curve, StraightCurveEntity) else curve.evaluate(parameter))
                actual = placement.point_vector(source_point)
            except (ValueError, OverflowError) as error:
                raise CadQueryConversionError(str(error), code="geometry.tolerant_parameter_mismatch") from error
            deviation = (actual - point).magnitude
            if not math.isfinite(deviation) or deviation > tolerance:
                raise CadQueryConversionError(
                    f"edge ${edge.index}: tolerant boundary disagrees with saved vertex "
                    f"({deviation:.9g} mm; model tolerance {self.tolerance:.9g} mm"
                    + (f", vertex tolerance {tolerance:.9g} mm)" if tolerance > self.tolerance else ")"),
                    code="geometry.tolerant_endpoint_mismatch")
            deviations.append(deviation)

        for parameter, point, limit in zip(parameters, expected, limits):
            check(sign * parameter, point, limit)
        view = self._topology_views.get(coedge.index)
        if isinstance(view, TolerantCoedge):
            if view.parameter_interval[0] >= view.parameter_interval[1]:
                raise CadQueryConversionError("empty tolerant coedge interval",
                                              code="geometry.tolerant_parameter_mismatch")
            direction = -1 if coedge.reversed else 1
            interval = sorted(direction * t for t in parameters)
            # The observed saved intervals are independently rounded (up to
            # 6.1e-12). Also check actual 3D endpoints below at model precision.
            if any(abs(a - b) > 1e-10 for a, b in zip(interval, view.parameter_interval)):
                raise CadQueryConversionError("coedge interval differs from its saved edge",
                                              code="geometry.tolerant_parameter_mismatch")
            if coedge.reversed:
                expected.reverse()
                limits.reverse()
                sign *= -1
            for parameter, point, limit in zip(view.parameter_interval, expected, limits):
                check(sign * parameter, point, limit)
        record = {
            "edge": edge.index, "coedge": coedge.index, "curve": curve.index,
            "max_endpoint_deviation_mm": max(deviations), "tolerance_mm": max(limits),
            "method": ("validated inline support and source TEDGE endpoint bound" if endpoint_bound is not None
                       else "saved 3D curve and oriented endpoints" if max(limits) <= self.tolerance
                       else "saved 3D curve, oriented endpoints and checked tolerant vertex bounds"),
        }
        if vertex_bounds:
            record.update(vertex_bounds_mm=vertex_bounds, method="saved 3D curve and oriented endpoints; an end at a "
                          "tolerant vertex within that vertex's own saved tolerance")
        self.tolerant_boundaries.append(record)
        return max(deviations)

    def _unsaved_spline_interval(self, edge, curve, placement):
        """Give a spline edge of a save format without edge parameters its interval.

        Save formats before 500 store no parameters on an edge: it runs along
        its curve from its start vertex to its end vertex, backwards when it
        is reversed. Each end has to be the one point of the curve within the
        model tolerance of its vertex, and a closed edge takes the whole
        closed curve. Anything else leaves the edge as it is, and it is
        refused for its missing parameters.
        """
        if edge.start_parameter is not None and edge.end_parameter is not None:
            return edge
        key = (edge.index, placement)
        if key not in self._unsaved_intervals:
            self._unsaved_intervals[key] = self._measure_spline_interval(edge, curve, placement)
        return self._unsaved_intervals[key]

    def _measure_spline_interval(self, edge, curve, placement):
        from dataclasses import replace
        from OCP.Geom import Geom_BSplineCurve
        from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
        from OCP.gp import gp_Pnt

        def array(values, cls):
            result = cls(1, len(values))
            for i, value in enumerate(values, 1):
                result.SetValue(i, value)
            return result
        try:
            curve.validate()
            ocp = Geom_BSplineCurve(
                array([gp_Pnt(*placement.point(p)) for p in curve.poles], TColgp_Array1OfPnt),
                array(curve.weights, TColStd_Array1OfReal), array(curve.knots, TColStd_Array1OfReal),
                array(curve.multiplicities, TColStd_Array1OfInteger), curve.degree, False)
        except Exception:  # noqa: BLE001 - the edge is refused where it is built
            return edge
        first, last = curve.knots[0], curve.knots[-1]
        resolution = 1e-9 * (last - first)

        def parameters(reference):
            location = placement.point_vector(self._vertex_location(reference, context="B-spline endpoint"))
            point = gp_Pnt(location.x, location.y, location.z)
            found = [t for t in (first, last) if ocp.Value(t).Distance(point) <= self.tolerance]
            projector = GeomAPI_ProjectPointOnCurve(point, ocp, first, last)
            for index in range(1, projector.NbPoints() + 1):
                t = projector.Parameter(index)
                if (projector.Distance(index) <= self.tolerance
                        and all(abs(t - other) > resolution for other in found)):
                    found.append(t)
            return found

        sign = -1 if edge.reversed else 1
        if edge.start_vertex.index == edge.end_vertex.index:
            at_seam = parameters(edge.start_vertex)
            if not (first in at_seam and last in at_seam):
                return edge
            pairs = [(first, last) if sign > 0 else (last, first)]
        else:
            pairs = [(start, end) for start in parameters(edge.start_vertex)
                     for end in parameters(edge.end_vertex) if sign * (end - start) > resolution]
        if len(pairs) != 1:
            return edge
        (start, end), = pairs
        self.unsaved_spline_intervals.append({
            "edge": edge.index, "curve": curve.index, "interval": [start, end],
            "method": "curve parameters of the two vertices; the save format stores none",
        })
        # An edge stores the parameters of its own direction.
        return replace(edge, start_parameter=sign * start, end_parameter=sign * end)

    def _bspline_edge(self, edge, coedge, curve, placement):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
        from OCP.Geom import Geom_BSplineCurve
        from OCP.TColgp import TColgp_Array1OfPnt
        from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
        from OCP.gp import gp_Pnt
        curve.validate()
        approximation = self._approximation_tolerance(curve)
        if (curve.fit_tolerance > (self.model.metadata.resabs or 1e-6) and not approximation
                and curve.index not in self._checked_supported_curves):
            raise CadQueryConversionError("B-spline fit tolerance exceeds model precision",
                                          code="geometry.spline_fit_tolerance")
        if edge.start_parameter is None or edge.end_parameter is None:
            raise CadQueryConversionError("B-spline edge needs saved endpoint parameters",
                                          code="geometry.spline_parameter_unsupported")
        sign = -1 if edge.reversed else 1
        start, end = sign * edge.start_parameter, sign * edge.end_parameter
        if not math.isfinite(start + end) or sign * (end - start) <= 0:
            raise CadQueryConversionError("invalid B-spline edge interval",
                                          code="geometry.spline_parameter_unsupported")
        endpoint_bounds = {}
        source_vertices = {}
        period = curve.knots[-1] - curve.knots[0]
        # A periodic stored fit is trimmed in its periodic parameter, which may
        # leave the clamped knot domain by less than one period.
        periodic = bool(approximation) and self._approximation_closures.get(curve.index, (0, 0))[0] == 2
        if periodic and abs(end - start) > period * (1 + 1e-12):
            raise CadQueryConversionError("B-spline trim exceeds one period of its periodic fit",
                                          code="geometry.spline_parameter_unsupported")
        for parameter, vertex in ((start, edge.start_vertex), (end, edge.end_vertex)):
            wrapped = parameter
            if periodic and not curve.knots[0] <= parameter <= curve.knots[-1]:
                wrapped = curve.knots[0] + (parameter - curve.knots[0]) % period
            elif (parameter < curve.knots[0] or parameter > curve.knots[-1]
                    or (curve.parameter_range is not None and (
                        (curve.parameter_range.lower is not None and parameter < curve.parameter_range.lower)
                        or (curve.parameter_range.upper is not None and parameter > curve.parameter_range.upper)))):
                raise CadQueryConversionError("B-spline trim outside saved domain",
                                              code="geometry.spline_parameter_unsupported")
            point = placement.point_vector(curve.evaluate(wrapped))
            from .extensions import TolerantVertex
            from .model import AcisModelError
            tolerant = None
            if isinstance(self.model.resolve(vertex), RawEntity):
                tolerant = self._tolerant_view(vertex, context="B-spline endpoint")
            if isinstance(tolerant, TolerantVertex):
                source_point = self._require(tolerant.vertex.point, PointEntity, context="tolerant vertex point")
                location = source_point.location
            else:
                location = self._vertex_location(vertex, context="B-spline endpoint")
            expected = placement.point_vector(location)
            deviation = (point - expected).magnitude
            endpoint_limit = self.tolerance
            if approximation:
                # A stored fit meets its source vertices within its fit tolerance,
                # on top of the checked bound of a tolerant vertex.
                endpoint_limit = self._vertex_bound(vertex, placement) + approximation
                source_vertices[vertex.index] = (expected, endpoint_limit)
            elif isinstance(tolerant, TolerantVertex) and deviation > self.tolerance:
                from ._tolerant_vertices import endpoint_envelope
                envelope = endpoint_envelope(self, vertex, placement)
                if envelope is not None:
                    endpoint_limit = envelope['tolerance_mm']
                    endpoint_bounds[vertex.index] = endpoint_limit
                elif self._vertex_bound(vertex, placement) > self.tolerance:
                    endpoint_limit = self._vertex_bound(vertex, placement)
                    endpoint_bounds[vertex.index] = endpoint_limit
            if not math.isfinite(deviation) or deviation > endpoint_limit:
                self.spline_endpoint_failures.append(dict(edge=edge.index, coedge=coedge.index,
                    curve=curve.index, vertex=vertex.index, parameter=parameter,
                    deviation_mm=deviation, tolerance_mm=self.tolerance,
                    saved_vertex_scalars=tolerant.saved_scalars if isinstance(tolerant, TolerantVertex) else None))
                raise CadQueryConversionError(f"edge ${edge.index}: spline endpoint differs from source vertex "
                                              f"${vertex.index} by {deviation:.12g} mm (allowed {self.tolerance:.9g} mm)",
                                              code="geometry.spline_endpoint_mismatch")
            if isinstance(tolerant, TolerantVertex):
                self.tolerant_endpoints.append({
                    'vertex': vertex.index, 'edge': edge.index, 'coedge': coedge.index,
                    'curve': curve.index, 'parameter': parameter,
                    'deviation_mm': deviation, 'tolerance_mm': endpoint_limit,
                    'saved_scalars_source_units': tolerant.saved_scalars,
                    'method': ('checked incident-star endpoint envelope' if endpoint_bounds.get(vertex.index)
                               else 'saved spline endpoint matches saved point within model resabs'),
                })
        def array(values, cls):
            result = cls(1, len(values))
            for i, value in enumerate(values, 1):
                result.SetValue(i, value)
            return result
        try:
            ocp = Geom_BSplineCurve(
                array([gp_Pnt(*placement.point(p)) for p in curve.poles], TColgp_Array1OfPnt),
                array(curve.weights, TColStd_Array1OfReal), array(curve.knots, TColStd_Array1OfReal),
                array(curve.multiplicities, TColStd_Array1OfInteger), curve.degree, False)
            if periodic and (min(start, end) < curve.knots[0] or max(start, end) > curve.knots[-1]):
                ocp.SetPeriodic()
            if approximation:
                # The fit ends within its tolerance of the source vertices. Put the
                # OCCT vertices on the source points with that tolerance, and share
                # one vertex on a closed edge, so that neighbours and loops close.
                from OCP.BRep import BRep_Builder
                from OCP.TopoDS import TopoDS_Vertex
                def source_vertex(reference):
                    point, limit = source_vertices[reference.index]
                    vertex = TopoDS_Vertex()
                    BRep_Builder().MakeVertex(vertex, gp_Pnt(point.x, point.y, point.z), limit)
                    return vertex
                first_vertex = source_vertex(edge.start_vertex)
                last_vertex = (first_vertex if edge.start_vertex.index == edge.end_vertex.index
                               else source_vertex(edge.end_vertex))
                if start > end:
                    first_vertex, last_vertex = last_vertex, first_vertex
                builder = BRepBuilderAPI_MakeEdge(ocp, first_vertex, last_vertex, min(start, end), max(start, end))
            else:
                builder = BRepBuilderAPI_MakeEdge(ocp, min(start, end), max(start, end))
            if not builder.IsDone():
                raise ValueError("B-spline edge construction failed")
            result = self.cq.Edge(builder.Edge())
            if endpoint_bounds:
                from OCP.BRep import BRep_Builder
                topology = BRep_Builder()
                # Only vertex tolerance changes; the edge's fit bound is independent.
                for vertex in result.Vertices():
                    actual = Vec3(*vertex.Center().toTuple())
                    references = (edge.start_vertex, edge.end_vertex)
                    nearest = min(references, key=lambda r: (placement.point_vector(
                        self._vertex_location(r, context='spline source vertex')) - actual).magnitude)
                    target = placement.point_vector(self._vertex_location(nearest, context='spline source vertex'))
                    limit = endpoint_bounds.get(nearest.index, self.tolerance)
                    if (target - actual).magnitude > limit:
                        raise ValueError('ambiguous spline endpoint pairing')
                    topology.UpdateVertex(vertex.wrapped, gp_Pnt(target.x, target.y, target.z), limit)
        except Exception as error:
            raise CadQueryConversionError("OCCT B-spline edge construction failed") from error
        return self._reverse_edge(result) if edge.reversed ^ coedge.reversed else result

    def _tolerant_line_interval(self, edge, coedge, curve, placement):
        """Ordinary lines may trim to saved tolerant points on the same locus.

        Both points must remain inside the saved edge/curve bounds. TEDGE and
        TCOEDGE parameter contracts are not reinterpreted by this path.
        """
        from dataclasses import replace
        from .extensions import TolerantVertex
        if edge.raw.type_name != 'edge' or coedge.raw.type_name != 'coedge':
            return edge
        vertices = (edge.start_vertex, edge.end_vertex)
        if not any(isinstance(self.model.resolve(v),RawEntity) and
                   isinstance(self._tolerant_view(v,context='line endpoint'),TolerantVertex) for v in vertices):
            return edge
        if edge.start_parameter is None or edge.end_parameter is None or curve.direction.magnitude <= 0:
            return edge
        sign = -1 if edge.reversed else 1
        original = (edge.start_parameter,edge.end_parameter)
        parameters=[]
        for vertex, old in zip(vertices,original):
            point = self._vertex_location(vertex,context='source line point')
            parameter = (point-curve.origin).dot(curve.direction)/curve.direction.dot(curve.direction)
            nearest = curve.origin + curve.direction*parameter
            if (placement.point_vector(nearest)-placement.point_vector(point)).magnitude > self.tolerance:
                return edge
            mapped=sign*parameter
            roundoff=64*math.ulp(max(1.,abs(mapped),*(abs(t) for t in original)))
            if not min(original)-roundoff <= mapped <= max(original)+roundoff:
                return edge
            mapped=min(max(mapped,min(original)),max(original))
            parameter=sign*mapped
            if curve.parameter_range is not None and (
                (curve.parameter_range.lower is not None and parameter < curve.parameter_range.lower-roundoff) or
                (curve.parameter_range.upper is not None and parameter > curve.parameter_range.upper+roundoff)):
                return edge
            if not isinstance(self.model.resolve(vertex),RawEntity) and abs(mapped-old)*placement.vector(curve.direction).magnitude > self.tolerance:
                return edge
            parameters.append(mapped)
        if parameters[0] >= parameters[1] or all(abs(a-b)*placement.vector(curve.direction).magnitude <= self.tolerance for a,b in zip(parameters,original)):
            return edge
        self.tolerant_line_trims.append(dict(edge=edge.index,coedge=coedge.index,
            saved_interval=original,vertex_interval=tuple(parameters),method='unchanged source line; saved points inside source intervals'))
        return replace(edge,start_parameter=parameters[0],end_parameter=parameters[1])

    def _inline_curve(self, coedge):
        if coedge is None or coedge.raw.type_name != 'tcoedge-coedge':
            return None
        view = self._tolerant_view(coedge.index, context='inline coedge')
        return view.inline_curve if view else None

    def _validate_inline_use(self, coedge, shape, placement):
        from ._supported_curves import validate_fit, support_geometry, inline_pcurve, deviation
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from types import SimpleNamespace
        view = self._inline_curve(coedge)
        fit = validate_fit(self, view, placement)
        edge = self._require(coedge.edge, EdgeEntity, context='inline shared edge')
        parameters = (edge.start_parameter, edge.end_parameter)
        if any(t is None or not math.isfinite(t) for t in parameters) or parameters[0] >= parameters[1]:
            raise CadQueryConversionError('invalid inline shared edge interval', code='geometry.tolerant_parameter_mismatch')
        interval = sorted((-1 if coedge.reversed else 1)*t for t in parameters)
        if any(abs(a-b) > 1e-10 for a,b in zip(interval,(view.curve.knots[0],view.curve.knots[-1]))):
            raise CadQueryConversionError('inline curve interval differs from shared edge',code='geometry.tolerant_parameter_mismatch')
        geometry = support_geometry(self, view.support, placement)
        adaptor = BRepAdaptor_Curve(shape.wrapped)
        first, last = adaptor.FirstParameter(), adaptor.LastParameter()
        curve = BRep_Tool.Curve_s(shape.wrapped, first, last)
        pc = inline_pcurve(self, view, curve, geometry, first, last, edge.reversed ^ coedge.reversed)
        maximum = deviation(curve, pc, geometry.surface, first, last)
        limit, source_bound = self._saved_pcurve_tolerance(coedge, SimpleNamespace(raw=view.curve.raw), placement)
        if source_bound is None or maximum > limit:
            raise CadQueryConversionError(f'inline UV and shared edge exceed saved edge bound ({maximum} > {limit} mm)',
                                          code='geometry.inline_edge_mismatch')
        self.supported_curve_checks.append(dict(fit, coedge=coedge.index, edge=edge.index,
            shared_edge_max_deviation_mm=maximum, shared_edge_tolerance_mm=limit))
        return limit

    def _restore_tolerant_vertices(self, shape, edge, placement, limit):
        from OCP.BRep import BRep_Builder
        from OCP.gp import gp_Pnt
        expected = [placement.point_vector(self._vertex_location(v, context='tolerant source vertex'))
                    for v in (edge.start_vertex, edge.end_vertex)]
        vertices = shape.Vertices()
        if len(vertices) != 2 or (expected[0]-expected[1]).magnitude <= 2*limit:
            raise CadQueryConversionError('ambiguous tolerant endpoint pairing',code='geometry.tolerant_endpoint_mismatch')
        builder = BRep_Builder()
        for vertex in vertices:
            point = Vec3(*vertex.Center().toTuple())
            target = min(expected, key=lambda p:(p-point).magnitude)
            if (target-point).magnitude > limit:
                raise CadQueryConversionError('tolerant endpoint exceeds checked bound',code='geometry.tolerant_endpoint_mismatch')
            builder.UpdateVertex(vertex.wrapped, gp_Pnt(target.x,target.y,target.z), limit)
        builder.UpdateEdge(shape.wrapped, limit)

    def _saved_surface_pcurve(self, coedge, geometry, first, last, reverse_3d):
        from .model import AcisModelError
        from OCP.Geom2d import Geom2d_BSplineCurve
        from OCP.TColgp import TColgp_Array1OfPnt2d
        from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger
        from OCP.gp import gp_Pnt2d
        if coedge is None or coedge.pcurve.is_null or not hasattr(geometry, "source_surface"):
            return None, None
        try:
            view = self._native_extensions().spline_surface_pcurve(coedge.pcurve, geometry.source_surface)
        except AcisModelError as error:
            if str(error).startswith("unresolved "):
                # The subtype index cannot name the support of this saved UV,
                # so it is not used. The trim is projected and checked at the
                # model resolution, as for a pcurve profile without a view.
                self.unresolved_saved_pcurves.append({
                    "pcurve": coedge.pcurve.index, "coedge": coedge.index, "reason": str(error)})
                return None, None
            raise CadQueryConversionError(str(error), code="geometry.saved_pcurve_unsupported") from error
        if view is None:
            return None, None
        edge = self._require(coedge.edge, EdgeEntity, context="saved pcurve")
        sign = -1 if coedge.reversed else 1
        if edge.start_parameter is None or edge.end_parameter is None:
            raise CadQueryConversionError("saved pcurve needs source edge parameters",
                                          code="geometry.saved_pcurve_parameter_mismatch")
        mapped = sorted(sign * t for t in (edge.start_parameter, edge.end_parameter))
        if max(abs(a - b) for a, b in zip(mapped, view.parameter_interval)) > 1e-10:
            raise CadQueryConversionError("saved pcurve and edge intervals differ",
                                          code="geometry.saved_pcurve_parameter_mismatch")
        poles = TColgp_Array1OfPnt2d(1, len(view.poles))
        knots = TColStd_Array1OfReal(1, len(view.knots))
        mults = TColStd_Array1OfInteger(1, len(view.multiplicities))
        # Affine reparameterization preserves every saved pole and the UV locus.
        # Curve sense C(-t) and OCCT edge direction are independent reversals.
        reverse = view.reversed ^ reverse_3d
        points = view.poles[::-1] if reverse else view.poles
        source_knots = tuple(-k for k in view.knots[::-1]) if reverse else view.knots
        source_mults = view.multiplicities[::-1] if reverse else view.multiplicities
        for i, uv in enumerate(points, 1):
            poles.SetValue(i, gp_Pnt2d(*uv))
        for i, (k, mult) in enumerate(zip(source_knots, source_mults), 1):
            t = first + (k-source_knots[0]) / (source_knots[-1]-source_knots[0]) * (last-first)
            knots.SetValue(i, t)
            mults.SetValue(i, mult)
        return Geom2d_BSplineCurve(poles, knots, mults, view.degree, False), view

    def _stored_fit_limit(self, allowance: float) -> float:
        return self.tolerance + allowance * self._stored_fit_margin

    def _saved_pcurve_tolerance(self, coedge, saved, placement):
        """Observed ASM 22700 TEDGE allowance, scoped to a checked saved pcurve.

        The edge's stored deviation and one original resabs form the bound;
        pcurve fit tolerances and vertex extension scalars are not substituted.
        Geometry, chart bounds and the converter's model resolution stay fixed.
        """
        from .extensions import TolerantCoedge, TolerantEdge
        if coedge is None or placement is None:
            return self.tolerance, None
        if saved is None and coedge.index not in self._boundary_views:
            # The qualified ASM 22700 profile needs a checked saved or inline UV.
            return self.tolerance, None
        use = self._tolerant_view(coedge.index, context="saved pcurve tolerance")
        edge = self._tolerant_view(coedge.edge, context="saved pcurve tolerance")
        if not isinstance(use, TolerantCoedge) or not isinstance(edge, TolerantEdge):
            return self.tolerance, None
        if not placement.preserves_circles:
            raise CadQueryConversionError("saved edge tolerance requires a similarity placement",
                                          code="geometry.tolerant_transform_unsupported")
        scale = placement.vector(Vec3(1., 0., 0.)).magnitude
        allowance = edge.saved_scalar * scale
        limit = allowance + self.tolerance
        if not math.isfinite(limit) or allowance < 0:
            raise CadQueryConversionError("invalid saved edge tolerance",
                                          code="geometry.tolerant_tolerance_invalid")
        profile = "ASM 22700 / embedded 22601; null-inline tcoedge and same-support saved UV"
        if coedge.index in self._boundary_views:
            profile = (f"ASM {self.model.metadata.save_version} / embedded {edge.embedded_version}; tolerant coedge and "
                       + ("same-support saved UV" if saved is not None else "trim projected on its support"))
        return limit, {"edge": edge.edge.index, "coedge": coedge.index,
                       "pcurve": saved.raw.index if saved is not None else None,
                       "saved_scalar_source_units": edge.saved_scalar,
                       "scale_to_mm": scale, "saved_deviation_mm": allowance,
                       "model_resolution_mm": self.tolerance, "limit_mm": limit,
                       "profile": profile,
                       "method": "observed TEDGE bound plus original model resolution; geometry unchanged"}

    def _check_tolerant_join(self, previous, current, previous_coedge, current_coedge, geometry, placement, limit, loop_index,
                             approximated=False):
        from .extensions import TolerantVertex
        if placement is None or previous_coedge is None or current_coedge is None:
            raise CadQueryConversionError(f'loop ${loop_index}: pcurves do not connect',code='geometry.pcurve_connection')
        before=self._require(previous_coedge.edge,EdgeEntity,context='UV join')
        after=self._require(current_coedge.edge,EdgeEntity,context='UV join')
        end=before.start_vertex if previous_coedge.reversed else before.end_vertex
        start=after.end_vertex if current_coedge.reversed else after.start_vertex
        # Pcurves on or of a stored fit meet in UV only within the fit; the 3D
        # check below still holds both ends to the shared source vertex.
        tolerant = not isinstance(self.model.resolve(end), VertexEntity) and isinstance(
            self._tolerant_view(end,context='UV join'),TolerantVertex)
        if end!=start or not (tolerant or approximated):
            raise CadQueryConversionError('UV gap lacks a shared tolerant source vertex',code='geometry.pcurve_connection')
        from ._tolerant_vertices import endpoint_envelope
        envelope = endpoint_envelope(self, end, placement) if tolerant else None
        if envelope is not None:
            limit = max(limit, envelope['tolerance_mm'])
        ball = self._vertex_bound(end, placement) if tolerant else 0.
        limit = max(limit, ball)
        if limit <= self.tolerance:
            raise CadQueryConversionError('UV gap lacks a checked source bound', code='geometry.pcurve_connection')
        expected=placement.point_vector(self._vertex_location(end,context='UV join'))
        points=[geometry.surface.Value(*uv) for uv in (previous,current)]
        deviations=[(Vec3(p.X(),p.Y(),p.Z())-expected).magnitude for p in points]
        gap=points[0].Distance(points[1])
        # Both ends are held to the saved point. Inside the checked ball of a
        # tolerant vertex they can be as far apart as its diameter.
        gap_limit = 2 * limit if ball >= limit else limit
        if not all(math.isfinite(d) and d<=limit for d in deviations) or not (math.isfinite(gap) and gap<=gap_limit):
            raise CadQueryConversionError('UV gap exceeds the checked source edge bound',code='geometry.pcurve_connection')
        self.tolerant_pcurve_joins.append(dict(vertex=end.index,previous_coedge=previous_coedge.index,
            coedge=current_coedge.index,gap_mm=gap,deviations_to_source_mm=deviations,tolerance_mm=limit))

    def _attach_surface_pcurves(self, edges: tuple, geometry, *, loop_index: int, coedges=None, placement=None) -> None:
        """Check saved/projected UV against unchanged 3D curves and source bounds."""
        from OCP.Adaptor3d import Adaptor3d_CurveOnSurface
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
        from OCP.GeomAdaptor import GeomAdaptor_Curve, GeomAdaptor_Surface
        from OCP.GeomLib import GeomLib_CheckCurveOnSurface
        from OCP.GeomProjLib import GeomProjLib
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.TopLoc import TopLoc_Location
        from OCP.gp import gp_Vec2d

        surface = geometry.surface
        periods = (surface.UPeriod() if surface.IsUPeriodic() else None,
                   surface.VPeriod() if surface.IsVPeriodic() else None)
        previous_end = None
        loop_start = None
        previous_limit = first_limit = self.tolerance
        previous_allowance = first_allowance = 0.0
        singular = []
        location = TopLoc_Location()
        parameter_tolerance = self.tolerance / max(geometry.radius, 1.0)
        latitude_limit = getattr(geometry, "latitude_limit", None)
        for i, edge in enumerate(edges):
            adaptor = BRepAdaptor_Curve(edge.wrapped)
            first, last = adaptor.FirstParameter(), adaptor.LastParameter()
            if not math.isfinite(first + last) or last <= first:
                raise CadQueryConversionError("invalid boundary parameter range")
            curve = BRep_Tool.Curve_s(edge.wrapped, first, last)
            try:
                coedge = coedges[i] if coedges is not None else None
                inline = self._inline_curve(coedge)
                if inline:
                    from ._supported_curves import same_support, inline_pcurve
                    if not hasattr(geometry, 'source_geometry') or not same_support(inline.support, geometry.source_geometry):
                        raise CadQueryConversionError('inline UV references another support chart', code='geometry.inline_support_mismatch')
                    pcurve = inline_pcurve(self, inline, curve, geometry, first, last,
                                           edge.wrapped.Orientation() == TopAbs_REVERSED)
                    saved = None
                else:
                    pcurve, saved = self._saved_surface_pcurve(
                        coedge, geometry, first, last, edge.wrapped.Orientation() == TopAbs_REVERSED)
                associated = None
                associated_limit = None
                projected = False
                if coedge is not None:
                    source_edge = self._require(coedge.edge, EdgeEntity, context='associated curve')
                    associated = self._supported_curves.get(source_edge.curve.index)
                if associated is not None:
                    from ._supported_curves import same_support, project_supported_curve
                    face_support = getattr(geometry, 'source_geometry', None)
                    if not any(s is not None and same_support(s, face_support)
                               for s in (associated.support, associated.secondary_support)):
                        raise CadQueryConversionError('associated curve belongs to another support',
                                                      code='geometry.supported_curve_support')
                    associated_limit = (associated.curve.fit_tolerance *
                                        placement.vector(Vec3(1., 0., 0.)).magnitude + self.tolerance)
                    if saved is not None:
                        # A saved UV fit on the independently checked associated
                        # support has its own error budget. The 3D fit still has
                        # to pass validate_fit against both original supports;
                        # this UV budget never relaxes that separate check.
                        associated_limit = (saved.fit_tolerance *
                                            placement.vector(Vec3(1., 0., 0.)).magnitude + self.tolerance)
                    if pcurve is None:
                        pcurve = project_supported_curve(curve, geometry, first, last, associated_limit)
                        projected = True
                # A stored fit of the support or of the boundary curve is off
                # its source by up to its saved fit tolerance; that budget is
                # added to the projection, to the check below and to the edge.
                allowance = self._approximation_tolerance(getattr(geometry, 'source_geometry', None))
                if coedge is not None:
                    allowance += self._approximation_tolerances.get(source_edge.curve.index, 0.0)
                checked = None
                if pcurve is None:
                    # A boundary that is an isoparametric curve of a spline
                    # surface is a straight line of the chart; it is taken as
                    # one when it passes the deviation check below, without
                    # the projector.
                    pcurve, checked = self._isoparametric_pcurve(
                        curve, surface, first, last, getattr(geometry, "uv_bounds", None))
                if pcurve is None and not allowance:
                    pcurve = GeomProjLib.Curve2d_s(curve, first, last, surface, self.tolerance * 0.1)
                    projected = True
                    if pcurve is not None and not pcurve.IsPeriodic() and (
                            pcurve.FirstParameter() > first + 1e-9 or pcurve.LastParameter() < last - 1e-9):
                        # The projector kept only part of the edge range (a full
                        # turn on a periodic support); sample the whole range.
                        pcurve = self._sampled_pcurve(curve, surface, first, last, periods, self.tolerance)
                elif pcurve is None:
                    # The projector can also throw on a fitted curve or support;
                    # the sampled pcurve then stands in, under the same check.
                    projected = True
                    for projection_tolerance in (self.tolerance * 0.1, allowance):
                        try:
                            pcurve = GeomProjLib.Curve2d_s(curve, first, last, surface, projection_tolerance)
                        except Exception:  # OCP raises unrelated Standard_* classes.
                            pcurve = None
                        if pcurve is not None and not pcurve.IsPeriodic() and (
                                pcurve.FirstParameter() > first + 1e-9 or pcurve.LastParameter() < last - 1e-9):
                            pcurve = None  # The projector kept only part of the edge range.
                        if pcurve is not None:
                            break
                    if pcurve is None:
                        pcurve = self._sampled_pcurve(
                            curve, surface, first, last, periods, self.tolerance + allowance)
                if pcurve is None:
                    raise ValueError("projection returned no curve")
                start, end = pcurve.Value(first), pcurve.Value(last)
                uv_start, uv_end = [start.X(), start.Y()], [end.X(), end.Y()]
                if edge.wrapped.Orientation() == TopAbs_REVERSED:
                    uv_start, uv_end = uv_end, uv_start
                shift = [0., 0.]
                if previous_end is not None:
                    for d, period in enumerate(periods):
                        if period is not None:
                            shift[d] = round((previous_end[d] - uv_start[d]) / period) * period
                if latitude_limit is not None:
                    # The outer branch of a spindle torus has one chart, with
                    # latitudes around zero.
                    shift[1] = -round((uv_start[1] + uv_end[1]) / (4 * math.pi)) * 2 * math.pi
                pcurve.Translate(gp_Vec2d(*shift))
                if getattr(geometry, "uv_bounds", None) is not None:
                    self._check_uv_trim(pcurve, first, last, geometry.uv_bounds, loop_index)
                # OCCT's projector can return an approximation and its output
                # tolerance is not exposed by the Python binding. Independently
                # bound same-parameter deviation before attaching that curve.
                if checked is not None and not any(shift):
                    check = checked  # The isoparametric line was checked as it is attached.
                else:
                    check = GeomLib_CheckCurveOnSurface(GeomAdaptor_Curve(curve, first, last))
                    check.Perform(Adaptor3d_CurveOnSurface(
                        Geom2dAdaptor_Curve(pcurve, first, last), GeomAdaptor_Surface(surface)))
                limit, source_limit = associated_limit or self.tolerance, None
                if allowance:
                    # The saved fit tolerance is the modeller's own estimate; an
                    # exact boundary may sit slightly further from the fit.
                    limit = max(limit, self._stored_fit_limit(allowance))
                    if not check.IsDone() or not math.isfinite(check.MaxDistance()) or check.MaxDistance() > limit:
                        # OCCT's projector can fail on a fitted curve or support
                        # (a seam crossing, a slightly off-surface curve). Sample
                        # the nearest surface points instead; the result is held
                        # to the same deviation check below.
                        sampled = self._sampled_pcurve(curve, surface, first, last, periods, limit)
                        if sampled is not None:
                            pcurve = sampled
                            start, end = pcurve.Value(first), pcurve.Value(last)
                            uv_start, uv_end = [start.X(), start.Y()], [end.X(), end.Y()]
                            if edge.wrapped.Orientation() == TopAbs_REVERSED:
                                uv_start, uv_end = uv_end, uv_start
                            shift = [0., 0.]
                            if previous_end is not None:
                                for d, period in enumerate(periods):
                                    if period is not None:
                                        shift[d] = round((previous_end[d] - uv_start[d]) / period) * period
                            if latitude_limit is not None:
                                shift[1] = -round((uv_start[1] + uv_end[1]) / (4 * math.pi)) * 2 * math.pi
                            pcurve.Translate(gp_Vec2d(*shift))
                            check.Perform(Adaptor3d_CurveOnSurface(
                                Geom2dAdaptor_Curve(pcurve, first, last), GeomAdaptor_Surface(surface)))
                if projected and check.IsDone() and math.isfinite(check.MaxDistance()) and check.MaxDistance() > limit:
                    # The projector approximates: its curve can be further from
                    # a boundary than the boundary is from the surface. The
                    # parameters of points sampled along the boundary replace
                    # it when they hold the same limit; the limit is unchanged.
                    for samples in (-16, -64, 385) if allowance else (-16, -64, 97, 385):
                        # Span by span for a spline boundary, then evenly spaced.
                        sampled = (self._sampled_pcurve(curve, surface, first, last, periods, limit, samples)
                                   if samples > 0 else
                                   self._span_sampled_pcurve(curve, surface, first, last, periods, limit, -samples))
                        if sampled is None:
                            continue
                        start, end = sampled.Value(first), sampled.Value(last)
                        ends = [[start.X(), start.Y()], [end.X(), end.Y()]]
                        if edge.wrapped.Orientation() == TopAbs_REVERSED:
                            ends.reverse()
                        moved = [0., 0.]
                        if previous_end is not None:
                            for d, period in enumerate(periods):
                                if period is not None:
                                    moved[d] = round((previous_end[d] - ends[0][d]) / period) * period
                        if latitude_limit is not None:
                            moved[1] = -round((ends[0][1] + ends[1][1]) / (4 * math.pi)) * 2 * math.pi
                        sampled.Translate(gp_Vec2d(*moved))
                        resampled = GeomLib_CheckCurveOnSurface(GeomAdaptor_Curve(curve, first, last))
                        resampled.Perform(Adaptor3d_CurveOnSurface(
                            Geom2dAdaptor_Curve(sampled, first, last), GeomAdaptor_Surface(surface)))
                        if not (resampled.IsDone() and math.isfinite(resampled.MaxDistance())
                                and resampled.MaxDistance() <= limit):
                            continue
                        if getattr(geometry, "uv_bounds", None) is not None:
                            try:
                                self._check_uv_trim(sampled, first, last, geometry.uv_bounds, loop_index)
                            except CadQueryConversionError:
                                break
                        pcurve, check, shift = sampled, resampled, moved
                        uv_start, uv_end = ends
                        break
                # An inline use can need its checked TEDGE bound at a source
                # endpoint even when its reparameterized pcurve is exact.
                if check.IsDone() and math.isfinite(check.MaxDistance()) and (inline is not None or check.MaxDistance() > limit):
                    from types import SimpleNamespace
                    source = SimpleNamespace(raw=inline.curve.raw) if inline else saved
                    saved_limit, source_limit = self._saved_pcurve_tolerance(coedge, source, placement)
                    if source_limit is not None:
                        limit = saved_limit
                    if inline and source_limit is not None:
                        source_limit.update(pcurve=None, inline_coedge=coedge.index,
                            value_start=inline.value_start, value_end=inline.value_end,
                            profile='ASM 22700 / 22601; checked inline support and shared TEDGE')
                if (saved is not None and (source_limit is not None or associated is not None) and check.IsDone()
                        and math.isfinite(check.MaxDistance()) and check.MaxDistance() > limit):
                    from ._supported_curves import reparameterize_saved_pcurve
                    pcurve, certificate = reparameterize_saved_pcurve(
                        pcurve, curve, surface, first, last, limit)
                    if certificate is not None:
                        self.saved_pcurve_reparameterizations.append(dict(
                            coedge=coedge.index, pcurve=saved.raw.index,
                            original_deviation_mm=check.MaxDistance(), **certificate))
                        if getattr(geometry, 'uv_bounds', None) is not None:
                            self._check_uv_trim(pcurve, first, last, geometry.uv_bounds, loop_index)
                        check.Perform(Adaptor3d_CurveOnSurface(
                            Geom2dAdaptor_Curve(pcurve, first, last), GeomAdaptor_Surface(surface)))
                if not check.IsDone() or not math.isfinite(check.MaxDistance()) or check.MaxDistance() > limit:
                    raise CadQueryConversionError(
                        f"loop ${loop_index}: {'saved' if saved is not None else 'projected'} 2D/3D "
                        f"trim exceeds source tolerance ({check.MaxDistance() if check.IsDone() else 'unchecked'} "
                        f"mm; allowed {limit:.9g} mm; model tolerance {self.tolerance:.9g} mm)",
                        code="geometry.pcurve_mismatch")
                if previous_end is not None and any(abs(previous_end[d]-uv_start[d]-shift[d])>parameter_tolerance*10 for d in range(2)):
                    join = [uv_start[d]+shift[d] for d in range(2)]
                    if self._singular_join(surface, previous_end, join, coedges[i-1] if coedges else None, coedge):
                        singular.append((i, previous_end, join, surface.Value(*join), max(previous_limit, limit),
                                         "singular_point_of_source_support"))
                    else:
                        self._check_tolerant_join(previous_end,join,
                            coedges[i-1] if coedges else None,coedge,geometry,placement,max(previous_limit,limit),loop_index,
                            approximated=bool(allowance or previous_allowance))
                        if (allowance or previous_allowance) and self._singular_segment(
                                surface, previous_end, join, max(previous_limit, limit)):
                            singular.append((i, previous_end, join, surface.Value(*join), max(previous_limit, limit),
                                             "singular_point_of_stored_fit"))
                self.pcurve_max_deviation = max(self.pcurve_max_deviation, check.MaxDistance())
                self.pcurve_count += 1
                self.pcurve_checks.append({"loop": loop_index,
                    "coedge": coedge.index if coedge is not None else None,
                    "pcurve": saved.raw.index if saved is not None else None,
                    "max_deviation_mm": check.MaxDistance(), "tolerance_mm": limit,
                    "source_edge_bound": source_limit})
                if associated:
                    self.associated_pcurves.append(dict(curve=associated.curve.index,
                        coedge=coedge.index, surface=geometry.source_surface,
                        max_deviation_mm=check.MaxDistance(), tolerance_mm=limit,
                        saved_uv_fit_tolerance_source_units=saved.fit_tolerance if saved is not None else None,
                        source_3d_fit_tolerance_source_units=associated.curve.fit_tolerance,
                        method=('unchanged saved UV locus and independent saved UV fit bound; 3D fit checked separately'
                                if saved is not None else 'saved 3D fit projected only onto its checked associated support')))
                if inline:
                    self.inline_pcurves.append(dict(coedge=coedge.index, edge=coedge.edge.index,
                        surface=geometry.source_surface, value_start=inline.value_start, value_end=inline.value_end,
                        max_deviation_mm=check.MaxDistance(), tolerance_mm=limit))
                if saved is not None:
                    self.saved_pcurves.append({"pcurve": saved.raw.index, "coedge": coedge.index,
                        "surface": geometry.source_surface, "support_subtype": saved.support.index,
                        "max_deviation_mm": check.MaxDistance(), "tolerance_mm": limit,
                        "saved_fit_tolerance_source_units": saved.fit_tolerance,
                        "degree": saved.degree, "reversed": saved.reversed,
                        "support_reversed": saved.support_reversed,
                        "method": "saved spline UV curve; same spline support and 3D deviation checked"})
                builder = BRep_Builder()
                builder.UpdateEdge(edge.wrapped, pcurve, surface, location, limit)
                if source_limit is not None or associated is not None or allowance:
                    for vertex in edge.Vertices():
                        builder.UpdateVertex(vertex.wrapped, limit)
                    if source_limit is not None:
                        self.source_edge_tolerances.append({**source_limit, "max_deviation_mm": check.MaxDistance()})
                builder.Range(edge.wrapped, surface, location, first, last)
                builder.SameRange(edge.wrapped, True)
                builder.SameParameter(edge.wrapped, True)
                uv_start = [uv_start[d] + shift[d] for d in range(2)]
                uv_end = [uv_end[d] + shift[d] for d in range(2)]
                if loop_start is None:
                    loop_start = uv_start
                    first_limit = limit
                    first_allowance = allowance
                previous_end = uv_end
                previous_limit = limit
                previous_allowance = allowance
            except CadQueryConversionError:
                raise
            except Exception as error:
                raise CadQueryConversionError(
                    f"loop ${loop_index}: boundary projection failed", code="geometry.pcurve_projection") from error
        if previous_end is None or loop_start is None:
            raise CadQueryConversionError("empty boundary")
        for d, period in enumerate(periods):
            delta = previous_end[d] - loop_start[d]
            if period is not None:
                delta = (delta + period / 2) % period - period / 2
            if abs(delta) > parameter_tolerance * 10:
                closing = list(loop_start)
                for axis, axis_period in enumerate(periods):
                    if axis_period is not None:
                        closing[axis] += round((previous_end[axis] - loop_start[axis]) / axis_period) * axis_period
                if self._singular_join(surface, previous_end, closing, coedges[-1] if coedges else None,
                                       coedges[0] if coedges else None):
                    singular.append((len(edges), previous_end, closing, surface.Value(*closing),
                                     max(previous_limit, first_limit), "singular_point_of_source_support"))
                    break
                self._check_tolerant_join(previous_end,closing,coedges[-1] if coedges else None,
                    coedges[0] if coedges else None,geometry,placement,max(previous_limit,first_limit),loop_index,
                    approximated=bool(previous_allowance or first_allowance))
                if (previous_allowance or first_allowance) and self._singular_segment(
                        surface, previous_end, closing, max(previous_limit, first_limit)):
                    singular.append((len(edges), previous_end, closing, surface.Value(*closing),
                                     max(previous_limit, first_limit), "singular_point_of_stored_fit"))
                break
        return singular

    def _singular_join(self, surface, start, end, previous_coedge, current_coedge) -> bool:
        """Whether a UV gap lies on a singular point of the support itself.

        A sphere pole has one 3D point for a whole iso-segment of its chart.
        Two trims that end at the same source vertex there keep distinct UV
        ends. That gap is exact at the model resolution and is not a tolerant
        join; a degenerated edge closes it.
        """
        if previous_coedge is None or current_coedge is None:
            return False
        before = self._require(previous_coedge.edge, EdgeEntity, context='UV join')
        after = self._require(current_coedge.edge, EdgeEntity, context='UV join')
        end_vertex = before.start_vertex if previous_coedge.reversed else before.end_vertex
        start_vertex = after.end_vertex if current_coedge.reversed else after.start_vertex
        return end_vertex == start_vertex and self._singular_segment(surface, start, end, self.tolerance)

    def _degenerated_edge(self, surface, start, end, point, limit):
        """An edge without a 3D curve along a UV segment that the surface maps to one point."""
        from OCP.BRep import BRep_Builder
        from OCP.Geom2d import Geom2d_Line
        from OCP.TopAbs import TopAbs_FORWARD, TopAbs_REVERSED
        from OCP.TopLoc import TopLoc_Location
        from OCP.TopoDS import TopoDS_Edge, TopoDS_Vertex
        from OCP.gp import gp_Dir2d, gp_Pnt2d
        length = math.hypot(end[0] - start[0], end[1] - start[1])
        line = Geom2d_Line(gp_Pnt2d(start[0], start[1]),
                           gp_Dir2d((end[0] - start[0]) / length, (end[1] - start[1]) / length))
        builder = BRep_Builder()
        vertex = TopoDS_Vertex()
        builder.MakeVertex(vertex, point, limit)
        edge = TopoDS_Edge()
        builder.MakeEdge(edge)
        builder.UpdateEdge(edge, line, surface, TopLoc_Location(), limit)
        builder.Degenerated(edge, True)
        builder.Add(edge, vertex.Oriented(TopAbs_FORWARD))
        builder.Add(edge, vertex.Oriented(TopAbs_REVERSED))
        builder.Range(edge, 0., length)
        return self.cq.Edge(edge)

    @staticmethod
    def _singular_segment(surface, start, end, limit) -> bool:
        """Whether the surface collapses the UV segment to a point but not its neighbours."""
        def length(a, b):
            points = [surface.Value(a[0] + (b[0] - a[0]) * i / 4, a[1] + (b[1] - a[1]) * i / 4) for i in range(5)]
            return sum(points[i].Distance(points[i + 1]) for i in range(4))
        if length(start, end) > limit:
            return False
        bounds = surface.Bounds()
        # Step across the segment: a regular neighbour iso-segment has real length.
        axis = 1 if abs(end[0] - start[0]) >= abs(end[1] - start[1]) else 0
        low, high = bounds[2 * axis], bounds[2 * axis + 1]
        if not math.isfinite(low + high):
            return False
        for step in (0.05, -0.05):
            offset = step * (high - low)
            a, b = list(start), list(end)
            a[axis] += offset
            b[axis] += offset
            if low <= a[axis] <= high and length(a, b) > 10 * limit:
                return True
        return False

    def _isoparametric_pcurve(self, curve, surface, first, last, uv_bounds=None):
        """Straight UV line of a boundary that is an isoparametric curve of a spline surface.

        The ends of ``curve`` are inverted on the surface; when they share one
        parameter, the line between them, linear in the 3D parameter, is the
        candidate. It is returned with its deviation check only when that
        check holds the model resolution over the whole interval, so it is
        accepted under the same test as a projected curve. An end on the
        closing parameter of a closed surface has two images, and an inverted
        end can be an image outside the surface or its saved chart; these are
        left to the projector, as is every other case.
        """
        from OCP.Adaptor3d import Adaptor3d_CurveOnSurface
        from OCP.Geom import Geom_BSplineSurface, Geom_RectangularTrimmedSurface
        from OCP.Geom2d import Geom2d_BSplineCurve
        from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
        from OCP.GeomAdaptor import GeomAdaptor_Curve, GeomAdaptor_Surface
        from OCP.GeomLib import GeomLib_CheckCurveOnSurface
        from OCP.ShapeAnalysis import ShapeAnalysis_Surface
        from OCP.TColgp import TColgp_Array1OfPnt2d
        from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
        from OCP.gp import gp_Pnt2d
        basis = surface.BasisSurface() if isinstance(surface, Geom_RectangularTrimmedSurface) else surface
        if not isinstance(basis, Geom_BSplineSurface):
            return None, None
        try:
            held = self._uv_inversion
            if held is None or held[0] is not surface:
                held = self._uv_inversion = (surface, ShapeAnalysis_Surface(surface))
            analysis = held[1]
            ends = []
            for parameter in (first, last):
                uv = analysis.ValueOfUV(curve.Value(parameter), self.tolerance)
                if not analysis.Gap() <= self.tolerance:
                    return None, None
                ends.append((uv.X(), uv.Y()))
            (u_start, v_start), (u_end, v_end) = ends
            scale = max(1., abs(u_start), abs(u_end), abs(v_start), abs(v_end))
            same_u, same_v = (abs(u_start - u_end) <= 1e-9 * scale, abs(v_start - v_end) <= 1e-9 * scale)
            if same_u == same_v:
                return None, None  # Not along one parameter, or a closed curve.
            u_low, u_high, v_low, v_high = surface.Bounds()
            slack = 1e-9 * scale
            for closed, values, bounds in ((surface.IsUClosed(), (u_start, u_end), (u_low, u_high)),
                                           (surface.IsVClosed(), (v_start, v_end), (v_low, v_high))):
                if closed and any(abs(value - bound) <= slack for value in values for bound in bounds):
                    return None, None
            charts = [(u_low, u_high, v_low, v_high)]
            if uv_bounds is not None:
                charts.append(tuple(uv_bounds[:4]))
            for chart in charts:
                if not (all(chart[0] - slack <= value <= chart[1] + slack for value in (u_start, u_end))
                        and all(chart[2] - slack <= value <= chart[3] + slack for value in (v_start, v_end))):
                    return None, None

            def settle(value, lower, upper):
                # The inversion ends within its own roundoff of a chart bound.
                for chart in charts:
                    for bound in (chart[lower], chart[upper]):
                        if abs(value - bound) <= slack:
                            return bound
                return value

            def shared(one, other, lower, upper):
                # The one value of the parameter that the curve keeps.
                one, other = settle(one, lower, upper), settle(other, lower, upper)
                bounds = {chart[index] for chart in charts for index in (lower, upper)}
                return one if one in bounds else other if other in bounds else (one + other) / 2

            if same_u:
                u_start = u_end = shared(u_start, u_end, 0, 1)
                v_start, v_end = settle(v_start, 2, 3), settle(v_end, 2, 3)
            else:
                v_start = v_end = shared(v_start, v_end, 2, 3)
                u_start, u_end = settle(u_start, 0, 1), settle(u_end, 0, 1)
            poles = TColgp_Array1OfPnt2d(1, 2)
            poles.SetValue(1, gp_Pnt2d(u_start, v_start))
            poles.SetValue(2, gp_Pnt2d(u_end, v_end))
            knots = TColStd_Array1OfReal(1, 2)
            knots.SetValue(1, first)
            knots.SetValue(2, last)
            multiplicities = TColStd_Array1OfInteger(1, 2)
            multiplicities.SetValue(1, 2)
            multiplicities.SetValue(2, 2)
            pcurve = Geom2d_BSplineCurve(poles, knots, multiplicities, 1, False)
            check = GeomLib_CheckCurveOnSurface(GeomAdaptor_Curve(curve, first, last))
            check.Perform(Adaptor3d_CurveOnSurface(
                Geom2dAdaptor_Curve(pcurve, first, last), GeomAdaptor_Surface(surface)))
            if check.IsDone() and math.isfinite(check.MaxDistance()) and check.MaxDistance() <= self.tolerance:
                return pcurve, check
        except Exception:  # OCP raises unrelated Standard_* classes.
            pass
        return None, None

    @staticmethod
    def _sampled_pcurve(curve, surface, first, last, periods, limit, samples=97):
        """Interpolate the surface parameters of points sampled along ``curve``.

        The 2D curve keeps the 3D parameter, so it is same-parameter by
        construction at the samples; the caller checks the deviation between.
        """
        from OCP.Geom2dAPI import Geom2dAPI_Interpolate
        from OCP.ShapeAnalysis import ShapeAnalysis_Surface
        from OCP.TColgp import TColgp_HArray1OfPnt2d
        from OCP.TColStd import TColStd_HArray1OfReal
        from OCP.gp import gp_Pnt2d
        analysis = ShapeAnalysis_Surface(surface)
        points = TColgp_HArray1OfPnt2d(1, samples)
        parameters = TColStd_HArray1OfReal(1, samples)
        previous = None
        try:
            for i in range(samples):
                t = first + (last - first) * i / (samples - 1)
                point = curve.Value(t)
                uv = (analysis.ValueOfUV(point, limit) if previous is None
                      else analysis.NextValueOfUV(previous, point, limit))
                value = [uv.X(), uv.Y()]
                if previous is not None:
                    for d, period in enumerate(periods):
                        if period is not None:
                            value[d] += round(((previous.X(), previous.Y())[d] - value[d]) / period) * period
                previous = gp_Pnt2d(*value)
                points.SetValue(i + 1, previous)
                parameters.SetValue(i + 1, t)
            interpolation = Geom2dAPI_Interpolate(points, parameters, False, 1e-12)
            interpolation.Perform()
            return interpolation.Curve() if interpolation.IsDone() else None
        except Exception:
            return None

    @staticmethod
    def _span_sampled_pcurve(curve, surface, first, last, periods, limit, per_span=8, most=8000):
        """Surface parameters of a spline boundary, as a cubic through values and derivatives.

        A stored fit of an intersection is a spline of low continuity at its
        knots, and so are its surface parameters: one interpolation through
        evenly spaced samples converges slowly there. Here each knot span is
        cut into ``per_span`` intervals, and on each the cubic is fixed by the
        surface parameters of its two ends and their derivatives, which follow
        from the derivative of the 3D curve and the partials of the surface.
        The pieces meet with one tangent where the 3D curve has one. The 2D
        curve keeps the 3D parameter; the caller checks the deviation.
        ``None`` for another kind of curve or a failure.
        """
        from OCP.Geom import Geom_BSplineCurve, Geom_TrimmedCurve
        from OCP.Geom2d import Geom2d_BSplineCurve
        from OCP.ShapeAnalysis import ShapeAnalysis_Surface
        from OCP.TColgp import TColgp_Array1OfPnt2d
        from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
        from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec
        try:
            basis = curve.BasisCurve() if isinstance(curve, Geom_TrimmedCurve) else curve
            if not isinstance(basis, Geom_BSplineCurve) or basis.IsPeriodic():
                return None
            slack = 1e-9 * max(1., abs(first), abs(last))
            count = basis.NbKnots()
            if first < basis.Knot(1) - slack or last > basis.Knot(count) + slack:
                return None
            # Knot spans of the 3D curve inside the boundary: (start, end, span index).
            spans = []
            for index in range(1, count):
                low, high = max(first, basis.Knot(index)), min(last, basis.Knot(index + 1))
                if high - low > slack:
                    spans.append((low, high, index))
            if not spans or len(spans) * per_span > most:
                return None
            analysis = ShapeAnalysis_Surface(surface)
            point, tangent = gp_Pnt(), gp_Vec()
            on_surface, along_u, along_v = gp_Pnt(), gp_Vec(), gp_Vec()

            def derivative(uv):
                # d(u, v)/dt from dP/dt = Su du/dt + Sv dv/dt.
                surface.D1(uv[0], uv[1], on_surface, along_u, along_v)
                uu, uv_, vv = along_u.Dot(along_u), along_u.Dot(along_v), along_v.Dot(along_v)
                determinant = uu * vv - uv_ * uv_
                if not determinant > 1e-12 * uu * vv or not uu * vv > 0.:
                    raise ValueError("singular surface parameters")
                a, b = tangent.Dot(along_u), tangent.Dot(along_v)
                return ((a * vv - b * uv_) / determinant, (b * uu - a * uv_) / determinant)

            previous = None
            # Per sample: parameter, (u, v), derivative arriving, derivative leaving.
            samples = []
            for low, high, index in spans:
                for i in range(per_span + 1):
                    t = high if i == per_span else low + (high - low) * i / per_span
                    basis.LocalD1(t, index, index + 1, point, tangent)
                    if i == 0 and samples:
                        value = samples[-1][1]
                    else:
                        uv = (analysis.ValueOfUV(point, limit) if previous is None
                              else analysis.NextValueOfUV(previous, point, limit))
                        if not analysis.Gap() <= limit:
                            return None
                        found = [uv.X(), uv.Y()]
                        if previous is not None:
                            for d, period in enumerate(periods):
                                if period is not None:
                                    found[d] += round(((previous.X(), previous.Y())[d] - found[d]) / period) * period
                        value = tuple(found)
                        previous = gp_Pnt2d(*value)
                    slope = derivative(value)
                    if i == 0 and samples:
                        samples[-1][3] = slope  # Leaving the knot, in the next span.
                    else:
                        samples.append([t, value, slope, slope])
            poles, knots, multiplicities = [samples[0][1]], [samples[0][0]], [4]
            for (t0, start, _, leaving), (t1, end, arriving, onward) in zip(samples, samples[1:]):
                third = (t1 - t0) / 3.
                poles.append((start[0] + third * leaving[0], start[1] + third * leaving[1]))
                poles.append((end[0] - third * arriving[0], end[1] - third * arriving[1]))
                knots.append(t1)
                scale = max(1., abs(arriving[0]), abs(arriving[1]), abs(onward[0]), abs(onward[1]))
                if max(abs(arriving[0] - onward[0]), abs(arriving[1] - onward[1])) > 1e-9 * scale:
                    poles.append(end)  # Two tangents at this knot of the 3D curve.
                    multiplicities.append(3)
                else:
                    multiplicities.append(2)
            poles.append(samples[-1][1])
            multiplicities[-1] = 4  # The last sample has one tangent, so no pole was added for it.
            if len(poles) != sum(multiplicities) - 4:
                return None
            pole_array = TColgp_Array1OfPnt2d(1, len(poles))
            for index, pole in enumerate(poles, 1):
                pole_array.SetValue(index, gp_Pnt2d(*pole))
            knot_array = TColStd_Array1OfReal(1, len(knots))
            multiplicity_array = TColStd_Array1OfInteger(1, len(knots))
            for index, (knot, multiplicity) in enumerate(zip(knots, multiplicities), 1):
                knot_array.SetValue(index, knot)
                multiplicity_array.SetValue(index, multiplicity)
            pcurve = Geom2d_BSplineCurve(pole_array, knot_array, multiplicity_array, 3, False)
            if abs(pcurve.FirstParameter() - first) > slack or abs(pcurve.LastParameter() - last) > slack:
                return None
            return pcurve
        except Exception:  # OCP raises unrelated Standard_* classes.
            return None

    @staticmethod
    def _check_uv_trim(pcurve, first, last, bounds, loop_index):
        from OCP.Bnd import Bnd_Box2d
        from OCP.BndLib import BndLib_Add2dCurve
        from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
        from OCP.GeomAbs import (GeomAbs_Line, GeomAbs_Circle, GeomAbs_Ellipse,
                                 GeomAbs_Parabola, GeomAbs_Hyperbola,
                                 GeomAbs_BezierCurve, GeomAbs_BSplineCurve)
        if Geom2dAdaptor_Curve(pcurve).GetType() not in (
                GeomAbs_Line, GeomAbs_Circle, GeomAbs_Ellipse, GeomAbs_Parabola,
                GeomAbs_Hyperbola, GeomAbs_BezierCurve, GeomAbs_BSplineCurve):
            raise CadQueryConversionError("unqualified spline trim bound representation",
                                          code="geometry.spline_trim_outside_domain")
        # A conservative bound, including spline control points, checks the
        # whole trim. Endpoint-only checks miss curves leaving the saved UV box.
        box = Bnd_Box2d()
        BndLib_Add2dCurve.Add_s(pcurve, first, last, 0., box)
        box.SetGap(0.)
        xmin, ymin, xmax, ymax = box.Get()
        for lower, upper, allowed_lower, allowed_upper in (
                (xmin, xmax, bounds[0], bounds[1]),
                (ymin, ymax, bounds[2], bounds[3])):
            roundoff = max(1e-10, 64 * math.ulp(max(1., abs(allowed_lower), abs(allowed_upper))))
            if (not math.isfinite(lower + upper)
                    or lower < allowed_lower - roundoff or upper > allowed_upper + roundoff):
                raise CadQueryConversionError(
                    f"loop ${loop_index}: complete trim is not inside saved spline UV bounds",
                    code="geometry.spline_trim_outside_domain")

    def _wire(
        self,
        loop: LoopEntity,
        placement: _Placement,
        surface_geometry: _CylinderGeometry | None = None,
    ):
        coedges = self._coedges(loop)
        edges = tuple(self._edge(coedge, placement) for coedge in coedges)
        if surface_geometry is not None:
            singular = self._attach_surface_pcurves(
                edges, surface_geometry, loop_index=loop.index, coedges=coedges, placement=placement
            )
            if singular:
                # A fitted support that runs out to a point leaves a UV gap at
                # the shared source vertex; OCCT closes it with a degenerated edge.
                edges = list(edges)
                for position, start, end, point, limit, method in sorted(singular, key=lambda item: -item[0]):
                    edges.insert(position, self._degenerated_edge(surface_geometry.surface, start, end, point, limit))
                    self.degenerate_edges.append({"loop": loop.index, "position": position,
                        "uv": (tuple(start), tuple(end)), "method": method})
                edges = tuple(edges)
        try:
            wire = self.cq.Wire.assembleEdges(edges)
        except Exception as error:
            raise CadQueryConversionError(
                f"loop ${loop.index}: CadQuery could not assemble the wire"
            ) from error
        if not wire.IsClosed():
            raise CadQueryConversionError(f"loop ${loop.index}: wire is not closed")
        if not wire.isValid():
            raise CadQueryConversionError(f"loop ${loop.index}: wire is invalid")
        return wire

    def _plane_face(
        self, face: FaceEntity, loops: tuple[LoopEntity, ...], placement: _Placement
    ):
        coedges = [coedge for loop in loops for coedge in self._coedges(loop)]
        # A boundary read by the layout-only reader lies on the saved plane
        # within its checked source bounds, like one with an inline curve.
        if any(self._inline_curve(coedge) or coedge.index in self._boundary_views for coedge in coedges):
            from ._supported_curves import support_geometry
            from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
            geometry = support_geometry(self, self._resolve_geometry(face.surface), placement)
            wires = tuple(self._wire(loop, placement, geometry) for loop in loops)
            builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, True)
            for wire in wires[1:]:
                builder.Add(wire.wrapped)
            if not builder.IsDone():
                raise CadQueryConversionError('tolerant planar face failed',code='geometry.face_invalid')
            return self._oriented_plane_face(face, loops, self.cq.Face(builder.Face()), wires)
        wires = tuple(self._wire(loop, placement) for loop in loops)
        try:
            return self.cq.Face.makeFromWires(wires[0], list(wires[1:]))
        except Exception as error:
            # Only for a boundary the kernel's own planarity test turned down.
            result = self._plane_face_within_resolution(face, loops, wires, placement)
            if result is not None:
                return result
            raise CadQueryConversionError(
                f"face ${face.index}: CadQuery could not build the planar face"
            ) from error

    def _oriented_plane_face(self, face: FaceEntity, loops, result, wires):
        """Orient the wires of a face built on its stored plane and apply the face sense."""
        if len(wires) > 1:
            from OCP.ShapeFix import ShapeFix_Face
            orienter = ShapeFix_Face(result.wrapped)
            if orienter.FixOrientation():
                oriented = self.cq.Face(orienter.Face())
                # Plane wires may only reverse: no new/deleted geometry.
                if (len(oriented.Wires()) != len(wires)
                        or len(oriented.Edges()) != len(result.Edges()) or any(
                            not any(e.wrapped.IsSame(v.wrapped) for v in oriented.Edges())
                            for e in result.Edges())):
                    raise CadQueryConversionError('planar wire orientation changed topology',
                                                  code='geometry.face_invalid')
                self.plane_wire_orientations.append(dict(face=face.index, loops=[l.index for l in loops]))
                result = oriented
        return self._reverse_face(result) if face.reversed else result

    def _plane_face_within_resolution(self, face: FaceEntity, loops, wires, placement: _Placement):
        """Build a planar face on its stored plane when the boundary reaches it within resabs.

        The kernel accepts a boundary as planar at the tolerance of its own
        edges. A boundary that the source kernel kept on the plane within the
        model resolution can miss that test. The stored plane is the surface
        of record, so the face is built on it and the edges take the deviation
        as their tolerance. Returns None for an open wire, a placement that
        does not keep the plane frame, or a boundary that leaves the plane by
        more than the model resolution.
        """
        from ._supported_curves import support_geometry
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.BRepLib import BRepLib
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS

        if not all(wire.IsClosed() for wire in wires):
            return None
        try:
            geometry = support_geometry(self, self._resolve_geometry(face.surface), placement)
        except CadQueryConversionError:
            return None

        def edges(shape):
            explorer = TopExp_Explorer(shape, TopAbs_EDGE)
            while explorer.More():
                yield TopoDS.Edge_s(explorer.Current())
                explorer.Next()

        plane = geometry.surface.Pln()

        def off_plane(edge):
            curve = BRepAdaptor_Curve(edge)
            first, last = curve.FirstParameter(), curve.LastParameter()
            return max(plane.Distance(curve.Value(first + (last - first) * step / _PLANE_BOUNDARY_SAMPLES))
                       for step in range(_PLANE_BOUNDARY_SAMPLES + 1))

        deviation = max((off_plane(edge) for wire in wires for edge in edges(wire.wrapped)), default=0.0)
        if deviation > self.tolerance:
            return None
        builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, True)
        for wire in wires[1:]:
            builder.Add(wire.wrapped)
        if not builder.IsDone():
            return None
        shape = builder.Face()
        # The edges carry the kernel's default tolerance. Their curves on this
        # plane need the measured one, between the sampled points too.
        BRepLib.SameParameter_s(shape, self.tolerance, True)
        # An edge without a curve on the plane keeps its tolerance there. One
        # that leaves the plane by more than that takes the model resolution,
        # which bounds the deviation measured above, and so do its vertices.
        raised = BRep_Builder()
        for edge in edges(shape):
            if off_plane(edge) > BRep_Tool.Tolerance_s(edge):
                raised.UpdateEdge(edge, self.tolerance)
                ends = TopExp_Explorer(edge, TopAbs_VERTEX)
                while ends.More():
                    raised.UpdateVertex(TopoDS.Vertex_s(ends.Current()), self.tolerance)
                    ends.Next()
        if any(BRep_Tool.Tolerance_s(edge) > self.tolerance for edge in edges(shape)):
            return None
        result = self._oriented_plane_face(face, loops, self.cq.Face(shape), wires)
        if not result.isValid():
            return None
        self.plane_resolution_faces.append({"face": face.index, "deviation": deviation})
        return result

    def _cone_geometry(
        self, face: FaceEntity, surface: ConeSurfaceEntity, placement: _Placement
    ) -> _ConeGeometry:
        if not surface.is_circular() and not surface.is_cylinder():
            raise CadQueryConversionError(
                f"face ${face.index}: elliptical cones require a qualified rational surface",
                code="geometry.elliptical_cone_unsupported")
        if (surface.parameter_scale <= 0 or surface.reference_radius <= 0
            or not math.isclose(surface.sin_half_angle**2 + surface.cos_half_angle**2, 1, abs_tol=1e-9)
            or abs(surface.cos_half_angle) <= 1e-12):
            raise CadQueryConversionError(f"face ${face.index}: invalid cone scale/angle")
        if not placement.preserves_circles:
            raise CadQueryConversionError(
                f"face ${face.index}: sheared cylinder/cone placement is not supported"
            )

        from OCP.Geom import Geom_ConicalSurface, Geom_CylindricalSurface, Geom_Ellipse, Geom_SurfaceOfLinearExtrusion
        from OCP.gp import gp_Ax2, gp_Ax3, gp_Dir, gp_Pnt

        center = placement.point_vector(surface.center)
        axial_direction = surface.axis * surface.cos_half_angle
        axis = placement.vector(axial_direction).normalized()
        major_axis = placement.vector(surface.major_axis)
        radius = major_axis.magnitude
        x_direction = major_axis.normalized()
        if not math.isclose(
            axis.dot(x_direction), 0.0, abs_tol=1e-9, rel_tol=0.0
        ):
            raise CadQueryConversionError(
                f"face ${face.index}: cylinder/cone axes are not perpendicular"
            )
        y_direction = axis.cross(x_direction).normalized()
        try:
            axis_system = gp_Ax3(
                gp_Pnt(center.x, center.y, center.z),
                gp_Dir(axis.x, axis.y, axis.z),
                gp_Dir(x_direction.x, x_direction.y, x_direction.z),
            )
            if not surface.is_circular():
                if not 0 < abs(surface.ratio) <= 1:
                    raise CadQueryConversionError("elliptical cylinder ratio outside (0, 1]")
                ellipse = Geom_Ellipse(gp_Ax2(axis_system.Location(), axis_system.Direction(), axis_system.XDirection()),
                                       radius, radius * abs(surface.ratio))
                ocp_surface = Geom_SurfaceOfLinearExtrusion(ellipse, axis_system.Direction())
                return _EllipseCylinderGeometry(ocp_surface, center, axis, x_direction, y_direction,
                                                radius, self.tolerance, radius * abs(surface.ratio))
            elif surface.is_cylinder():
                ocp_surface = Geom_CylindricalSurface(axis_system, radius)
            else:
                semi_angle = math.atan2(
                    surface.sin_half_angle, abs(surface.cos_half_angle)
                )
                ocp_surface = Geom_ConicalSurface(
                    axis_system, semi_angle, radius
                )
        except Exception as error:
            raise CadQueryConversionError(
                f"face ${face.index}: CadQuery could not build the cylinder/cone"
            ) from error
        return _ConeGeometry(
            ocp_surface,
            center,
            axis,
            x_direction,
            y_direction,
            radius,
            self.tolerance,
            surface.sin_half_angle,
            abs(surface.cos_half_angle),
            radius,
            _ON_SURFACE_ALLOWANCE_MM,
        )

    def _is_section_loop(self, loop: LoopEntity) -> bool:
        """One closed circle or ellipse: a complete section of a revolved support."""
        coedges = self._coedges(loop)
        if len(coedges) != 1:
            return False
        edge = self._require(
            coedges[0].edge, EdgeEntity, context=f"loop ${loop.index}"
        )
        curve = self._resolve_geometry(edge.curve)
        return (isinstance(curve, EllipseCurveEntity)
                and edge.start_vertex.index == edge.end_vertex.index)

    def _is_full_revolution_face(self, loops: tuple[LoopEntity, ...]) -> bool:
        return len(loops) == 2 and all(self._is_section_loop(loop) for loop in loops)

    def _reverse_face(self, face):
        from OCP.TopoDS import TopoDS

        return self.cq.Face(TopoDS.Face_s(face.wrapped.Reversed()))

    def _face_on_natural_side(self, surface, loops, wires, flip, placement):
        """Trim ``surface`` by every source loop on the side of its own normal.

        The face lies to the left of each loop seen from its normal. A face
        that will be flipped afterwards gets every loop reversed here, so that
        the flip restores the source senses. No wire is reversed by OCCT: its
        inside test turns the first wire only, which is arbitrary for loops
        that wind around a periodic surface.

        Two kinds of face keep the inside test of OCCT as before, and their
        repair is not checked against the source senses:

        - a face that uses an edge twice (a seam): its two uses run in opposite
          senses on one curve, so the senses of that loop give no single side;
        - a face under a mirroring placement: it turns every loop sense against
          the surface normal, which this construction does not follow.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopoDS import TopoDS

        edges = [coedge.edge.index for loop in loops for coedge in self._coedges(loop)]
        if len(edges) != len(set(edges)) or placement.orientation_sign < 0:
            builder = BRepBuilderAPI_MakeFace(surface, wires[0].wrapped, True)
            for wire in wires[1:]:
                builder.Add(wire.wrapped)
            builder.Build()
            return builder

        def natural(wire):
            return TopoDS.Wire_s(wire.wrapped.Reversed()) if flip else wire.wrapped

        builder = BRepBuilderAPI_MakeFace(surface, natural(wires[0]), False)
        for wire in wires[1:]:
            builder.Add(natural(wire))
        builder.Build()
        self._loop_senses_kept = True  # A repair of this face must keep the source coedge senses.
        return builder

    def _cone_face(
        self,
        face: FaceEntity,
        surface: ConeSurfaceEntity,
        loops: tuple[LoopEntity, ...],
        placement: _Placement,
    ):
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopoDS import TopoDS

        if not surface.is_circular() and not surface.is_cylinder():
            return self._elliptical_cone_face(face, surface, loops, placement)
        geometry = self._cone_geometry(face, surface, placement)
        seams = len(self.periodic_seam_faces)
        from ._cylinder_slits import cylinder_slit_face
        slit_face = cylinder_slit_face(self, face, surface, loops, placement, geometry)
        if slit_face is not None:
            # The slit builder already orients the face by its lower rim's
            # coedge direction (the ACIS loop rule, which carries the face
            # sense); a further flip would apply the sense twice.
            return slit_face
        apex_face = self._cone_apex_face(face, surface, loops, placement, geometry)
        if apex_face is not None:
            return apex_face
        flip = face.reversed != (surface.cos_half_angle < 0)
        try:
            isosections = self._is_full_revolution_face(loops)
            oblique_sections = False
            if isosections:
                wires = tuple(self._wire(loop, placement) for loop in loops)
                v_parameters: list[float] = []
                for wire in wires:
                    for edge in wire.Edges():
                        adaptor = BRepAdaptor_Curve(edge.wrapped)
                        values = []
                        for fraction in (0, .125, .25, .375, .5, .625, .75, .875, 1):
                            point = adaptor.Value(adaptor.FirstParameter() + fraction *
                                                  (adaptor.LastParameter() - adaptor.FirstParameter()))
                            _, v_parameter = geometry.uv(Vec3(point.X(), point.Y(), point.Z()))
                            values.append(v_parameter)
                        if surface.is_cylinder() and surface.is_circular():
                            # A plane or a torus bend beside the band keeps the source circle, so the
                            # level cut at values[0] may replace it only within the model tolerance. The
                            # samples can fall short of the largest distance by 6 %; a rim that close to
                            # the limit is cut level, and sewing decides.
                            if max(abs(value - values[0]) for value in values) > geometry.tolerance:
                                isosections = False
                                oblique_sections = True
                        elif max(values) - min(values) > geometry.tolerance * 10:
                            raise CadQueryConversionError("full revolution boundary is not an isocurve")
                        v_parameters.append(values[0])
            if isosections:
                lower_v = min(v_parameters)
                upper_v = max(v_parameters)
                builder = BRepBuilderAPI_MakeFace(
                    geometry.surface,
                    0.0,
                    2.0 * math.pi,
                    lower_v,
                    upper_v,
                    geometry.tolerance,
                )
            else:
                wires = self._cone_wires(face, surface, loops, placement, geometry)
                if oblique_sections and placement.orientation_sign < 0:
                    # The mirror turned every loop against the surface normal. The rims are turned back
                    # together, unless the flip below does it, and the seam is checked against them.
                    if not flip:
                        wires = tuple(self.cq.Wire(TopoDS.Wire_s(wire.wrapped.Reversed())) for wire in wires)
                    builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, False)
                    builder.Add(wires[1].wrapped)
                    builder.Build()
                else:
                    builder = self._face_on_natural_side(geometry.surface, loops, wires, flip, placement)
            if not builder.IsDone():
                raise ValueError(f"OCP face builder error {builder.Error()}")
            result = built = self.cq.Face(builder.Face())
            if not result.isValid() and surface.is_circular():
                from ._analytic_seams import cylinder_seam_face
                repaired = cylinder_seam_face(self, face, loops, wires, geometry, result, placement,
                                              elliptic_sections=oblique_sections)
                if repaired is not None:
                    result = repaired
            if not result.isValid() and not isosections:
                # Only a face the constructions above could not build is
                # rebuilt as a patch; what they build is left as it is.
                placed = self._patch_face(face, loops, wires, geometry)
                if placed is not None:
                    result = placed
            lines = kept_lines(loops)
            if lines and result.isValid() and seam_meets_a_line(result, lines):
                # The seam of the chart lies on a line that the face will keep inside: place it clear of the line.
                from ._analytic_seams import periodic_seam_face
                untouched = self._trial(lambda: tuple(self._wire(loop, placement) for loop in loops))
                replaced = len(self.periodic_seam_faces)
                moved = periodic_seam_face(self, face, loops, untouched, geometry, placement)
                if moved is not None:
                    result = moved
                    del self.periodic_seam_faces[seams:replaced]  # The first seam is not in the result.
            if isosections and result is built and result.isValid():
                # Evidence only: an isocircle of the band replaces each coedge's trim.
                self.pcurve_checks.extend(self._band_rim_checks(loops, wires, v_parameters, geometry))
        except CadQueryConversionError:
            raise
        except Exception as error:
            raise CadQueryConversionError(
                f"face ${face.index}: CadQuery could not trim the cylinder/cone surface"
            ) from error
        # ACIS cone sense: away from the axis for cos > 0, toward it for
        # cos < 0; the OCCT surface (frame axis axis*cos) always points away,
        # and surface.reversed is ACIS reverse_u, a parameter direction.
        if flip:
            result = self._reverse_face(result)
        return result

    def _band_rim_checks(self, loops, wires, heights, geometry) -> list[dict]:
        """How far each full source circle lies from the isocircle that bounds the band in its place.

        ``heights`` are the two constant heights the band was cut at, one per
        rim. The UV line of that isocircle starts at the angle of the curve's
        first point and turns with the curve. The unchanged source curve is
        compared with it over the whole turn, by the check every attached UV
        curve gets, and held to the model resolution. That check searches for
        the maximum and can stop about one percent short of it, so evenly
        spaced points are measured as well and the larger value counts; what
        lies between two of them can exceed it by well under a thousandth.
        Points are compared at equal parameters: a source that runs at another
        speed can only make the deviation larger than the distance of the two
        curves. A rim whose check does not finish gets no row, so its evidence
        stays missing; ``unfinished_band_rims`` says why.
        """
        from OCP.BRep import BRep_Tool
        from OCP.Geom2d import Geom2d_Line
        from OCP.gp import gp_Dir2d, gp_Pnt2d
        from ._supported_curves import deviation
        rows = []
        for loop, wire, height in zip(loops, wires, heights, strict=True):
            try:
                coedge, = self._coedges(loop)
                edge, = wire.Edges()
                first, last = BRep_Tool.Range_s(edge.wrapped)
                curve = BRep_Tool.Curve_s(edge.wrapped, 0., 0.)
                angles = []
                for parameter in (first, first + (last - first) / 8):
                    point = curve.Value(parameter)
                    angles.append(geometry.uv(Vec3(point.X(), point.Y(), point.Z()))[0])
                # An eighth of a turn: the shorter way round tells the direction, also across the chart join.
                sense = 1. if (angles[1] - angles[0]) % (2 * math.pi) < math.pi else -1.
                isocircle = Geom2d_Line(gp_Pnt2d(angles[0] - sense * first, height), gp_Dir2d(sense, 0.))
                maximum = deviation(curve, isocircle, geometry.surface, first, last)
                for step in range(_BAND_RIM_SAMPLES):
                    parameter = first + (last - first) * step / _BAND_RIM_SAMPLES
                    uv = isocircle.Value(parameter)
                    distance = curve.Value(parameter).Distance(geometry.surface.Value(uv.X(), uv.Y()))
                    if not math.isfinite(distance):
                        raise ValueError("a sample has no finite distance")
                    maximum = max(maximum, distance)
            except Exception as error:  # OCP raises unrelated Standard_* classes. Recorded, so it is not unnoticed.
                self.unfinished_band_rims.append({"loop": loop.index, "reason": f"{type(error).__name__}: {error}"})
                continue
            rows.append({"loop": loop.index, "coedge": coedge.index, "pcurve": None,
                         "max_deviation_mm": maximum, "tolerance_mm": self.tolerance,
                         "source_edge_bound": None})
        return rows

    def _record_marks(self):
        """Where the record lists and UV counters stand, to undo a trial."""
        return ({name: len(value) for name, value in vars(self).items() if isinstance(value, list)},
                (self.pcurve_count, self.pcurve_max_deviation))

    def _drop_records(self, marks) -> None:
        lists, scalars = marks
        for name, length in lists.items():
            del getattr(self, name)[length:]
        self.pcurve_count, self.pcurve_max_deviation = scalars

    def _trial(self, build):
        """Run a construction that only measures, and drop the records it left."""
        marks = self._record_marks()
        try:
            return build()
        finally:
            self._drop_records(marks)

    def _chart_slack(self, geometry) -> tuple[float, float]:
        """Roundoff allowed when UV boxes are compared: an angle and a length."""
        return max(1e-9, self.tolerance / max(geometry.radius, 1.0)), self.tolerance

    def _wire_chart(self, wire, surface):
        """UV box of a wire that does not wind around ``surface``, and its UV curves.

        Returns ``(lower, upper, curves, area)``; ``None`` when an edge has no
        UV curve on the surface or the wire winds around it. An edge used
        twice by the wire is listed once: it has one stored UV curve. ``area``
        is the signed UV area the wire encloses (Green's theorem over its
        oriented edges): positive when the wire runs counterclockwise in the
        chart, as the boundary of a forward face does, negative for a hole.
        """
        from OCP.BRep import BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_REVERSED
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        lower, upper = [math.inf, math.inf], [-math.inf, -math.inf]
        winding, area, seen, stored = 0.0, 0.0, [], []
        explorer = TopExp_Explorer(wire.wrapped, TopAbs_EDGE)
        while explorer.More():
            edge = TopoDS.Edge_s(explorer.Current())
            explorer.Next()
            first, last = BRep_Tool.Range_s(edge)
            pcurve = BRep_Tool.CurveOnSurface_s(edge, surface, edge.Location(), 0., 0.)
            if pcurve is None:
                return None
            sense = -1.0 if edge.Orientation() == TopAbs_REVERSED else 1.0
            points = []
            for step in range(_PATCH_SAMPLES + 1):
                point = pcurve.Value(first + (last - first) * step / _PATCH_SAMPLES)
                points.append((point.X(), point.Y()))
                for axis, value in enumerate(points[-1]):
                    lower[axis] = min(lower[axis], value)
                    upper[axis] = max(upper[axis], value)
            winding += sense * (points[-1][0] - points[0][0])
            area += sense * sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(points, points[1:])) / 2
            if not any(edge.IsSame(other) for other in seen):
                seen.append(edge)
                stored.append(pcurve)
        if abs(winding) > 1e-9:
            return None
        return lower, upper, stored, area

    @staticmethod
    def _seam_turn(spans, period: float, margin: float):
        """Angle by which a chart must turn so that its seam misses every span.

        ``spans`` are ``(lower, upper)`` angles of the holes. Returns 0.0 when
        the seam already misses them, the middle of the widest free arc
        otherwise, and ``None`` when the holes leave no free arc.
        """
        arcs = []
        for lower, upper in spans:
            length = upper - lower
            if length >= period - 2 * margin:
                return None
            arcs.append(((lower - margin) % period, length + 2 * margin))
        if all(start + length < period for start, length in arcs):
            return 0.0
        # Walk the arcs in order from the end of the one that crosses the seam.
        arcs.sort()
        best, reach = (0.0, 0.0), max(start + length for start, length in arcs) - period
        for start, length in arcs:
            if start - reach > best[1]:
                best = (reach, start - reach)
            reach = max(reach, start + length)
        if best[1] <= 2 * margin:
            return None
        return best[0] + best[1] / 2

    def _cone_band_with_holes(self, face, surface, loops, placement):
        """Two complete rims and holes on a circular cylinder or cone.

        The rims are built as the face that has only them, which gives the
        chart its seam. Every other loop must be a hole: it does not wind
        around the axis and stays between the rims. A circular support can be
        turned about its axis without moving a point of it, so the chart is
        turned until the seam passes between the holes, and each hole is moved
        by whole periods into the chart. No 3D curve, vertex or trim interval
        changes.

        Returns ``None`` when the face has another shape, carries saved charts
        or UV curves, or when the holes leave the seam no free arc. A face that
        is not built leaves no record behind.
        """
        marks = self._record_marks()
        try:
            result = self._holed_band(face, surface, loops, placement)
        except Exception:  # OCP raises unrelated Standard_* classes.
            result = None
        if result is None:
            self._drop_records(marks)
        return result

    def _holed_band(self, face, surface, loops, placement):
        from dataclasses import replace
        from OCP.BRep import BRep_Tool
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.BRepTools import BRepTools
        from OCP.TopAbs import TopAbs_FORWARD
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Vec2d
        if len(loops) < 3 or any(
                bound is not None and (bound.lower is not None or bound.upper is not None)
                for bound in (surface.profile_range, surface.u_range, surface.v_range)):
            return None
        rims, holes = [], []
        for loop in loops:
            coedges = self._coedges(loop)
            if any(co.raw.type_name != "coedge" or not co.pcurve.is_null for co in coedges):
                return None
            (rims if len(coedges) == 1 and self._is_section_loop(loop) else holes).append(loop)
        if len(rims) != 2 or not holes:
            return None
        period = 2 * math.pi

        def seam_turn(chart_surface):
            geometry = self._cone_geometry(face, chart_surface, placement)
            spans = []
            for loop in holes:
                chart = self._wire_chart(self._wire(loop, placement, geometry), geometry.surface)
                if chart is None:
                    return None
                spans.append((chart[0][0], chart[1][0]))
            return self._seam_turn(spans, period, 16 * self._chart_slack(geometry)[0])

        turn = self._trial(lambda: seam_turn(surface))
        if turn is None:
            return None
        if turn:
            # The sense of the chart angle about the saved axis is not
            # assumed: the turn that frees the seam is the one kept.
            axis = surface.axis.normalized()
            for angle in (turn, -turn):
                major = (surface.major_axis * math.cos(angle)
                         + axis.cross(surface.major_axis) * math.sin(angle))
                turned = replace(surface, major_axis=major)
                if self._trial(lambda: seam_turn(turned)) == 0.0:
                    surface, turn = turned, angle
                    break
            else:
                return None
        band = TopoDS.Face_s(self._cone_face(face, surface, tuple(rims), placement).wrapped)
        # Holes are added to the band as a forward face of its chart; the
        # sense the band was given is put back at the end.
        sense = band.Orientation()
        forward = TopoDS.Face_s(band.Oriented(TopAbs_FORWARD))
        support = BRep_Tool.Surface_s(forward)
        if (not self.cq.Face(forward).isValid() or not support.IsUPeriodic()
                or not forward.Location().IsIdentity()):
            return None
        geometry = replace(self._cone_geometry(face, surface, placement), surface=support)
        lower_u, upper_u, lower_v, upper_v = BRepTools.UVBounds_s(forward)
        slack = self._chart_slack(geometry)
        builder = BRepBuilderAPI_MakeFace(forward)
        moved = []
        for loop in holes:
            wire = self._wire(loop, placement, geometry)
            chart = self._wire_chart(wire, support)
            if chart is None:
                return None
            lower, upper, curves, area = chart
            periods = -math.floor((lower[0] - lower_u + slack[0]) / period)
            if (upper[0] + periods * period > upper_u + slack[0]
                    or lower[1] < lower_v - slack[1] or upper[1] > upper_v + slack[1]
                    or abs(area) <= slack[0] * slack[1]):
                return None
            if periods:
                for pcurve in curves:
                    pcurve.Translate(gp_Vec2d(periods * period, 0.))
                moved.append({"loop": loop.index, "periods": periods})
            # The rims of the band come from its chart, not from a source
            # wire, so the direction of a hole is read from the chart: a
            # hole of a forward face runs clockwise in UV.
            builder.Add(TopoDS.Wire_s(wire.wrapped.Reversed()) if area > 0 else wire.wrapped)
        result = self.cq.Face(TopoDS.Face_s(builder.Face().Oriented(sense)))
        if not result.isValid():
            return None
        self.revolution_hole_faces.append({
            "face": face.index, "rim_loops": [loop.index for loop in rims],
            "hole_loops": [loop.index for loop in holes], "chart_turn": turn, "moved": moved,
            "method": "rims as a seam face; holes placed by a turn of the circular chart "
                      "and whole-period UV translation"})
        return result

    def _patch_face(self, face, loops, wires, geometry):
        """Face whose wires do not wind around a periodic support, or ``None``.

        The UV curves of a wire are continuous along the wire, but each wire
        starts in the base period of the chart. A boundary that crosses the
        chart seam therefore runs past the period, and a hole inside it is left
        one period away, outside that boundary. Such a wire is moved by whole
        periods: S(u + T, v) = S(u, v), so no 3D curve, trim interval or
        tolerance changes. The wire whose UV box holds the others is the
        boundary and is given to the builder first.

        ``None`` when there is one wire, when a wire winds around the support
        (the seam operations handle those), when no wire holds the rest, or
        when the placed wires still do not make a valid face; the UV curves
        are then left where they were.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopoDS import TopoDS, TopoDS_Iterator
        from OCP.gp import gp_Vec2d
        surface = geometry.surface
        if len(wires) < 2 or not surface.IsUPeriodic():
            return None
        period = surface.UPeriod()
        boxes, curves = [], []
        try:
            for wire in wires:
                chart = self._wire_chart(wire, surface)
                if chart is None:
                    return None
                boxes.append(chart[:2])
                curves.append(chart[2])
        except Exception:  # OCP raises unrelated Standard_* classes.
            return None
        slack = self._chart_slack(geometry)

        def turns_into(outer, inner):
            """Whole periods that bring ``inner`` into the UV box of ``outer``."""
            (outer_lower, outer_upper), (lower, upper) = boxes[outer], boxes[inner]
            turns = round((outer_lower[0] + outer_upper[0] - lower[0] - upper[0]) / (2 * period))
            inside = (lower[0] + turns * period >= outer_lower[0] - slack[0]
                      and upper[0] + turns * period <= outer_upper[0] + slack[0]
                      and lower[1] >= outer_lower[1] - slack[1]
                      and upper[1] <= outer_upper[1] + slack[1])
            return turns if inside else None

        def area(index):
            lower, upper = boxes[index]
            return (upper[0] - lower[0]) * (upper[1] - lower[1])

        for outer in sorted(range(len(wires)), key=area, reverse=True):
            rest = [index for index in range(len(wires)) if index != outer]
            turns = [turns_into(outer, index) for index in rest]
            if any(value is None for value in turns):
                continue
            shifts = [(curves[index], value * period) for index, value in zip(rest, turns) if value]
            for stored, shift in shifts:
                for pcurve in stored:
                    pcurve.Translate(gp_Vec2d(shift, 0.))
            result = None
            try:
                builder = BRepBuilderAPI_MakeFace(surface, wires[outer].wrapped, True)
                # The builder turns the first wire around when it bounds the
                # outside (a face reversed against its surface); the wires
                # added after it keep their source direction, so they follow
                # that turn.
                placed = TopoDS_Iterator(builder.Face(), False).Value()
                turned = placed.Orientation() != wires[outer].wrapped.Orientation()
                for index in rest:
                    wire = wires[index].wrapped
                    builder.Add(TopoDS.Wire_s(wire.Reversed()) if turned else wire)
                builder.Build()
                if builder.IsDone():
                    built = self.cq.Face(builder.Face())
                    if built.isValid():
                        result = built
            except Exception:  # OCP raises unrelated Standard_* classes.
                result = None
            if result is None:
                for stored, shift in shifts:
                    for pcurve in stored:
                        pcurve.Translate(gp_Vec2d(-shift, 0.))
                return None
            self.periodic_patch_faces.append({
                "face": face.index, "outer_loop": loops[outer].index,
                "moved": [{"loop": loops[index].index, "periods": value}
                          for index, value in zip(rest, turns) if value],
                "method": "whole-period UV translation; unchanged 3D curves and trim intervals"})
            return result
        return None

    def _elliptical_cone_face(self, face, surface, loops, placement):
        """Two coaxial complete elliptic sections of one positive cone nappe."""
        from dataclasses import replace
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_GTransform
        from OCP.gp import gp_GTrsf, gp_Mat, gp_XYZ
        if not self._is_full_revolution_face(loops) or not 0 < abs(surface.ratio) < 1:
            raise CadQueryConversionError("elliptical cone needs two complete coaxial elliptical sections",
                                          code="geometry.elliptical_cone_unsupported")
        geometry = self._cone_geometry(face, replace(surface, ratio=1.), placement)
        values = []
        for loop in loops:
            coedge = self._coedges(loop)[0]
            edge = self._require(coedge.edge, EdgeEntity, context="elliptical cone")
            curve = self._resolve_geometry(edge.curve)
            center = placement.point_vector(curve.center)
            delta = center - geometry.center
            axial = delta.dot(geometry.axis)
            v = axial / geometry.cos_half_angle
            expected_radius = geometry.reference_radius + v * geometry.sin_half_angle
            major = placement.vector(curve.major_axis)
            normal = placement.vector(curve.normal).normalized()
            if (expected_radius <= self.tolerance
                    or (delta - geometry.axis * axial).magnitude > self.tolerance
                    or abs(abs(normal.dot(geometry.axis)) - 1.) > 1e-10
                    or abs(abs(major.normalized().dot(geometry.x_direction)) - 1.) > 1e-10
                    or abs(major.magnitude - expected_radius) > self.tolerance
                    or abs(abs(curve.ratio) * major.magnitude - abs(surface.ratio) * expected_radius) > self.tolerance):
                raise CadQueryConversionError("elliptical cone boundary is not a source isosection",
                                              code="geometry.elliptical_cone_unsupported")
            self._edge(coedge, placement)
            values.append(v)
        if abs(values[1] - values[0]) <= self.tolerance:
            raise CadQueryConversionError("elliptical cone has an empty section interval")
        circular = BRepBuilderAPI_MakeFace(geometry.surface, 0., 2 * math.pi,
                                          min(values), max(values), self.tolerance)
        # An affine transform of rational conics is exact: OCCT transforms the
        # homogeneous spline representation, without fitting sampled points.
        y = geometry.y_direction
        components = (y.x, y.y, y.z)
        factor = abs(surface.ratio) - 1.
        matrix = [(1. if i == j else 0.) + factor * components[i] * components[j]
                  for i in range(3) for j in range(3)]
        translation = y * (-factor * geometry.center.dot(y))
        transform = gp_GTrsf(gp_Mat(*matrix), gp_XYZ(translation.x, translation.y, translation.z))
        builder = BRepBuilderAPI_GTransform(circular.Face(), transform, True)
        if not builder.IsDone():
            raise CadQueryConversionError("elliptical cone affine construction failed")
        faces = self.cq.Shape.cast(builder.Shape()).Faces()
        if len(faces) != 1 or not faces[0].isValid():
            raise CadQueryConversionError("elliptical cone affine face is invalid", code="geometry.face_invalid")
        self.analytic_trim_faces.append({"face": face.index,
            "method": "elliptical_cone_affine_isosections", "loops": [l.index for l in loops]})
        return self._reverse_face(faces[0]) if face.reversed != (surface.cos_half_angle < 0) else faces[0]

    def _cone_apex_face(self, face, surface, loops, placement, geometry):
        """A complete circular rim and one source null loop at a proven apex.

        OCCT creates an explicit degenerate edge and a seam in its own chart.
        The source edge's arbitrary null-curve parameters are not used as UV.
        """
        from OCP.BRep import BRep_Tool
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        if surface.is_cylinder() or not surface.is_circular() or len(loops) != 2:
            return None
        rings, nulls = [], []
        for loop in loops:
            coedges = self._coedges(loop)
            if len(coedges) != 1:
                return None
            coedge = coedges[0]
            edge = self._require(coedge.edge, EdgeEntity, context=f"loop ${loop.index}")
            if edge.start_vertex != edge.end_vertex:
                return None
            curve = self._resolve_geometry(edge.curve)
            if curve is None:
                nulls.append((coedge, edge))
            elif isinstance(curve, EllipseCurveEntity) and curve.is_circle():
                rings.append((coedge, edge, curve))
            else:
                return None
        if len(rings) != 1 or len(nulls) != 1:
            return None
        coedge, edge = nulls[0]
        apex = placement.point_vector(surface.apex)
        point = placement.point_vector(self._vertex_location(edge.start_vertex, context="cone apex"))
        if (apex - point).magnitude > self.tolerance:
            raise CadQueryConversionError(f"edge ${edge.index}: null loop is not at the cone apex",
                                          code="geometry.degeneracy_unproven")
        ring_coedge, _, curve = rings[0]
        center = placement.point_vector(curve.center)
        delta = center - geometry.center
        axial = delta.dot(geometry.axis)
        normal = placement.oriented_direction(curve.normal * (1 if curve.ratio > 0 else -1))
        radius = placement.vector(curve.major_axis).magnitude
        v = axial / geometry.cos_half_angle
        apex_v = -geometry.reference_radius / geometry.sin_half_angle
        if ((delta - geometry.axis * axial).magnitude > self.tolerance
                or abs(abs(normal.dot(geometry.axis)) - 1) > 1e-10
                or abs(radius - (geometry.reference_radius + v * geometry.sin_half_angle)) > self.tolerance
                or abs(v - apex_v) <= self.tolerance):
            return None
        self._edge(ring_coedge, placement)  # Validate the source rim and its trim.
        # The explicit apex loop selects the unique finite side of the rim.
        flip = face.reversed != (surface.cos_half_angle < 0)
        builder = BRepBuilderAPI_MakeFace(geometry.surface, 0., 2 * math.pi,
                                         min(v, apex_v), max(v, apex_v), self.tolerance)
        if not builder.IsDone():
            raise CadQueryConversionError("cone apex face construction failed")
        result = self.cq.Face(builder.Face())
        # CadQuery.Edges() deliberately filters degenerate edges. Inspect the
        # OCCT topology directly when proving preservation of a source null edge.
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopoDS import TopoDS
        explorer = TopExp_Explorer(result.wrapped, TopAbs_EDGE)
        degenerate = []
        while explorer.More():
            candidate = TopoDS.Edge_s(explorer.Current())
            if BRep_Tool.Degenerated_s(candidate):
                degenerate.append(self.cq.Edge(candidate))
            explorer.Next()
        if len(degenerate) != 1 or any(
                math.dist(vertex.toTuple(), (point.x, point.y, point.z)) > self.tolerance
                for vertex in degenerate[0].Vertices()):
            raise CadQueryConversionError(f"constructed cone lost its source apex: {len(degenerate)} degenerate edges",
                                          code="geometry.degeneracy_unproven")
        self.degenerate_edges.append({"face": face.index, "edge": edge.index,
                                      "coedge": coedge.index, "method": "analytic_cone_apex"})
        return self._reverse_face(result) if flip else result

    def _cone_wires(self, face, surface, loops, placement, geometry):
        """Boundary wires of a cone face; a source null loop at the apex of a
        face bounded by a stored fit becomes a degenerated edge around the apex.

        The exact rim-and-apex profile is `_cone_apex_face`. Here the rim is a
        general loop that includes a fitted curve, so the apex edge winds once
        against the rim in the cone's own chart and the chart seam is added by
        the repair of faces bounded by stored fits.
        """
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.TopoDS import TopoDS_Wire
        from OCP.gp import gp_Pnt
        apex_loops = []
        if not surface.is_cylinder() and surface.is_circular():
            for loop in loops:
                coedges = self._coedges(loop)
                if len(coedges) != 1:
                    continue
                edge = self._require(coedges[0].edge, EdgeEntity, context=f"loop ${loop.index}")
                if edge.start_vertex == edge.end_vertex and self._resolve_geometry(edge.curve) is None:
                    apex_loops.append((loop, coedges[0], edge))
        rims = [loop for loop in loops if all(loop.index != item[0].index for item in apex_loops)]
        if len(apex_loops) != 1 or len(rims) != 1 or not self._face_uses_approximation(surface, rims):
            return tuple(self._wire(loop, placement, geometry) for loop in loops)
        loop, coedge, edge = apex_loops[0]
        apex = placement.point_vector(surface.apex)
        point = placement.point_vector(self._vertex_location(edge.start_vertex, context="cone apex"))
        if (apex - point).magnitude > self.tolerance:
            raise CadQueryConversionError(f"edge ${edge.index}: null loop is not at the cone apex",
                                          code="geometry.degeneracy_unproven")
        rim = self._wire(rims[0], placement, geometry)
        winding = 0.0
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopAbs import TopAbs_EDGE
        from OCP.TopoDS import TopoDS
        explorer = TopExp_Explorer(rim.wrapped, TopAbs_EDGE)
        while explorer.More():
            part = TopoDS.Edge_s(explorer.Current())
            first, last = BRep_Tool.Range_s(part)
            pcurve = BRep_Tool.CurveOnSurface_s(part, geometry.surface, part.Location(), 0., 0.)
            if pcurve is not None:
                delta = pcurve.Value(last).X() - pcurve.Value(first).X()
                winding += -delta if part.Orientation() == TopAbs_REVERSED else delta
            explorer.Next()
        if abs(abs(winding) - 2 * math.pi) > 1e-6:
            raise CadQueryConversionError(f"loop ${rims[0].index}: rim does not wind once around the cone apex",
                                          code="geometry.degeneracy_unproven")
        apex_v = -geometry.reference_radius / geometry.sin_half_angle
        start, end = ((2 * math.pi, apex_v), (0., apex_v)) if winding > 0 else ((0., apex_v), (2 * math.pi, apex_v))
        degenerated = self._degenerated_edge(geometry.surface, start, end,
                                             gp_Pnt(apex.x, apex.y, apex.z), self.tolerance)
        wire = TopoDS_Wire()
        builder = BRep_Builder()
        builder.MakeWire(wire)
        builder.Add(wire, degenerated.wrapped)
        self.degenerate_edges.append({"face": face.index, "edge": edge.index, "coedge": coedge.index,
                                      "method": "cone_apex_inside_fitted_rim"})
        ordered = {rims[0].index: rim, loop.index: self.cq.Wire(wire)}
        return tuple(ordered[item.index] for item in loops)

    def _closed_analytic_geometry(self, face, surface, placement):
        from OCP.Geom import Geom_RectangularTrimmedSurface, Geom_SphericalSurface, Geom_ToroidalSurface
        from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt
        if not placement.preserves_circles:
            raise CadQueryConversionError("sphere/torus requires a similarity placement")
        center = placement.point_vector(surface.center)
        axis = placement.vector(surface.pole if isinstance(surface, SphereSurfaceEntity) else surface.axis).normalized()
        x = placement.vector(surface.u_direction).normalized()
        if abs(axis.dot(x)) > 1e-9:
            raise CadQueryConversionError("sphere/torus frame is not orthogonal")
        y = axis.cross(x)
        frame = gp_Ax3(gp_Pnt(center.x, center.y, center.z), gp_Dir(axis.x, axis.y, axis.z), gp_Dir(x.x, x.y, x.z))
        scale = placement.vector(Vec3(1, 0, 0)).magnitude
        if isinstance(surface, SphereSurfaceEntity):
            radius = abs(surface.radius) * scale
            if not math.isfinite(radius) or radius <= self.tolerance:
                raise CadQueryConversionError("invalid sphere radius")
            return _SphereGeometry(Geom_SphericalSurface(frame, radius), center, axis, x, y, radius, self.tolerance)
        major, minor = surface.major_radius * scale, abs(surface.minor_radius) * scale
        ring = math.isfinite(major + minor) and major > minor > self.tolerance
        # A positive major radius no larger than the tube radius is the outer
        # branch of a spindle torus ("apple"; "horn" when the radii are equal).
        # It is built for a face trimmed by 3D curves only; the chart of a saved
        # UV curve on such a surface is not qualified, nor is a negative major
        # radius (the inner branch, "lemon").
        spindle = (face is not None and math.isfinite(major + minor)
                   and minor >= major > self.tolerance and minor > self.tolerance)
        if not (ring or spindle):
            raise CadQueryConversionError("only ring tori and the outer branch of spindle tori are qualified",
                                          code="geometry.singular_torus_unsupported")
        torus = Geom_ToroidalSurface(frame, major, minor)
        if ring:
            return _TorusGeometry(torus, center, axis, x, y, major, self.tolerance, minor,
                                  on_surface_allowance=_ON_SURFACE_ALLOWANCE_MM)
        # The outer branch is a chart of its own: periodic around the axis and
        # bounded by the two latitudes where the tube meets the axis. Past
        # them the same parameters describe the inner branch.
        limit = math.acos(max(-1., -major / minor))
        chart = Geom_RectangularTrimmedSurface(torus, -limit, limit, False, True)
        return _TorusGeometry(chart, center, axis, x, y, major, self.tolerance, minor, limit,
                              _ON_SURFACE_ALLOWANCE_MM)

    def _check_spindle_face(self, face, geometry, result):
        """Hold a finished spindle-torus face to the outer branch.

        Its trims have to stay between the two latitudes where the tube meets
        the axis, and it cannot be larger than the complete band between its
        own extreme latitudes. A repair that closes the boundary the other way
        round the tube fails one of the two.
        """
        from OCP.BRepTools import BRepTools
        major, minor, limit = geometry.radius, geometry.minor_radius, geometry.latitude_limit
        margin = 10 * self.tolerance / minor
        _, _, low, high = BRepTools.UVBounds_s(result.wrapped)
        if not (math.isfinite(low + high) and -limit - margin <= low <= high <= limit + margin):
            raise CadQueryConversionError(f"face ${face.index}: face leaves the outer branch of its spindle torus",
                                          code="geometry.singular_torus_unsupported")
        band = 2 * math.pi * minor * (major * (high - low) + minor * (math.sin(high) - math.sin(low)))
        area = result.Area()
        if not (math.isfinite(area) and 0 < area <= band * (1 + 1e-9) + self.tolerance * minor):
            raise CadQueryConversionError(f"face ${face.index}: face exceeds its band of the spindle torus",
                                          code="geometry.singular_torus_unsupported")
        self.spindle_torus_faces.append({"face": face.index, "major_radius_mm": major, "minor_radius_mm": minor,
                                         "latitude_limit": limit, "latitudes": [low, high], "area_mm2": area})
        return result

    @staticmethod
    def _closed_analytic_flip(face, surface) -> bool:
        """Whether a face of a sphere or a torus looks against the outward normal.

        The normal of the surface points away from the centre of a sphere and
        from the spine of a torus for a positive (minor) radius, and towards
        it for a negative one. The chart flag of the record (``reverse_v``)
        turns the direction of a parameter only: it says nothing about the
        side the surface faces, so it has no part in this.
        """
        signed_radius = surface.radius if isinstance(surface, SphereSurfaceEntity) else surface.minor_radius
        return face.reversed ^ (signed_radius < 0)

    def _periodic_band(self, face, surface, loops, placement, geometry):
        """Recognize two complete analytic isocircles and preserve their senses."""
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopAbs import TopAbs_REVERSED
        if not self._is_full_revolution_face(loops):
            return None
        boundaries = []
        checks = []
        flip = self._closed_analytic_flip(face, surface)
        for loop in loops:
            coedge = self._coedges(loop)[0]
            edge = self._edge(coedge, placement)
            curve = BRepAdaptor_Curve(edge.wrapped)
            samples = []
            points = []
            for i in range(33):
                t = curve.FirstParameter() + i / 32 * (curve.LastParameter() - curve.FirstParameter())
                p = curve.Value(t)
                points.append(p)
                uv = list(geometry.uv(Vec3(p.X(), p.Y(), p.Z())))
                if samples:
                    for d, periodic in enumerate((geometry.surface.IsUPeriodic(), geometry.surface.IsVPeriodic())):
                        if periodic:
                            uv[d] = samples[-1][d] + ((uv[d] - samples[-1][d] + math.pi) % (2 * math.pi) - math.pi)
                samples.append(uv)
            spans = [max(p[d] for p in samples) - min(p[d] for p in samples) for d in range(2)]
            constant = 0 if spans[0] < spans[1] else 1
            varying = 1 - constant
            if spans[constant] > self.tolerance / max(geometry.radius, 1) * 10:
                return None
            if not math.isclose(spans[varying], 2 * math.pi, abs_tol=1e-8):
                return None
            direction = samples[-1][varying] - samples[0][varying]
            if edge.wrapped.Orientation() == TopAbs_REVERSED:
                direction = -direction
            # For an outward UV chart the lower V boundary runs +U, and the
            # lower U boundary runs -V. Signed radii carry surface sense.
            lower = (direction * (-1 if flip else 1) * (1 if constant == 1 else -1)) > 0
            boundaries.append((constant, samples[0][constant], lower))
            # The band's boundary is the isocurve at samples[0][constant]: each source sample's distance to
            # the point of that isocurve at its own parameter bounds the trim deviation from above.
            deviation = 0.
            for p, uv in zip(points, samples):
                on_boundary = list(uv)
                on_boundary[constant] = samples[0][constant]
                deviation = max(deviation, geometry.surface.Value(*on_boundary).Distance(p))
            checks.append({"loop": loop.index, "coedge": coedge.index, "pcurve": None,
                           "max_deviation_mm": deviation,
                           "tolerance_mm": max(self.tolerance, BRep_Tool.Tolerance_s(edge.wrapped)),
                           "source_edge_bound": None})
        if boundaries[0][0] != boundaries[1][0] or boundaries[0][2] == boundaries[1][2]:
            raise CadQueryConversionError("periodic band has inconsistent boundary senses", code="geometry.boundary_orientation")
        constant = boundaries[0][0]
        lower = next(p[1] for p in boundaries if p[2])
        upper = next(p[1] for p in boundaries if not p[2])
        periodic = geometry.surface.IsUPeriodic() if constant == 0 else geometry.surface.IsVPeriodic()
        if periodic:
            upper = lower + (upper - lower) % (2 * math.pi)
        if upper <= lower + 1e-12:
            raise CadQueryConversionError("periodic band has an empty or ambiguous domain")
        bounds = (lower, upper, 0., 2 * math.pi) if constant == 0 else (0., 2 * math.pi, lower, upper)
        maker = BRepBuilderAPI_MakeFace(geometry.surface, *bounds, self.tolerance)
        if not maker.IsDone():
            raise CadQueryConversionError("periodic band construction failed")
        result = self.cq.Face(maker.Face())
        # Evidence only: the band's natural isocurve boundary replaces each coedge's trim.
        self.pcurve_checks.extend(checks)
        return self._reverse_face(result) if flip else result

    def _closed_analytic_face(self, face, surface, loops, placement):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        has_inline = any(self._inline_curve(coedge) for loop in loops for coedge in self._coedges(loop))
        if has_inline:
            from ._supported_curves import support_geometry
            geometry = support_geometry(self, surface, placement)
        else:
            geometry = self._closed_analytic_geometry(face, surface, placement)
        if isinstance(geometry, _TorusGeometry) and geometry.latitude_limit is not None:
            # Checked by _face once the face is finished.
            self._spindle_charts[face.index] = geometry
        band = None if has_inline else self._periodic_band(face, surface, loops, placement, geometry)
        if band is not None:
            return band
        if isinstance(surface, SphereSurfaceEntity) and loops and not has_inline:
            circular = self._sphere_circular_trims(face, surface, loops, placement, geometry)
            if circular is not None:
                return circular
        if not loops:
            # A loopless closed surface has no trim boundary. Finite saved subset
            # ranges require chart interpretation and must not imply a full face.
            if any(r is not None and (r.lower is not None or r.upper is not None)
                   for r in (surface.u_range, surface.v_range)):
                raise CadQueryConversionError("loopless surface has finite saved ranges", code="geometry.source_chart_unsupported")
            builder = BRepBuilderAPI_MakeFace(geometry.surface, geometry.tolerance)
        else:
            wires = tuple(self._wire(loop, placement, geometry) for loop in loops)
            builder = self._face_on_natural_side(geometry.surface, loops, wires,
                                                 self._closed_analytic_flip(face, surface), placement)
        if not builder.IsDone():
            raise CadQueryConversionError(f"face ${face.index}: analytic trim failed")
        result = self.cq.Face(builder.Face())
        if self._closed_analytic_flip(face, surface):
            result = self._reverse_face(result)
        return result

    def _sphere_circular_trims(self, face, surface, loops, placement, geometry):
        """Trim a sphere by disjoint complete source circles, including seams.

        An oriented circle selects a plane half-space. The intersection builds
        OCCT seam/pole topology; every resulting physical boundary must still
        cover a whole source circle, with matching analytic geometry.
        """
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeHalfSpace
        from OCP.GeomAbs import GeomAbs_Circle
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.gp import gp_Pln, gp_Pnt, gp_Dir
        circles = []
        flip = self._closed_analytic_flip(face, surface)
        for loop in loops:
            coedges = self._coedges(loop)
            if len(coedges) != 1:
                return None
            coedge = coedges[0]
            edge = self._require(coedge.edge, EdgeEntity, context="sphere boundary")
            curve = self._resolve_geometry(edge.curve)
            if (not isinstance(curve, EllipseCurveEntity) or not curve.is_circle()
                    or edge.start_vertex != edge.end_vertex):
                return None
            center = placement.point_vector(curve.center)
            normal = placement.oriented_direction(curve.normal * (1 if curve.ratio > 0 else -1))
            radius = placement.vector(curve.major_axis).magnitude
            offset = center - geometry.center
            if ((offset - normal * offset.dot(normal)).magnitude > self.tolerance
                    or abs(math.hypot(offset.magnitude, radius) - geometry.radius) > self.tolerance):
                raise CadQueryConversionError("sphere boundary is not a circle on the source sphere",
                                              code="geometry.pcurve_mismatch")
            converted = self._edge(coedge, placement)
            sense = -1 if converted.wrapped.Orientation() == TopAbs_REVERSED else 1
            # A mirror reverses the ambient orientation of the source traversal.
            keep = normal * (sense * (-1 if flip else 1) * placement.orientation_sign)
            circles.append((edge.index, center, normal, radius, keep))
        result = BRepBuilderAPI_MakeFace(geometry.surface, self.tolerance).Face()
        try:
            for _, center, _, _, keep in circles:
                plane = BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(center.x, center.y, center.z),
                                                     gp_Dir(keep.x, keep.y, keep.z))).Face()
                outside = center - keep * max(geometry.radius, 1.)
                half = BRepPrimAPI_MakeHalfSpace(plane, gp_Pnt(outside.x, outside.y, outside.z)).Solid()
                cut = BRepAlgoAPI_Cut(result, half)
                cut.Build()
                if not cut.IsDone():
                    raise ValueError("sphere half-space intersection failed")
                result = cut.Shape()
            faces = self.cq.Shape.cast(result).Faces()
            if len(faces) != 1 or not faces[0].isValid():
                raise CadQueryConversionError("circular sphere trims do not form one valid face",
                                              code="geometry.face_invalid")
            result = faces[0]
            spans = [0.] * len(circles)
            for converted in result.Edges():
                if BRep_Tool.IsClosed_s(converted.wrapped, result.wrapped):
                    continue  # An OCCT chart seam is not a physical trim.
                adaptor = BRepAdaptor_Curve(converted.wrapped)
                if adaptor.GetType() != GeomAbs_Circle:
                    raise ValueError("sphere cut introduced a non-circular boundary")
                circle = adaptor.Circle()
                p, n = circle.Location(), circle.Axis().Direction()
                center, normal = Vec3(p.X(), p.Y(), p.Z()), Vec3(n.X(), n.Y(), n.Z())
                matches = [i for i, (_, c, axis, radius, _) in enumerate(circles)
                           if (center - c).magnitude <= self.tolerance
                           and abs(circle.Radius() - radius) <= self.tolerance
                           and abs(abs(normal.dot(axis)) - 1) <= 1e-10]
                if len(matches) != 1:
                    raise ValueError("sphere cut has ambiguous or changed source boundary")
                spans[matches[0]] += adaptor.LastParameter() - adaptor.FirstParameter()
            if any(abs(span - 2 * math.pi) * circles[i][3] > self.tolerance for i, span in enumerate(spans)):
                raise ValueError("sphere cut removed or changed a source circle")
        except CadQueryConversionError:
            raise
        except Exception as error:
            raise CadQueryConversionError("circular sphere trim verification failed",
                                          code="geometry.analytic_trim_mismatch") from error
        self.analytic_trim_faces.append({"face": face.index, "edges": [c[0] for c in circles],
                                        "method": "sphere_oriented_circle_halfspaces"})
        return self._reverse_face(result) if flip else result

    def _bspline_geometry(self, surface: BSplineSurfaceEntity, placement):
        from OCP.Geom import Geom_BSplineSurface
        from OCP.TColgp import TColgp_Array2OfPnt
        from OCP.TColStd import TColStd_Array1OfReal, TColStd_Array1OfInteger, TColStd_Array2OfReal
        from OCP.gp import gp_Pnt
        surface.validate()
        if surface.fit_tolerance > (self.model.metadata.resabs or 1e-6) and not self._approximation_tolerance(surface):
            raise CadQueryConversionError("B-spline fit tolerance exceeds model precision", code="geometry.spline_fit_tolerance")
        def array(values, cls):
            result = cls(1, len(values))
            for i, value in enumerate(values, 1):
                result.SetValue(i, value)
            return result
        poles = TColgp_Array2OfPnt(1, surface.u_count, 1, surface.v_count)
        weights = TColStd_Array2OfReal(1, surface.u_count, 1, surface.v_count)
        for v in range(surface.v_count):
            for u in range(surface.u_count):
                index = v * surface.u_count + u
                poles.SetValue(u+1, v+1, gp_Pnt(*placement.point(surface.poles[index])))
                weights.SetValue(u+1, v+1, surface.weights[index])
        result = Geom_BSplineSurface(poles, weights,
            array(surface.u_knots, TColStd_Array1OfReal), array(surface.v_knots, TColStd_Array1OfReal),
            array(surface.u_multiplicities, TColStd_Array1OfInteger), array(surface.v_multiplicities, TColStd_Array1OfInteger),
            surface.u_degree, surface.v_degree, False, False)
        # A fit saved as periodic wraps around (a full-ring blend, a surface of
        # revolution): trims that cross its seam need the periodic chart.
        u_closure, v_closure = self._approximation_closures.get(surface.index, (0, 0))
        if u_closure == 2 and result.IsUClosed():
            result.SetUPeriodic()
        if v_closure == 2 and result.IsVClosed():
            result.SetVPeriodic()
        return result

    def _bspline_support(self, surface, placement):
        """The placed spline surface of a face, with the saved UV bounds that apply to its trims."""
        from OCP.Geom import Geom_RectangularTrimmedSurface
        from types import SimpleNamespace
        ocp_surface = self._bspline_geometry(surface, placement)
        bounds = tuple(bound if bound is not None else knot
                       for domain, knots in ((surface.u_range, surface.u_knots),
                                             (surface.v_range, surface.v_knots))
                       for bound, knot in zip((domain.lower, domain.upper) if domain else (None, None),
                                               (knots[0], knots[-1])))
        bounded = any(r is not None and (r.lower is not None or r.upper is not None)
                      for r in (surface.u_range, surface.v_range))
        if self._approximation_tolerance(surface):
            # Boundaries of a stored fit meet its saved subdomain only within
            # the fit tolerance, so the fit keeps its whole knot domain.
            bounded = False
        if bounded:
            ocp_surface = Geom_RectangularTrimmedSurface(ocp_surface, *bounds)
        return SimpleNamespace(surface=ocp_surface, radius=1., tolerance=self.tolerance,
                               uv_bounds=bounds if bounded else None, source_surface=surface.index, source_geometry=surface)

    def _bspline_face(self, face, surface, loops, placement):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopoDS import TopoDS
        geometry = self._bspline_support(surface, placement)
        wires = tuple(self._wire(loop, placement, geometry) for loop in loops)
        builder = BRepBuilderAPI_MakeFace(geometry.surface, wires[0].wrapped, True)
        if len(wires) > 1:
            # The builder turns the first wire around when it bounds the
            # outside (a face reversed against its surface); the loops added
            # after it keep their source direction, so they follow that turn.
            from OCP.TopoDS import TopoDS_Iterator
            placed = TopoDS_Iterator(builder.Face(), False).Value()
            turned = placed.Orientation() != wires[0].wrapped.Orientation()
            for wire in wires[1:]:
                builder.Add(TopoDS.Wire_s(wire.wrapped.Reversed()) if turned else wire.wrapped)
        builder.Build()
        if not builder.IsDone():
            raise CadQueryConversionError("B-spline face trim failed")
        result = self.cq.Face(builder.Face())
        self._move_into_knot_period(face, result)
        if geometry.uv_bounds is not None:
            self.bounded_surface_faces.append({"face": face.index, "surface": surface.index,
                "uv_bounds": geometry.uv_bounds, "loops": [loop.index for loop in loops],
                "method": "unchanged spline chart; complete projected trim bounds checked"})
        return self._reverse_face(result) if face.reversed != surface.reversed else result

    def _bspline_face_from_outer_loop(self, face, surface, loops, placement):
        """The face built again from its outer loop, when the source lists a hole first; ``None`` if not proven.

        The source does not promise that the outer loop comes first. The
        kernel turns a hole that is given first into an outer boundary, and
        every other loop follows that turn. Here the outer loop is found in
        the chart (``_outer_chart_loop``) and every loop keeps its source
        direction, so the face lies on the side the coedges say. The kernel's
        validity check, unchanged, then proves the rest in the chart: every
        loop closes there (none winds around the surface), no two loops cross
        or touch, every other loop lies inside the outer one, and none lies
        inside another. As for a face that lists its outer loop first, that
        check does not see a single closed edge that crosses itself right
        beside its own join. A mirroring placement turns the chart normal
        against the source normal; that side is not proven here and is left
        refused.

        The first construction, and a repair tried on it, may have changed its
        edges in place, so the wires are built anew. They repeat the records
        of the first ones, which are kept once.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
        from OCP.TopoDS import TopoDS
        if len(loops) < 2 or placement.orientation_sign < 0:
            return None
        flip = face.reversed != surface.reversed

        def rebuild():
            geometry = self._bspline_support(surface, placement)
            wires = tuple(self._wire(loop, placement, geometry) for loop in loops)
            outer = self._outer_chart_loop(wires, geometry.surface, flip)
            if not outer:
                return None  # No proven outer loop, or it is first already: the face is invalid for another reason.
            # A face that is flipped below gets every loop reversed here, so that the flip restores the source senses.
            natural = [TopoDS.Wire_s(wire.wrapped.Reversed()) if flip else wire.wrapped for wire in wires]
            builder = BRepBuilderAPI_MakeFace(geometry.surface, natural.pop(outer), False)
            for wire in natural:
                builder.Add(wire)
            builder.Build()
            if not builder.IsDone():
                return None
            result = self.cq.Face(builder.Face())
            self._move_into_knot_period(face, result)
            return (outer, result) if result.isValid() else None

        try:
            found = self._trial(rebuild)
        except Exception:  # OCP raises unrelated Standard_* classes.
            found = None
        if found is None:
            return None
        outer, result = found
        self.reordered_loop_faces.append({
            "face": face.index, "outer_loop": loops[outer].index, "position": outer,
            "method": "outer loop found by its chart sense; unchanged loops and senses"})
        return self._reverse_face(result) if flip else result

    def _outer_chart_loop(self, wires, surface, flip):
        """Position of the one wire that is the outer loop of a face in its chart, or ``None``.

        The face lies to the left of its loops seen from its own normal: its
        outer loop runs counterclockwise in the chart and every other loop
        clockwise, all of them the other way round when the face looks against
        the surface (``flip``). The outer loop is no wider than a period: a
        wider one can overlap itself on the surface, which a check made in
        the chart does not see.
        """
        charts = [self._wire_chart(wire, surface) for wire in wires]
        if any(chart is None or not chart[3] for chart in charts):
            return None
        found = [index for index, chart in enumerate(charts) if (chart[3] > 0) != flip]
        if len(found) != 1:
            return None
        lower, upper = charts[found[0]][:2]
        if (surface.IsUPeriodic() and upper[0] - lower[0] > surface.UPeriod() + 1e-9
                or surface.IsVPeriodic() and upper[1] - lower[1] > surface.VPeriod() + 1e-9):
            return None
        return found[0]

    def _move_into_knot_period(self, source_face, result) -> None:
        """Translate a face that lies wholly in another period of a periodic spline into its knot period.

        The trims of a loop follow its first trim's chart, which can be a whole
        period away from the knots of the support. The face is the same, but
        OCCT tessellation subdivides a spline face by the knots inside its UV
        box and finds none there. Every pcurve of the face moves by the same
        whole number of periods, so the 3D boundary and the face side are kept.
        A face that crosses a period boundary is left as it is.
        """
        from OCP.BRep import BRep_Builder, BRep_Tool
        from OCP.BRepTools import BRepTools
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_FORWARD, TopAbs_REVERSED
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopTools import TopTools_IndexedMapOfShape
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Vec2d

        face = result.wrapped
        surface = BRep_Tool.Surface_s(face)
        u_first, u_last, v_first, v_last = surface.Bounds()
        box = BRepTools.UVBounds_s(face)
        shift = [0., 0.]
        slack = max(1e-9, self.tolerance)  # roundoff of the box, in parameter units
        for d, (periodic, first, last) in enumerate(((surface.IsUPeriodic(), u_first, u_last),
                                                     (surface.IsVPeriodic(), v_first, v_last))):
            if not periodic:
                continue
            period, low, high = last - first, box[2 * d], box[2 * d + 1]
            turns = math.floor((low - first + slack) / period)
            if turns and high - turns * period <= last + slack:
                shift[d] = -turns * period
        if not any(shift):
            return
        edges = TopTools_IndexedMapOfShape()
        explorer = TopExp_Explorer(face, TopAbs_EDGE)
        while explorer.More():
            edges.Add(explorer.Current())  # One entry per edge, whatever its orientations in the face.
            explorer.Next()
        builder = BRep_Builder()
        for index in range(1, edges.Extent() + 1):
            edge = TopoDS.Edge_s(edges.FindKey(index))
            first, last = BRep_Tool.Range_s(edge, face)
            tolerance = BRep_Tool.Tolerance_s(edge)

            def moved(orientation):
                curve = BRep_Tool.CurveOnSurface_s(TopoDS.Edge_s(edge.Oriented(orientation)), face, first, last)
                curve = curve.Copy()
                curve.Translate(gp_Vec2d(*shift))
                return curve

            if BRep_Tool.IsClosed_s(edge, face):
                builder.UpdateEdge(edge, moved(TopAbs_FORWARD), moved(TopAbs_REVERSED), face, tolerance)
            else:
                builder.UpdateEdge(edge, moved(edge.Orientation()), face, tolerance)
            builder.Range(edge, face, first, last)
        self.knot_period_faces.append({"face": source_face.index, "shift": tuple(shift), "uv_box": tuple(box)})

    def _face(self, face: FaceEntity, placement: _Placement):
        start = self._record_marks()
        result = self._face_of_loops(face, placement)
        if result is None:
            # Fallback only: a face nothing could build may hold edges that bound nothing.
            from ._retraced_edges import face_without_retraced_edges
            result = face_without_retraced_edges(self, face, placement, start)
        if result is None:
            raise CadQueryConversionError(f"face ${face.index}: face is invalid", code="geometry.face_invalid")
        return result

    def _face_of_loops(self, face: FaceEntity, placement: _Placement, loops=None):
        """The face of ``loops`` (default: its source loops), or ``None`` when every construction leaves it invalid."""
        prior_seam_refusals = len(self.periodic_seam_refusals)
        self._coedge_edges = {}  # Only edges built for this face are checked against it.
        self._loop_senses_kept = False
        surface = self._resolve_geometry(face.surface)
        if not isinstance(surface, (PlaneSurfaceEntity, ConeSurfaceEntity, SphereSurfaceEntity, TorusSurfaceEntity, BSplineSurfaceEntity)):
            if surface is None:
                actual = "null"
            elif isinstance(surface, RawEntity):
                actual = surface.type_name
            else:
                actual = surface.raw.type_name
            raise CadQueryConversionError(
                f"face ${face.index} surface: unsupported geometry {actual}", code="geometry.surface_unsupported"
            )
        if loops is None:
            loops = self._linked_entities(
                face.loop,
                LoopEntity,
                "next_loop",
                context=f"face ${face.index} loops",
            )
        if not loops and not isinstance(surface, (SphereSurfaceEntity, TorusSurfaceEntity)):
            raise CadQueryConversionError(f"face ${face.index} has no loop")
        for loop in loops:
            if loop.face.index != face.index:
                raise CadQueryConversionError(
                    f"loop ${loop.index} belongs to face ${loop.face.index}, "
                    f"not ${face.index}"
                )
        if isinstance(surface, PlaneSurfaceEntity):
            result = self._plane_face(face, loops, placement)
        elif isinstance(surface, BSplineSurfaceEntity):
            result = self._bspline_face(face, surface, loops, placement)
        elif isinstance(surface, ConeSurfaceEntity):
            result = self._cone_face(face, surface, loops, placement)
        else:
            result = self._closed_analytic_face(face, surface, loops, placement)
        healed = False
        if not result.isValid() and self._face_uses_approximation(surface, loops):
            built, result = result, self._heal_approximated_face(face, result)
            healed = result is not built
        deferred = self._deferred_periodic_seams.pop(face.index, None)
        if deferred is not None and not result.isValid():
            # A face bounded by stored fits is offered to the heal above first, unchanged; only a face it
            # leaves invalid gets the qualified periodic chart seam.
            from ._analytic_seams import periodic_seam_after_heal
            result = periodic_seam_after_heal(self, face, deferred, result)
        elif deferred is not None and healed:
            from ._analytic_seams import periodic_seam_after_heal, seam_pinches_a_hole
            pinched = seam_pinches_a_hole(result)
            if pinched:
                self.pinched_seam_faces.append(face.index)
            if pinched and self._avoid_pinched_seams or seam_meets_a_line(result, kept_lines(loops)):
                repaired, result = result, periodic_seam_after_heal(self, face, deferred, result)
                if result is not repaired:
                    self.approximated_face_repairs.pop()  # The repair of this face is not in the result.
        if (not result.isValid() and isinstance(surface, ConeSurfaceEntity)
                and len(self.periodic_seam_refusals) == prior_seam_refusals):
            # Only for a face nothing above could build: two rims with holes.
            # Do not reinterpret a boundary the qualified seam path refused.
            holed = self._cone_band_with_holes(face, surface, loops, placement)
            if holed is not None:
                result = holed
        if not result.isValid() and isinstance(surface, SphereSurfaceEntity) and loops:
            # Fallback only: a sphere face the default chart leaves invalid (_sphere_charts).
            from ._sphere_charts import sphere_face_on_qualified_chart
            result = sphere_face_on_qualified_chart(self, face, surface, loops, placement, result)
        if not result.isValid() and isinstance(surface, BSplineSurfaceEntity):
            # Fallback only: a spline face that is still invalid after the heal above may list a hole first.
            reordered = self._bspline_face_from_outer_loop(face, surface, loops, placement)
            if reordered is not None:
                result = reordered
        if not result.isValid():
            # Fallback only: the boundary may be right and touch itself in a vertex. The verdict on such a wire depends on
            # rounding, so a face that was valid when built can be invalid once it is reversed.
            from ._touching_wires import separate_touching_wires
            ((_, result),), records = separate_touching_wires(self, [(face.index, result)])
            self.touching_wire_faces.extend(records)
        if not result.isValid():
            return None
        if healed and self._loop_senses_kept:
            # The heal picks one of the two bands of loops winding around a periodic surface and does not
            # look at their senses.
            self._check_boundary_senses(face, loops, result)
        chart = self._spindle_charts.pop(face.index, None)
        if chart is not None:
            self._check_spindle_face(face, chart, result)
        return result

    def _check_boundary_senses(self, face, loops, result) -> None:
        """Refuse a finished face whose boundary runs against a source coedge.

        The face lies to the left of each of its coedges seen from its normal,
        in the source and in OCCT alike. Each coedge's own edge (built in the
        coedge sense for this face) is compared at its middle with the face
        boundary there, taken in the face's orientation: a boundary use within
        the edge tolerance whose tangent points the same way must exist. One
        that only runs the other way puts the face on the other side of that
        boundary. The test is a sign, not a new geometric tolerance. Coedges
        without such an edge, degenerate ones and boundaries a construction
        moved off the source curve are not judged.
        """
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_REVERSED
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        from OCP.gp import gp_Pnt, gp_Vec

        def middle(curve, parameter, edge):
            point, tangent = gp_Pnt(), gp_Vec()
            curve.D1(parameter, point, tangent)
            if edge.Orientation() == TopAbs_REVERSED:
                tangent.Reverse()
            return point, tangent

        boundary = []
        explorer = TopExp_Explorer(result.wrapped, TopAbs_EDGE)
        while explorer.More():
            edge = TopoDS.Edge_s(explorer.Current())
            explorer.Next()
            if not BRep_Tool.Degenerated_s(edge):
                boundary.append((edge, BRepAdaptor_Curve(edge), BRep_Tool.Tolerance_s(edge)))
        for loop in loops:
            for coedge in self._coedges(loop):
                source = self._coedge_edges.get(coedge.index)
                try:
                    if source is None or BRep_Tool.Degenerated_s(source):
                        continue
                    curve = BRepAdaptor_Curve(source)
                    point, tangent = middle(curve, .5 * (curve.FirstParameter() + curve.LastParameter()), source)
                    if tangent.Magnitude() < 1e-12:
                        continue
                    limit = max(1e-3, 2 * BRep_Tool.Tolerance_s(source))
                    found = agree = False
                    for edge, other, tolerance in boundary:
                        geometry = other.Curve().Curve()
                        if geometry is None:
                            continue
                        projection = GeomAPI_ProjectPointOnCurve(point, geometry, other.FirstParameter(),
                                                                 other.LastParameter())
                        if projection.NbPoints() == 0 or projection.LowerDistance() > max(limit, 2 * tolerance):
                            continue
                        found = True
                        if middle(other, projection.LowerDistanceParameter(), edge)[1].Dot(tangent) > 0:
                            agree = True
                            break
                except Exception:
                    continue  # A coedge that cannot be measured is not judged.
                if found and not agree:
                    raise CadQueryConversionError(
                        f"face ${face.index}: the boundary runs against coedge ${coedge.index}",
                        code="geometry.boundary_sense_mismatch")

    def _face_uses_approximation(self, surface, loops) -> bool:
        if self._approximation_tolerance(surface):
            return True
        for loop in loops:
            for coedge in self._coedges(loop):
                edge = self.model.resolve(coedge.edge)
                curve = getattr(edge, 'curve', None)
                if curve is None:
                    continue
                self._resolve_geometry(curve)  # Fits are looked up lazily.
                if curve.index in self._approximation_tolerances:
                    return True
        return False

    def _heal_approximated_face(self, face, result):
        """Add the missing chart seam of a face bounded by stored fits.

        Exact faces never reach this: their seams are qualified analytically.
        A fitted boundary winds around a periodic support without a seam edge,
        and it has to be split where it crosses the chart seam. That split is
        delegated to ShapeFix. The result is accepted only as one valid face
        whose boundary edges all lie on the unchanged source curves.
        """
        from OCP.BRep import BRep_Tool
        from OCP.ShapeFix import ShapeFix_Edge, ShapeFix_Face
        try:
            fixer = ShapeFix_Face(result.wrapped)
            if not fixer.FixMissingSeam():
                return result
            healed = self.cq.Shape.cast(fixer.Result())
            faces = healed.Faces()
            if len(faces) != 1:
                return result
            candidate = faces[0]
            edge_fixer = ShapeFix_Edge()
            for edge in candidate.Edges():
                edge_fixer.FixVertexTolerance(edge.wrapped, candidate.wrapped)
                edge_fixer.FixSameParameter(edge.wrapped, candidate.wrapped, 0.0)
            source_curves = [BRep_Tool.Curve_s(edge.wrapped, 0., 0.) for edge in result.Edges()]
            pieces = 0
            for edge in candidate.Edges():
                if BRep_Tool.IsClosed_s(edge.wrapped, candidate.wrapped):
                    continue  # The generated chart seam is not a source boundary.
                if not any(BRep_Tool.Curve_s(edge.wrapped, 0., 0.) == curve for curve in source_curves):
                    return result
                pieces += 1
            area = candidate.Area()
            if pieces < len(source_curves) or not candidate.isValid() or not math.isfinite(area) or area <= 0:
                return result
        except Exception:
            return result
        reseated, refused, skipped = [], None, []
        # The re-seat shares the rim vertices with this result and the source face, and fixing its vertex
        # tolerances raises theirs: a refused re-seat puts every tolerance back, so the result is kept exactly.
        saved = self._tolerances(candidate, result)
        try:
            seated = self._reseat_seam_vertices(result, candidate, skipped)
            if seated is not None:
                seated_face, seated_pieces, records, seam_length = seated
                seated_area = seated_face.Area()
                # The surface does not move; a seam end moved by `gap` changes the face by at most the triangle
                # gap x seam length / 2. The bound allows gap x seam length (a 2x margin) plus round-off.
                bound = sum(item['gap_mm'] for item in records) * seam_length + 1e-9 * area
                if seated_pieces < len(source_curves):
                    refused = f'{seated_pieces} boundary pieces < {len(source_curves)} source edges'
                elif not seated_face.isValid():
                    refused = 'the re-seated face is invalid'
                elif not math.isfinite(seated_area) or seated_area <= 0:
                    refused = f'the re-seated face area {seated_area!r} is not positive'
                elif abs(seated_area - area) > bound:
                    refused = f'area change {abs(seated_area - area):.6g} mm2 > bound {bound:.6g} mm2'
                else:
                    candidate, pieces, area, reseated = seated_face, seated_pieces, seated_area, records
        except _ReseatRefused as error:
            refused = str(error)
        except Exception as error:  # Recorded: a failure here must not disable the re-seat unnoticed.
            refused = f'{type(error).__name__}: {error}'
        if not reseated:
            self._restore_tolerances(saved)
        refused = '; '.join([*([refused] if refused is not None else []), *skipped]) or None
        record = {
            'face': face.index, 'method': 'ShapeFix_Face.FixMissingSeam on a face bounded by stored fits',
            'source_edges': len(source_curves), 'boundary_pieces': pieces, 'area_mm2': area}
        if reseated:
            record['reseated_seam_vertices'] = reseated
        if refused is not None:
            record['reseat_refused'] = refused  # Refused re-seats and kept pieces, with their reasons.
        self.approximated_face_repairs.append(record)
        return candidate

    @staticmethod
    def _tolerances(*shapes):
        """(sub-shape, tolerance) for every vertex and edge of `shapes`."""
        from OCP.BRep import BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS
        saved = []
        for kind, cast in ((TopAbs_EDGE, TopoDS.Edge_s), (TopAbs_VERTEX, TopoDS.Vertex_s)):  # vertices last
            for shape in shapes:
                explorer = TopExp_Explorer(shape.wrapped, kind)
                while explorer.More():
                    sub = cast(explorer.Current())
                    saved.append((sub, kind, BRep_Tool.Tolerance_s(sub)))
                    explorer.Next()
        return saved

    @staticmethod
    def _restore_tolerances(saved):
        """Set each saved sub-shape back to its saved tolerance (also lowering it)."""
        from OCP.BRep import BRep_Tool
        from OCP.ShapeFix import ShapeFix_ShapeTolerance
        fixer = ShapeFix_ShapeTolerance()
        for sub, kind, tolerance in saved:
            if BRep_Tool.Tolerance_s(sub) != tolerance:
                fixer.SetTolerance(sub, tolerance, kind)

    def _reseat_seam_vertices(self, source, healed, skipped=None):
        """The healed face with each seam vertex that lands within tolerance of a source vertex moved onto it.

        FixMissingSeam runs the chart seam along one ruling; where a rim vertex is off that ruling by less than its
        tolerance, the seam vertex is a new vertex beside it and the rim edge is split into a piece shorter than the
        tolerance. Such a piece is not a real boundary: it collapses when meshed. The seam vertex then counts as
        meeting the existing vertex: it is replaced by that vertex and the piece dropped. The rule is no wider than
        the seam-junction one: gap and piece length both within the wider of the two vertex tolerances.

        Only a fragment of a split source edge is dropped: its source curve must be carried by more healed edges than
        source edges, and its range must be a strict part of one source edge's range on that curve; other pieces are
        kept and listed in `skipped`. The re-seated face must keep every non-seam edge on a source curve and carry
        every source curve at least as often as the source does.
        Returns (face, boundary pieces, records, seam length), None when nothing qualifies; raises _ReseatRefused.
        """
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Curve
        from OCP.BRepTools import BRepTools_ReShape
        from OCP.GCPnts import GCPnts_AbscissaPoint
        from OCP.ShapeFix import ShapeFix_Edge
        from OCP.TopAbs import TopAbs_FORWARD
        from OCP.TopExp import TopExp
        from OCP.TopoDS import TopoDS
        wrapped = healed.wrapped
        source_vertices = [vertex.wrapped for vertex in source.Vertices()]
        source_curves = [BRep_Tool.Curve_s(edge.wrapped, 0., 0.) for edge in source.Edges()]

        def carried(face):
            """Per source curve, the number of non-seam edges of `face` on it; None if an edge is on none."""
            counts = [0] * len(source_curves)
            for edge in face.Edges():
                if BRep_Tool.IsClosed_s(edge.wrapped, face.wrapped):
                    continue
                curve = BRep_Tool.Curve_s(edge.wrapped, 0., 0.)
                matches = [k for k, known in enumerate(source_curves) if curve == known]
                if not matches:
                    return None
                counts[matches[0]] += 1
            return counts

        needed, before = carried(source), carried(healed)
        if needed is None or before is None:
            raise _ReseatRefused('a boundary edge is not on a source curve')
        seam_vertices = []
        seam_length = 0.0
        for edge in healed.Edges():
            if BRep_Tool.IsClosed_s(edge.wrapped, wrapped):
                seam_length = max(seam_length, GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(edge.wrapped)))
                for vertex in (TopExp.FirstVertex_s(edge.wrapped), TopExp.LastVertex_s(edge.wrapped)):
                    if not vertex.IsNull() and not any(vertex.IsSame(known) for known in seam_vertices):
                        seam_vertices.append(vertex)
        new_vertices = [v for v in seam_vertices if not any(v.IsSame(known) for known in source_vertices)]
        if not new_vertices:
            return None
        reshape = BRepTools_ReShape()
        records, moved, dropped = [], [], []
        removed = [0] * len(source_curves)
        skipped = [] if skipped is None else skipped

        def inside_a_source_edge(piece, curve):
            """Whether the piece's range on `curve` is a strict part of one source edge's range on it."""
            first, last = BRep_Tool.Range_s(piece)
            margin = 1e-9 * max(1.0, abs(last - first))
            period = curve.Period() if curve.IsPeriodic() else 0.0
            for edge in source.Edges():
                if not BRep_Tool.Curve_s(edge.wrapped, 0., 0.) == curve:
                    continue
                low, high = BRep_Tool.Range_s(edge.wrapped)
                for shift in ((-period, 0.0, period) if period else (0.0,)):
                    a, b = first + shift, last + shift
                    if low - margin <= a and b <= high + margin and (b - a) < (high - low) - margin:
                        return True
            return False
        for edge in healed.Edges():
            shape = edge.wrapped
            if BRep_Tool.IsClosed_s(shape, wrapped) or BRep_Tool.Degenerated_s(shape):
                continue
            ends = (TopExp.FirstVertex_s(shape), TopExp.LastVertex_s(shape))
            if any(end.IsNull() for end in ends):
                continue
            new = [any(end.IsSame(v) for v in new_vertices) for end in ends]
            if new.count(True) != 1:
                continue
            seam_vertex, kept = (ends[0], ends[1]) if new[0] else (ends[1], ends[0])
            if any(kept.IsSame(known) for known in seam_vertices):
                continue  # Off the seam every boundary vertex is a source rim vertex (ShapeFix may copy it).
            limit = max(BRep_Tool.Tolerance_s(seam_vertex), BRep_Tool.Tolerance_s(kept))
            gap = BRep_Tool.Pnt_s(seam_vertex).Distance(BRep_Tool.Pnt_s(kept))
            length = GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(shape))
            if gap > limit or length > limit:
                continue
            if any(seam_vertex.IsSame(other) for other in moved):
                raise _ReseatRefused('one seam vertex beside two source vertices')
            curve = BRep_Tool.Curve_s(shape, 0., 0.)
            k = next(k for k, known in enumerate(source_curves) if curve == known)
            if before[k] - removed[k] <= needed[k] or not inside_a_source_edge(shape, curve):
                skipped.append(f'a {length:.6g} mm piece is a whole source edge, not a split fragment')
                continue
            removed[k] += 1
            moved.append(seam_vertex)
            dropped.append(shape)
            reshape.Replace(seam_vertex.Oriented(TopAbs_FORWARD), kept.Oriented(TopAbs_FORWARD))
            reshape.Remove(shape)
            records.append({'gap_mm': gap, 'piece_length_mm': length, 'vertex_tolerance_mm': limit})
        if not records:
            return None  # Pieces kept as whole source edges are in `skipped`.
        face = TopoDS.Face_s(reshape.Apply(wrapped))
        edge_fixer = ShapeFix_Edge()
        candidate = self.cq.Face(face)
        pieces = 0
        for edge in candidate.Edges():
            edge_fixer.FixVertexTolerance(edge.wrapped, face)
            if not BRep_Tool.IsClosed_s(edge.wrapped, face):
                pieces += 1
        if any(edge.IsSame(piece) for edge in (e.wrapped for e in candidate.Edges()) for piece in dropped):
            raise _ReseatRefused('a dropped piece is still on the re-seated face')
        after = carried(candidate)
        if after is None:
            raise _ReseatRefused('a re-seated boundary edge is not on a source curve')
        if any(have < need for have, need in zip(after, needed)):
            raise _ReseatRefused('the re-seated face no longer carries every source curve')
        return candidate, pieces, records, seam_length

    def _shell(
        self, shell: ShellEntity, placement: _Placement
    ) -> tuple[cq.Shell, ...]:
        faces = self._linked_entities(
            shell.face,
            FaceEntity,
            "next_face",
            context=f"shell ${shell.index} faces",
        )
        if not faces:
            raise CadQueryConversionError(f"shell ${shell.index} has no face")
        for face in faces:
            if face.shell.index != shell.index:
                raise CadQueryConversionError(
                    f"face ${face.index} belongs to shell ${face.shell.index}, "
                    f"not ${shell.index}"
                )
        built, spans = [], {}
        try:
            for face in faces:
                start = self._record_marks()
                built.append((face.index, self._face(face, placement)))
                spans[face.index] = start, self._record_marks()
        except CadQueryConversionError:
            raise
        except Exception as error:
            raise CadQueryConversionError(
                f"shell ${shell.index}: CadQuery could not sew the faces"
            ) from error
        before = self._record_marks()
        try:
            return self._sewn_shell(shell, faces, built)
        except CadQueryConversionError as error:
            refused = error
        # Fallback only: the free edges of a line that a face walks out and back can be sewn to the wrong coedges.
        from ._retraced_edges import shell_without_contact_lines
        components = shell_without_contact_lines(self, shell, faces, built, placement, spans, before)
        if components is None:
            raise refused
        return components

    def _sewn_shell(self, shell, faces, built) -> tuple[cq.Shell, ...]:
        """The checked components that sewing makes of the converted faces of one source shell."""
        sewn_before = len(self._sewn_faces)
        try:
            self._built_faces[shell.index] = built
            # Only a shell with a source edge of more than 2 coedges is split, before
            # sewing; a refusal (None) continues on the sewing path unchanged (_nonmanifold_split).
            from ._nonmanifold_split import nonmanifold_rings, split_nonmanifold_shell
            splits, unpaired = len(self.nonmanifold_split_refusals), len(self.paired_ring_refusals)
            rings = nonmanifold_rings(self, faces)
            if rings:
                components = split_nonmanifold_shell(self, shell, faces, [face for _, face in built], rings)
                if components is not None:
                    return components
            result = self._sew(built)
        except CadQueryConversionError:
            raise
        except Exception as error:
            raise CadQueryConversionError(
                f"shell ${shell.index}: CadQuery could not sew the faces"
            ) from error
        checks = len(self.shell_closure_checks)
        try:
            return self._checked_components(shell, faces, built, rings, result, (sewn_before, checks))
        except CadQueryConversionError as open_shell:
            if open_shell.code != "geometry.shell_open":
                if result.isValid():
                    raise
                return self._shell_without_touching_wires(
                    shell, faces, built, rings, open_shell, (sewn_before, checks, splits, unpaired))
            components = self._resew(shell, faces, built, result, sewn_before)
            if components is None:
                # Fallback only, after sewing at every admitted tolerance left
                # the shell open: split a partner edge at a FixMissingSeam seam
                # vertex. A refusal (None) re-raises today's error unchanged.
                from ._seam_junctions import split_seam_junctions
                first = self._sewn_faces[sewn_before:]
                components = split_seam_junctions(self, shell, faces, built, checks, sewn_before)
                if components is None:
                    self._sewn_faces[sewn_before:] = first
            if components is None:
                raise open_shell from None
            return components

    def _checked_components(self, shell, faces, built, rings, result, before):
        """``_closed_components`` of ``result``, sewn again if it joins the wrong faces at a four-coedge edge."""
        if rings:
            from ._paired_rings import components_in_source_pairs
            components = components_in_source_pairs(self, shell, faces, built, rings, result, before)
            if components is not None:
                return components
        return self._closed_components(shell, faces, result)

    def _shell_without_touching_wires(self, shell, faces, built, rings, refused, before):
        """The components of an invalid shell, built once more with its self-touching wires separated.

        Raises ``refused``, the first refusal, when no wire touches itself or the second attempt is refused as well;
        the second refusal is then its cause. ``before`` are the lengths of ``lists`` before the shell was built: only
        the entries of the attempt that decides are kept.
        """
        from ._nonmanifold_split import split_nonmanifold_shell
        from ._touching_wires import separate_touching_wires
        rebuilt, records = separate_touching_wires(self, built)
        if not records:
            raise refused
        lists = (self._sewn_faces, self.shell_closure_checks, self.nonmanifold_split_refusals,
                 self.paired_ring_refusals)
        first = [entries[start:] for entries, start in zip(lists, before)]
        for entries, start in zip(lists, before):
            del entries[start:]
        try:
            components = split_nonmanifold_shell(
                self, shell, faces, [face for _, face in rebuilt], rings) if rings else None
            if components is None:
                components = self._checked_components(shell, faces, rebuilt, rings, self._sew(rebuilt), before[:2])
        except Exception as error:  # OCP raises unrelated Standard_* classes.
            for entries, start, kept in zip(lists, before, first):
                entries[start:] = kept
            raise refused from error
        self.touching_wire_faces.extend({"shell": shell.index, **record} for record in records)
        return components

    def _resew(self, shell, faces, built, result, sewn_before):
        """The components of an open shell sewn once more at a wider admitted tolerance; ``None`` if none closes."""
        # Repairing a face with stored fits can split one of its edges,
        # and the split leaves noise at the level of OCCT's default sewing
        # tolerance. A shell without a free edge in the source is sewn
        # once more at the resolution of the model; the same checks apply.
        if not self._source_closes(faces):
            return None
        wider = []
        if self.tolerance > _DEFAULT_SEWING_TOLERANCE:
            wider.append((self.tolerance, "model_resolution"))
        # Tolerant edges carry the tolerance the source saved with them,
        # and the two faces of such an edge can differ by that much. When
        # the edges left free are tolerant, the shell is sewn once more at
        # their largest tolerance, and every face has to be kept.
        bound = self._free_edge_tolerance(result)
        if (bound is not None and max(self.tolerance, _DEFAULT_SEWING_TOLERANCE) < bound
                <= _TOLERANT_SEWING_LIMIT):
            wider.append((bound, "tolerant_edges"))
        if not wider:
            return None
        first = self._sewn_faces[sewn_before:]
        for tolerance, basis in wider:
            del self._sewn_faces[sewn_before:]
            try:
                sewn = self._sew(built, tolerance=tolerance)
                if basis == "tolerant_edges" and len(sewn.Faces()) != len(built):
                    continue
                components = self._closed_components(shell, faces, sewn)
            except Exception:
                continue
            record = {"shell": shell.index, "faces": len(faces), "tolerance_mm": tolerance}
            if basis != "model_resolution":
                record["basis"] = basis
            self.resewn_shells.append(record)
            return components
        self._sewn_faces[sewn_before:] = first
        return None

    @staticmethod
    def _free_edge_tolerance(result):
        """Largest tolerance of the edges that one face of a sewn result uses; ``None`` without one."""
        from OCP.BRep import BRep_Tool
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
        from OCP.TopExp import TopExp
        from OCP.TopoDS import TopoDS
        from OCP.TopTools import TopTools_IndexedDataMapOfShapeListOfShape
        try:
            uses = TopTools_IndexedDataMapOfShapeListOfShape()
            TopExp.MapShapesAndAncestors_s(result.wrapped, TopAbs_EDGE, TopAbs_FACE, uses)
            bound = None
            for position in range(1, uses.Extent() + 1):
                edge = TopoDS.Edge_s(uses.FindKey(position))
                if uses.FindFromIndex(position).Extent() == 1 and not BRep_Tool.Degenerated_s(edge):
                    tolerance = BRep_Tool.Tolerance_s(edge)
                    bound = tolerance if bound is None else max(bound, tolerance)
            return bound
        except Exception:  # OCP raises unrelated Standard_* classes.
            return None

    def _source_closes(self, faces) -> bool:
        """Whether no edge of the source faces is free: every coedge has a partner."""
        for face in faces:
            loops = self._linked_entities(
                face.loop, LoopEntity, "next_loop", context=f"face ${face.index} loops")
            for loop in loops:
                if any(coedge.partner_coedge.is_null for coedge in self._coedges(loop)):
                    return False
        return True

    def _closed_components(self, shell, faces, result):
        """The closed shells that sewing made of the faces of one source shell."""
        restored = []
        if not result.isValid():
            from ._sewn_ranges import restore_same_range
            restored = restore_same_range(result, _DEFAULT_SEWING_TOLERANCE)
            if not restored:
                raise CadQueryConversionError(f"shell ${shell.index}: shell is invalid")

        # An ACIS shell can be non-manifold at an edge. OCP sewing represents
        # such a result as a Compound of independently closed Shells rather
        # than one non-manifold Shell, so retain every closed component.
        components = tuple(result.Shells())
        if not components and len(faces) == 1 and (
                self._source_closes(faces) if not faces[0].loop.is_null else isinstance(
                    self.model.resolve(faces[0].surface), (SphereSurfaceEntity, TorusSurfaceEntity))):
            # Sewing returns a Face for a single closed surface: a sphere or
            # torus without a loop, or a face whose loops use every edge
            # twice (a ring bounded by its own seams). Retain that face in an
            # explicit shell; closure/validity are still checked.
            from OCP.BRep import BRep_Builder
            from OCP.TopoDS import TopoDS_Shell
            wrapped = TopoDS_Shell()
            builder = BRep_Builder()
            builder.MakeShell(wrapped)
            for converted_face in result.Faces():
                builder.Add(wrapped, converted_face.wrapped)
            components = (self.cq.Shell(wrapped),)
        if not components:
            raise CadQueryConversionError(
                f"shell ${shell.index}: sewing produced no shell", code="geometry.sewing_no_shell"
            )
        for component_index, component in enumerate(components):
            if not component.isValid():
                raise CadQueryConversionError(
                    f"shell ${shell.index}: component {component_index} is invalid"
                )
            self._check_shell_closure(component, shell.index, component_index)
        self.same_range_edges.extend({"shell": shell.index, **record} for record in restored)
        return components

    def _sew(self, built, tolerance=None):
        """Sew converted faces as ``Shell.makeShell`` does, keeping their source faces.

        Sewing replaces the edges that two faces share, which makes new face
        shapes. The face that each source face became is kept so that
        ``source_faces`` can name the source face of a face of the result.
        ``tolerance`` replaces OCCT's default sewing tolerance.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing
        sewing = BRepBuilderAPI_Sewing() if tolerance is None else BRepBuilderAPI_Sewing(tolerance)
        for _, face in built:
            sewing.Add(face.wrapped)
        sewing.Perform()
        result = self.cq.Shell(sewing.SewedShape())
        for index, face in built:
            sewn = sewing.Modified(face.wrapped) if sewing.IsModified(face.wrapped) else face.wrapped
            self._sewn_faces.append((index, sewn))
        return result

    def _add_cavities(self, solid, cavity_shells):
        """Add void shells as ``Solid.addCavity`` does, keeping the source faces.

        The orientation fix can rebuild a face. Its history names the face
        that a sewn face became; the result holds either that face or the
        sewn one, so both are kept for ``source_faces``.
        """
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid
        from OCP.ShapeFix import ShapeFix_Solid
        builder = BRepBuilderAPI_MakeSolid(solid.wrapped)
        for shell in cavity_shells:
            builder.Add(shell.wrapped)
        fixer = ShapeFix_Solid(builder.Solid())
        fixer.Perform()
        history = fixer.Context()
        rebuilt = []
        for index, face in self._sewn_faces:
            replaced = history.Apply(face)
            if not replaced.IsNull() and not replaced.IsSame(face):
                rebuilt.append((index, replaced))
        self._sewn_faces.extend(rebuilt)
        return self.cq.Solid(fixer.Solid())

    def source_faces(self, shape) -> dict[int, int]:
        """Source face entity of the faces of a converted shape.

        Keys are the 1-based ``TopExp.MapShapes`` indices of the faces of
        ``shape`` and values the entity indices of the ACIS faces they were
        built from. A face that a later repair rebuilt is left out.
        """
        from OCP.TopAbs import TopAbs_FACE
        from OCP.TopExp import TopExp
        from OCP.TopTools import TopTools_IndexedMapOfShape
        known = TopTools_IndexedMapOfShape()
        sources: list[int] = []
        for index, face in self._sewn_faces:
            if known.Add(face) > len(sources):
                sources.append(index)
        faces = TopTools_IndexedMapOfShape()
        TopExp.MapShapes_s(getattr(shape, "wrapped", shape), TopAbs_FACE, faces)
        found = {}
        for position in range(1, faces.Extent() + 1):
            at = known.FindIndex(faces.FindKey(position))
            if at:
                found[position] = sources[at - 1]
        return found

    def faces_with_contact_lines(self, shape) -> dict[int, int]:
        """Source face entity of the faces of a converted shape that keep a contact line as an internal edge.

        Keys and values are those of ``source_faces``. A face is traced by its
        surface, so this does not depend on how the shell was sewn; a face that
        cannot be traced is left out.
        """
        from ._retraced_edges import faces_with_internal_edges
        return faces_with_internal_edges(self, shape)

    def _check_shell_closure(self, component, shell_index, component_index):
        """Qualify edge incidence and orientation before setting OCCT's cache flag."""
        from OCP.BRep import BRep_Tool
        from OCP.BRepCheck import BRepCheck_Shell, BRepCheck_NoError
        check = BRepCheck_Shell(component.wrapped)
        if not BRep_Tool.IsClosed_s(component.wrapped) or check.Closed() != BRepCheck_NoError:
            raise CadQueryConversionError(
                f"shell ${shell_index}: component {component_index} is not closed",
                code="geometry.shell_open")
        if check.Orientation() != BRepCheck_NoError:
            raise CadQueryConversionError(
                f"shell ${shell_index}: component {component_index} has inconsistent orientation",
                code="geometry.shell_orientation")
        was_closed = component.Closed()
        component.wrapped.Closed(True)
        self.shell_closure_checks.append(dict(shell=shell_index, component=component_index,
            flag_was_closed=was_closed, method="OCCT edge incidence, closure and orientation"))

    def _solid(self, component, shell: ShellEntity):
        """The solid of one closed component of a converted source shell."""
        from ._sewn_orientation import solid_of_shell
        solid, as_sewn = solid_of_shell(self.cq, component, self._built_faces.get(shell.index, ()))
        if as_sewn:
            self.shells_as_sewn.append({"shell": shell.index, "faces": len(component.Faces())})
        return solid

    def _lump(self, lump: LumpEntity, placement: _Placement):
        shells = self._linked_entities(
            lump.shell,
            ShellEntity,
            "next_shell",
            context=f"lump ${lump.index} shells",
        )
        if not shells:
            raise CadQueryConversionError(f"lump ${lump.index} has no shell")
        for shell in shells:
            if shell.lump.index != lump.index:
                raise CadQueryConversionError(
                    f"shell ${shell.index} belongs to lump ${shell.lump.index}, "
                    f"not ${lump.index}"
                )
        converted = tuple(self._shell(shell, placement) for shell in shells)
        outer_shells = converted[0]
        cavity_shells = tuple(
            component for group in converted[1:] for component in group
        )
        if len(outer_shells) > 1 and cavity_shells:
            raise CadQueryConversionError(
                f"lump ${lump.index}: cavities in a split non-manifold shell "
                "are not supported"
            )
        try:
            if cavity_shells:
                # The orientation fix of all shells together decides here, as before.
                result = self._add_cavities(self.cq.Solid.makeSolid(outer_shells[0]), cavity_shells)
            elif len(outer_shells) == 1:
                result = self._solid(outer_shells[0], shells[0])
            else:
                solids = tuple(
                    self._solid(component, shells[0])
                    for component in outer_shells
                )
                result = self.cq.Compound.makeCompound(solids)
        except Exception as error:
            raise CadQueryConversionError(
                f"lump ${lump.index}: CadQuery could not build the solid"
            ) from error
        if not result.isValid():
            raise CadQueryConversionError(f"lump ${lump.index}: solid is invalid")
        return result

    def convert_body(self, body: BodyEntity):
        """Convert one decoded body to a Solid or a Compound of its lumps."""

        if not body.wire.is_null:
            raise CadQueryConversionError(
                f"body ${body.index}: wire bodies are not supported yet"
            )
        lumps = self._linked_entities(
            body.lump,
            LumpEntity,
            "next_lump",
            context=f"body ${body.index} lumps",
        )
        if not lumps:
            raise CadQueryConversionError(f"body ${body.index} has no lump")
        for lump in lumps:
            if lump.body.index != body.index:
                raise CadQueryConversionError(
                    f"lump ${lump.index} belongs to body ${lump.body.index}, "
                    f"not ${body.index}"
                )
        placement = self._body_placement(body)
        solids = tuple(self._lump(lump, placement) for lump in lumps)
        if len(solids) == 1:
            return solids[0]
        result = self.cq.Compound.makeCompound(solids)
        if not result.isValid():
            raise CadQueryConversionError(f"body ${body.index}: compound is invalid")
        return result

    def convert_body_faces(self, body: BodyEntity) -> BodyFaces:
        """Convert the faces of one body without sewing them into a solid.

        ``convert_body`` requires closed shells. This is for the bodies it
        refuses: a sheet body, whose faces bound no volume (the region or the
        surface of a drawing), and a body with a face or a seam that cannot be
        built. Every face is converted on its own; a face that fails is
        reported in ``BodyFaces.failures``, not raised, and the other faces
        are kept. The faces are not sewn, so the result has no volume and its
        faces share no edges.

        Raises ``CadQueryConversionError`` when the body has no face or none of
        its faces can be built.
        """

        lumps = self._linked_entities(
            body.lump,
            LumpEntity,
            "next_lump",
            context=f"body ${body.index} lumps",
        )
        placement = self._body_placement(body)
        built: list[tuple[int, object]] = []
        failures: list[tuple[int, CadQueryConversionError]] = []
        for lump in lumps:
            shells = self._linked_entities(
                lump.shell,
                ShellEntity,
                "next_shell",
                context=f"lump ${lump.index} shells",
            )
            for shell in shells:
                faces = self._linked_entities(
                    shell.face,
                    FaceEntity,
                    "next_face",
                    context=f"shell ${shell.index} faces",
                )
                for face in faces:
                    try:
                        built.append((face.index, self._face(face, placement)))
                    except CadQueryConversionError as error:
                        failures.append((face.index, error))
                    except Exception as error:
                        failure = CadQueryConversionError(
                            f"face ${face.index}: CadQuery could not build the face"
                        )
                        failure.__cause__ = error
                        failures.append((face.index, failure))
        if not built:
            if failures:
                raise CadQueryConversionError(
                    f"body ${body.index}: none of its {len(failures)} faces could be built"
                ) from failures[0][1]
            raise CadQueryConversionError(f"body ${body.index} has no face")
        shape = self.cq.Compound.makeCompound(tuple(face for _, face in built))
        self._sewn_faces.extend((index, face.wrapped) for index, face in built)
        return BodyFaces(
            shape,
            tuple(index for index, _ in built),
            tuple(failures),
        )

    def convert(self) -> tuple[cq.Shape, ...]:
        """Convert every decoded body, preserving one result per body."""

        for entity in self.model.entities:
            if isinstance(entity, RawEntity) and entity.type_name == "body":
                raise CadQueryConversionError(
                    f"body ${entity.index}: body has not been decoded"
                )
        return tuple(self.convert_body(body) for body in self.model.bodies())

    def workplane(self) -> cq.Workplane:
        """Return converted body shapes on a CadQuery Workplane stack."""

        if self.backend != "cadquery":
            raise CadQueryDependencyError(
                "A CadQuery Workplane requires cq-acis[cadquery]; with the OCCT "
                "backend use convert() or convert_model_occt() for TopoDS shapes"
            )
        return self.cq.Workplane("XY").newObject(self.convert())


def convert_model(model: AcisModelView, *, backend: str = "auto") -> tuple[cq.Shape, ...]:
    """Convert the supported bodies in any shared ACIS model, one shape per body.

    With the CadQuery backend the shapes are ``cadquery.Shape`` instances; with
    the OCCT backend they are :mod:`cq_acis._occt_shapes` wrappers whose
    ``wrapped`` attribute is the ``TopoDS_Shape``. See :class:`CadQueryConverter`.
    """

    return CadQueryConverter(model, backend=backend).convert()


def convert_model_occt(model: AcisModelView) -> tuple:
    """Convert the supported bodies to OCCT ``TopoDS_Shape`` objects without CadQuery.

    Requires ``OCP`` (``cq-acis[occt]`` or ``cq-acis[cadquery]``). The result holds
    one ``TopoDS_Solid`` or ``TopoDS_Compound`` per source body, in body order.
    """

    return tuple(shape.wrapped for shape in CadQueryConverter(model, backend="occt").convert())


def convert_sat_model(model: AcisModelView, *, backend: str = "auto") -> tuple[cq.Shape, ...]:
    """Backward-compatible entrypoint; accepts SatModel and AcisModel."""

    return convert_model(model, backend=backend)


def to_cadquery(model: AcisModelView) -> cq.Workplane:
    """Convert an AcisModel or legacy SatModel to a CadQuery Workplane."""

    return CadQueryConverter(model, backend="cadquery").workplane()


def import_sat_data(data: str | bytes) -> cq.Workplane:
    """Parse SAT text or bytes and return its bodies on a Workplane."""

    from .entities import parse_sat_model

    return to_cadquery(parse_sat_model(data))


def import_sat_file(path: str | PathLike[str]) -> cq.Workplane:
    """Read an ASCII SAT file and return its bodies on a Workplane."""

    return import_sat_data(Path(path).read_bytes())
