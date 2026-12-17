"""Bounded observed ASM endpoint envelopes, separate from curve tolerances."""

import math

from .extensions import TolerantVertex
from .model import BSplineCurveEntity, EdgeEntity, EllipseCurveEntity, RawEntity, StraightCurveEntity, Vec3

# The save version whose tolerant vertices were observed to save only their own tolerance.
OWN_TOLERANCE_VERSION = 22300


def own_tolerance(converter, reference, placement):
    """The saved tolerance (mm) of a tolerant vertex that records only its own tolerance, else None.

    Only the (-1, -1, tol) scalar profile of ASM 22300, where it was observed, is read: both leading scalars
    unspecified and a finite tolerance above the model resolution, under a similarity placement. The incident
    edges' tolerances are never consulted. Every other profile and save version keeps its own rule
    (``saved_vertex_bound``: there an unset inner scalar must tightly enclose the measured ends).
    """
    if (converter.model.metadata.save_version != OWN_TOLERANCE_VERSION or not placement.preserves_circles
            or not isinstance(converter.model.resolve(reference), RawEntity)):
        return None
    vertex = converter._tolerant_view(reference, context="vertex tolerance")
    if not isinstance(vertex, TolerantVertex) or tuple(vertex.saved_scalars[:2]) != (-1.0, -1.0):
        return None
    tolerance = vertex.saved_scalars[2] * placement.vector(Vec3(1, 0, 0)).magnitude
    if not math.isfinite(tolerance) or tolerance <= converter.tolerance:
        return None
    return tolerance


def endpoint_envelope(converter, reference, placement):
    """Qualify a saved envelope against the complete incident source-edge star.

    This is an observed ASM profile, not a general interpretation of TVERTEX
    scalars. The owner must be a checked, explicitly stored intersection fit.
    The two bounds must tightly enclose the measured star endpoint deviation.
    Neither the saved point nor any incident 3D curve is moved or refitted.
    """
    key = (reference.index, placement)
    if key in converter._vertex_envelopes:
        return converter._vertex_envelopes[key]
    if not placement.preserves_circles or not isinstance(converter.model.resolve(reference), RawEntity):
        return None
    vertex = converter._tolerant_view(reference, context="endpoint envelope")
    if not isinstance(vertex, TolerantVertex) or vertex.source_flag != 1 or vertex.saved_scalars[0] != -1:
        return None
    scale = placement.vector(Vec3(1, 0, 0)).magnitude
    inner, outer = (v * scale for v in vertex.saved_scalars[1:])
    resolution = converter.tolerance
    rounding = 128 * math.ulp(max(1., outer))
    if not (resolution < inner <= outer and outer - inner <= resolution + rounding):
        return None
    owner = converter._require(vertex.vertex.edge, EdgeEntity, context="endpoint envelope owner")
    owner_curve = converter._resolve_geometry(owner.curve)
    supported = converter._supported_curves.get(owner.curve.index)
    if (owner.raw.type_name != "edge" or supported is None or supported.kind != "int_int_cur"
            or reference not in (owner.start_vertex, owner.end_vertex)):
        return None
    from ._supported_curves import validate_fit
    if owner_curve.index not in converter._checked_supported_curves:
        converter.supported_curve_checks.append(validate_fit(converter, supported, placement))
        converter._checked_supported_curves.add(owner_curve.index)
    point = placement.point_vector(converter._vertex_location(reference, context="endpoint envelope point"))
    star = []
    for item in converter.model.entities:
        if isinstance(item, RawEntity) and item.type_name == "tedge-edge":
            item = converter._require(item.index, EdgeEntity, context="endpoint envelope incidence")
        if not isinstance(item, EdgeEntity) or reference not in (item.start_vertex, item.end_vertex):
            continue
        if item.start_vertex == item.end_vertex:
            return None
        curve = converter._resolve_geometry(item.curve)
        if not isinstance(curve, (StraightCurveEntity, EllipseCurveEntity, BSplineCurveEntity)):
            return None
        if isinstance(curve, BSplineCurveEntity) and curve.fit_tolerance > (converter.model.metadata.resabs or 1e-6):
            view = converter._supported_curves.get(curve.index)
            if view is None:
                return None
            converter.supported_curve_checks.append(validate_fit(converter, view, placement))
        parameters = (item.start_parameter, item.end_parameter)
        if any(t is None or not math.isfinite(t) for t in parameters) or parameters[0] >= parameters[1]:
            return None
        parameters = [(-1 if item.reversed else 1) * t for t in parameters]
        if curve.parameter_range is not None and any(
                (curve.parameter_range.lower is not None and t < curve.parameter_range.lower)
                or (curve.parameter_range.upper is not None and t > curve.parameter_range.upper)
                for t in parameters):
            return None
        points = [placement.point_vector(curve.origin + curve.direction * t
                  if isinstance(curve, StraightCurveEntity) else curve.evaluate(t)) for t in parameters]
        index = 0 if item.start_vertex == reference else 1
        deviation = (points[index] - point).magnitude
        opposite = item.end_vertex if index == 0 else item.start_vertex
        opposite_point = placement.point_vector(converter._vertex_location(opposite, context="endpoint envelope opposite"))
        # A vertex ball cannot consume an incident edge or the opposite point.
        if (not math.isfinite(deviation) or deviation > inner + rounding
                or min((points[1-index] - point).magnitude, (opposite_point - point).magnitude) <= 2 * outer):
            return None
        star.append(dict(edge=item.index, curve=curve.index, parameter=parameters[index], deviation_mm=deviation))
    if len(star) < 2:
        return None
    maximum = max(item["deviation_mm"] for item in star)
    if maximum <= resolution or inner - maximum > resolution or outer - maximum > resolution + rounding:
        return None
    result = dict(vertex=reference.index, owner_edge=owner.index, source_point_mm=list(placement.point(
        converter._vertex_location(reference, context="endpoint envelope point"))),
        saved_scalars_source_units=vertex.saved_scalars, incident_edges=star,
        profile="ASM 22700 / embedded 22601; flag 1, legacy -1, checked full int_int_cur owner",
        scale_to_mm=scale, model_resolution_mm=resolution,
        max_endpoint_deviation_mm=maximum, tolerance_mm=outer,
        method="observed ASM endpoint envelope; complete incident source star; unchanged saved point and curves")
    converter._vertex_envelopes[key] = result
    converter.tolerant_vertex_envelopes.append(result)
    return result


def _incident_star(converter, reference, placement):
    """Measure the end of every edge at a tolerant vertex against its saved point.

    Returns ``None`` unless the complete incident star is explicit: straight
    lines, ellipses and B-splines that are exact, checked supported fits or
    stored approximations, each with a finite increasing interval.
    """
    from .cadquery import CadQueryConversionError
    from .extensions import TolerantEdge
    scale = placement.vector(Vec3(1, 0, 0)).magnitude
    point = placement.point_vector(converter._vertex_location(reference, context="tolerant vertex bound point"))
    star = []
    for index in converter._incident_edges().get(reference.index, ()):
        try:
            item = converter._require(index, EdgeEntity, context="tolerant vertex bound incidence")
            curve = converter._resolve_geometry(item.curve)
        except CadQueryConversionError:
            return None
        if not isinstance(curve, (StraightCurveEntity, EllipseCurveEntity, BSplineCurveEntity)):
            return None
        fit = converter._approximation_tolerance(curve)
        if isinstance(curve, BSplineCurveEntity) and not fit and curve.fit_tolerance > (
                converter.model.metadata.resabs or 1e-6) and curve.index not in converter._supported_curves:
            return None
        parameters = (item.start_parameter, item.end_parameter)
        if any(t is None or not math.isfinite(t) for t in parameters) or parameters[0] >= parameters[1]:
            return None

        def evaluate(t):
            t = (-1 if item.reversed else 1) * t
            if isinstance(curve, StraightCurveEntity):
                return placement.point_vector(curve.origin + curve.direction * t)
            if isinstance(curve, BSplineCurveEntity) and not curve.knots[0] <= t <= curve.knots[-1]:
                if not fit:
                    raise ValueError("parameter outside the saved curve")
                t = curve.knots[0] + (t - curve.knots[0]) % (curve.knots[-1] - curve.knots[0])
            return placement.point_vector(curve.evaluate(t))

        try:
            ends = [evaluate(t) for t in parameters]
            middle = evaluate((parameters[0] + parameters[1]) / 2)
        except (ValueError, OverflowError):
            return None
        closed = item.start_vertex == item.end_vertex
        view = converter._topology_views.get(index)
        for which in ((0, 1) if closed else ((0,) if item.start_vertex == reference else (1,))):
            deviation = (ends[which] - point).magnitude
            if not math.isfinite(deviation):
                return None
            if closed:
                far = (middle - point).magnitude
            else:
                opposite = item.end_vertex if which == 0 else item.start_vertex
                opposite_point = placement.point_vector(
                    converter._vertex_location(opposite, context="tolerant vertex bound opposite"))
                far = min((ends[1 - which] - point).magnitude, (opposite_point - point).magnitude)
            star.append(dict(edge=item.index, curve=curve.index, deviation_mm=deviation, fit_tolerance_mm=fit,
                             far_mm=far,
                             tolerant_edge_bound_mm=view.saved_scalar * scale if isinstance(view, TolerantEdge) else None))
    return point, scale, star


def saved_vertex_bound(converter, reference, placement):
    """Qualify the saved bound of a tolerant vertex against its complete incident star.

    Two profiles observed on ASM 22400 to 23200 are admitted. Neither is a
    vendor-qualified interpretation of the TVERTEX fields: in both, the saved
    scalars are used only when the measured source geometry explains them.

    *On tolerant edges.* The largest saved scalar covers the end of every
    incident curve (a stored fit adds its own fit tolerance) and is at most
    one and a half times the largest of the measured exact end distances and
    the saved scalars of the incident tolerant edges, plus one model
    resolution.

    *On ordinary edges only*, for a vertex read by the layout-only reader. The
    saved pair tightly encloses the measured maximum of the exact incident
    ends, as in :func:`endpoint_envelope`: no exact end lies beyond the inner
    scalar, the inner scalar exceeds the maximum by at most one resolution and
    the outer scalar exceeds the inner one by at most one resolution. An unset
    inner scalar (-1) leaves the outer scalar to enclose the maximum in the
    same way. The end of a stored fit is not the end of its source curve; it
    has to lie within the outer scalar plus its own fit tolerance, and at
    least one incident curve has to be exact.

    The bound may not reach the far end or the middle of an incident edge.
    The saved point and every curve stay unchanged. Loose, underreported or
    unexplained scalars return ``None`` and relax nothing.
    """
    key = (reference.index, placement)
    if key in converter._saved_vertex_bounds:
        return converter._saved_vertex_bounds[key]
    converter._saved_vertex_bounds[key] = None
    if not placement.preserves_circles or not isinstance(converter.model.resolve(reference), RawEntity):
        return None
    vertex = converter._tolerant_view(reference, context="tolerant vertex bound")
    if not isinstance(vertex, TolerantVertex):
        return None
    measured = _incident_star(converter, reference, placement)
    if measured is None:
        return None
    point, scale, star = measured
    if not star:
        return None
    resolution = converter.tolerance
    legacy, inner, outer = (v if v == -1 else v * scale for v in vertex.saved_scalars)
    edge_bounds = [item["tolerant_edge_bound_mm"] for item in star if item["tolerant_edge_bound_mm"] is not None]
    exact = [item["deviation_mm"] for item in star if not item["fit_tolerance_mm"]]
    if edge_bounds:
        bound = max(legacy, inner, outer)
        if not (math.isfinite(bound) and bound > 0):
            return None
        if any(item["deviation_mm"] > bound + resolution + item["fit_tolerance_mm"] for item in star):
            return None
        # Observed: a saved vertex bound is at most one and a half times what
        # its tolerant edges and exact ends explain, plus one resolution.
        if bound > 1.5 * max(edge_bounds + exact) * (1 + 1e-9) + resolution:
            return None
        tolerance = bound + resolution
        profile = "tolerant vertex on tolerant edges"
        method = "observed tolerant vertex bound explained by its incident tolerant edges"
    else:
        if reference.index not in converter._boundary_views or legacy != -1 or not exact or len(star) < 2:
            return None
        # Measured ends carry evaluation noise far below the model resolution.
        rounding = max(128 * math.ulp(max(1., outer)), 1e-6 * resolution)
        maximum = max(exact)
        if not (math.isfinite(outer) and outer > resolution and maximum > resolution):
            return None
        if inner == -1:
            enclosing = outer
        elif resolution < inner <= outer and outer - inner <= resolution + rounding:
            enclosing = inner
        else:
            return None
        if maximum > enclosing + rounding or enclosing - maximum > resolution + rounding:
            return None
        if any(item["deviation_mm"] > outer + item["fit_tolerance_mm"] + rounding for item in star):
            return None
        bound, tolerance = enclosing, outer
        profile = "tolerant vertex on ordinary edges; legacy -1, exact incident ends"
        method = "observed tolerant vertex envelope enclosing the measured exact incident ends"
    # The vertex ball cannot consume an incident edge, its middle or its far end.
    if any(item["far_mm"] <= 2 * tolerance for item in star):
        return None
    result = dict(vertex=reference.index, source_point_mm=[point.x, point.y, point.z],
        saved_scalars_source_units=vertex.saved_scalars, source_flag=vertex.source_flag, incident_edges=star,
        profile=f"ASM {converter.model.metadata.save_version}; {profile}",
        scale_to_mm=scale, model_resolution_mm=resolution, saved_bound_mm=bound,
        max_endpoint_deviation_mm=max(item["deviation_mm"] for item in star), tolerance_mm=tolerance,
        method=method + "; unchanged saved point and curves")
    converter._saved_vertex_bounds[key] = result
    converter.tolerant_vertex_bounds.append(result)
    return result
