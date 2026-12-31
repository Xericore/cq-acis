"""Qualified chart seams for cylindrical faces with two winding boundaries.

``periodic_seam_face`` extends this to circular cylinder and cone faces with any loop count and any
boundary curve (two opposite rim windings plus non-winding holes), with a seam parameter clear of every source
vertex and hole. When the holes together cover the full turn, the seam crosses some of them instead. A cutout that
touches a rim in a vertex is stored in the loop of the rim; it is taken for the hole it is when the loop as stored is
refused. A face it does not qualify stays ``geometry.face_invalid``.
"""
from __future__ import annotations

import math


class _CutRefused(Exception):
    """The default chart cut does not qualify or does not verify.

    ``error`` is raised when the qualified seam refuses the face too; without one the face has no result.
    """

    def __init__(self, reason, error=None):
        super().__init__(reason)
        self.error = error


def cylinder_seam_face(converter, face, loops, wires, geometry, original, placement, *, elliptic_sections=False):
    """Add a chart seam by the default cut, or by ``periodic_seam_face`` when the default cut fails.

    A source the default cut refuses with an error, a saved profile range, and a face ``periodic_seam_face``
    has already refused are not handed over. A loop with closed parts is: they were left out when it refused.
    """
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
    from OCP.TopoDS import TopoDS
    from ._touching_wires import closed_wires
    # The cut works on the edges and vertices of the wires; the qualified seam starts from them as built.
    untouched = tuple(converter.cq.Wire(TopoDS.Wire_s(BRepBuilderAPI_Copy(wire.wrapped, False, False).Shape()))
                      for wire in wires)
    refusals = len(converter.periodic_seam_refusals)
    try:
        return _default_cut_face(converter, face, loops, wires, geometry, original, placement,
                                 elliptic_sections=elliptic_sections)
    except _CutRefused as refused:
        profile = converter._resolve_geometry(face.surface).profile_range
        saved = profile is not None and (profile.lower is not None or profile.upper is not None)
        if not saved and (len(converter.periodic_seam_refusals) == refusals
                          or closed_wires([wire.wrapped for wire in untouched]) is not None):
            result = periodic_seam_face(converter, face, loops, untouched, geometry, placement,
                                        default_cut_refused=str(refused))
            if result is not None:
                return result
        if refused.error is not None:
            raise refused.error
        return None


def _default_cut_face(converter, face, loops, wires, geometry, original, placement, *, elliptic_sections=False):
    """Add a chart seam, retaining every oriented source curve and trim interval.

    Rims can contain circular arcs, generator segments and oblique elliptic
    sections. Both boundaries must wind once, in opposite directions.
    Returns what ``periodic_seam_face`` makes of a face that goes there directly;
    raises ``_CutRefused`` for a face the cut does not build.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
    from OCP.Geom import Geom_Circle, Geom_Line, Geom_Ellipse, Geom_CylindricalSurface
    from OCP.Geom2d import Geom2d_Line
    from OCP.ShapeFix import ShapeFix_Face
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopoDS import TopoDS
    from .cadquery import CadQueryConversionError
    from .model import EdgeEntity, EllipseCurveEntity, StraightCurveEntity, VertexEntity

    if not elliptic_sections and (len(loops) != 2 or len(wires) != 2
                                  or not isinstance(geometry.surface, Geom_CylindricalSurface)):
        return periodic_seam_face(converter, face, loops, wires, geometry, placement)
    if len(loops) != 2 or len(wires) != 2:
        return None
    source_surface = converter._resolve_geometry(face.surface)
    rims = [converter._coedges(loop) for loop in loops]
    coedges = [co for rim in rims for co in rim]
    source_edges = [converter.model.resolve(co.edge) for co in coedges]
    if (any(co.raw.type_name == 'tcoedge-coedge' for co in coedges)
            or any(getattr(getattr(e, 'raw', e), 'type_name', None) == 'tedge-edge' for e in source_edges)):
        # Tolerant sections are not elliptic sections of the support; the general chart seam checks each
        # boundary curve against its built edge's own tolerance instead.
        return periodic_seam_face(converter, face, loops, wires, geometry, placement)
    if any(co.raw.type_name != 'coedge' or not co.pcurve.is_null for co in coedges):
        raise _CutRefused('saved UV curve or unresolved coedge')
    if any(not isinstance(e, EdgeEntity) or e.raw.type_name != 'edge' for e in source_edges):
        raise _CutRefused('unresolved edge record')
    curves = [converter._resolve_geometry(edge.curve) for edge in source_edges]
    mitred_rims = not elliptic_sections and any(
        isinstance(curve, EllipseCurveEntity) and not curve.is_circle() for curve in curves)
    elliptic_sections = elliptic_sections or mitred_rims
    saved_ranges = (source_surface.u_range, source_surface.v_range)
    if elliptic_sections:
        saved_ranges += (source_surface.profile_range,)
    if any(r is not None and (r.lower is not None or r.upper is not None)
           for r in saved_ranges):
        raise _CutRefused('saved chart or profile range')
    if elliptic_sections:
        if any(not isinstance(curve, (EllipseCurveEntity, StraightCurveEntity)) for curve in curves):
            raise _CutRefused('a rim curve is neither a section nor a generator')
        _check_elliptic_sections(converter, source_edges, curves, wires, geometry, placement)
    for source_edge in source_edges:
        vertices = [converter.model.resolve(v) for v in (source_edge.start_vertex, source_edge.end_vertex)]
        if any(not isinstance(v, VertexEntity) or v.raw.type_name != 'vertex' for v in vertices):
            raise _CutRefused('unresolved vertex record')
    boundary_points = [v.toTuple() for wire in wires for v in wire.Vertices()]
    for source_edge in source_edges:
        for vertex in (source_edge.start_vertex, source_edge.end_vertex):
            point = placement.point(converter._vertex_location(vertex, context='cylinder seam source vertex'))
            if not any(math.dist(point, actual) <= converter.tolerance for actual in boundary_points):
                raise CadQueryConversionError('cylinder trim does not retain a saved source vertex',
                                              code='geometry.analytic_trim_mismatch')
    boundaries = []
    winding = []
    # The face builder fits the UV curve of an edge it cannot place in closed
    # form: an elliptic section, or a generator of a cylinder whose axis is
    # not along a coordinate axis. A fitted curve carries the roundoff of its
    # fit, so a straight UV curve is told by its points and a turn is counted
    # within the roundoff of the chart. A boundary winds a whole number of
    # times, which that roundoff cannot blur. ``fitted`` marks a face only
    # these allowances admit: for it, a seam that does not verify is no
    # result, as it was before they existed, rather than an error.
    angle_slack, _ = converter._chart_slack(geometry)
    fitted = False
    for wire in wires:
        delta = [0., 0.]
        for edge in wire.Edges():
            curve = BRep_Tool.Curve_s(edge.wrapped, 0., 0.)
            pc = BRep_Tool.CurveOnSurface_s(edge.wrapped, original.wrapped, 0., 0.)
            if not isinstance(curve, (Geom_Circle, Geom_Ellipse, Geom_Line)) or pc is None:
                if elliptic_sections:
                    raise _CutRefused('a rim edge has no analytic curve or no UV curve')
                return periodic_seam_face(converter, face, loops, wires, geometry, placement)
            first, last = BRep_Tool.Range_s(edge.wrapped)
            linear_uv = isinstance(curve, Geom_Line) or not elliptic_sections
            if linear_uv and not isinstance(pc, Geom2d_Line):
                if not _straight_in_chart(pc, first, last, angle_slack, converter.tolerance):
                    if elliptic_sections:
                        raise _CutRefused('the UV curve of a generator is not straight')
                    return periodic_seam_face(converter, face, loops, wires, geometry, placement)
                fitted = True
            start, end = pc.Value(first), pc.Value(last)
            sign = -1 if edge.wrapped.Orientation() == TopAbs_REVERSED else 1
            delta[0] += sign * (end.X() - start.X())
            delta[1] += sign * (end.Y() - start.Y())
            boundaries.append((edge, curve, first, last))
        excess = abs(abs(delta[0]) - 2 * math.pi)
        if excess > angle_slack or abs(delta[1]) > converter.tolerance:
            raise _CutRefused('a rim does not wind once around the axis')
        fitted = fitted or excess > 1e-10
        winding.append(delta[0])
    if abs(sum(winding)) > (2 * angle_slack if fitted else 1e-10):
        if fitted:
            raise _CutRefused('the rim windings have inconsistent senses')
        raise CadQueryConversionError('cylinder boundary windings have inconsistent senses',
                                      code='geometry.boundary_orientation')
    # When both rims of a mitred cylinder are segmented, or a single section is
    # split across several trims, the default cut can land on a physical rim
    # junction: the face stays valid, but its tessellation overlaps the
    # neighbouring face there (an edge used three times, inverted triangles).
    # Trial on a copy, so a rejected cut leaves the input wires unchanged, and
    # put such a seam clear of every source vertex instead. When the chart seam
    # refuses the face, the valid default cut is kept.
    curves_by_use = {co.index: edge.curve.index for co, edge in zip(coedges, source_edges)}
    split_section = any(len(rim) > 1 and len({curves_by_use[co.index] for co in rim}) == 1 for rim in rims)
    check_cut = mitred_rims and (all(len(rim) > 1 for rim in rims) or split_section)
    # The uses of the face as given, read before the seam tool works on it.
    given = _given_senses(converter, original, boundaries) if placement.orientation_sign > 0 else boundaries
    shape = (TopoDS.Face_s(BRepBuilderAPI_Copy(original.wrapped, False, False).Shape())
             if check_cut else original.wrapped)
    fixer = ShapeFix_Face(shape)
    fixer.SetPrecision(converter.tolerance)
    fixer.SetMaxTolerance(converter.tolerance)
    if not fixer.FixMissingSeam():
        raise _CutRefused('no default cut was made')
    result = converter.cq.Face(fixer.Face())
    if check_cut and _seam_on_a_vertex(converter, result, wires):
        # A valid cut goes before the closed parts of a loop; ``cylinder_seam_face`` offers them when it fails.
        rerouted = periodic_seam_face(converter, face, loops, wires, geometry, placement, closed_parts=False)
        if rerouted is not None:
            return rerouted
    # FixMissingSeam may reverse every wire to give the chart its natural
    # orientation. Undo only that, so the repair never changes the sense of
    # the face it was given: a face the caller flips afterwards was built
    # from wholly reversed source loops, and its seamed edges are compared
    # with those uses. A mixture of changed senses is never accepted.
    restored = False
    if placement.orientation_sign > 0:
        boundaries = given
        senses = []
        for edge in result.Edges():
            if BRep_Tool.IsClosed_s(edge.wrapped, result.wrapped):
                continue
            curve = BRep_Tool.Curve_s(edge.wrapped, 0., 0.)
            matches = [source for source, saved, _, _ in boundaries if curve == saved]
            if len(matches) == 1:
                senses.append(edge.wrapped.Orientation() != matches[0].wrapped.Orientation())
        if senses and all(senses):
            result = converter._reverse_face(result)
            restored = True
    try:
        proof = _check_seam_boundaries(converter, result, geometry.surface, boundaries)
    except CadQueryConversionError as error:
        raise _CutRefused(str(error), error) from error
    except Exception as error:
        raise _CutRefused(str(error), None if fitted else CadQueryConversionError(
            f'face ${face.index}: cylinder seam verification failed: {error}',
            code='geometry.analytic_trim_mismatch')) from error
    converter.periodic_seam_faces.append(dict(face=face.index,
        loops=[loop.index for loop in loops], edges=[co.edge.index for co in coedges],
        method='cylinder chart seam; unchanged oriented 3D curves and complete trim intervals',
        elliptic_sections=elliptic_sections, source_sense_restored=restored,
        fitted_uv_curves=fitted, **proof))
    return result


def _given_senses(converter, original, boundaries):
    """``boundaries`` with each source use in its sense in the unseamed face ``original``.

    The face is built from the source loops either as they are or with every
    loop reversed (a face its caller flips afterwards). Only that wholesale
    relation is taken over; a face whose uses agree with the source in part,
    or whose uses cannot be paired one to one, keeps the source senses.
    """
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    uses = []
    explorer = TopExp_Explorer(original.wrapped, TopAbs_EDGE)
    while explorer.More():
        uses.append(TopoDS.Edge_s(explorer.Current()))
        explorer.Next()
    turned = []
    for source, saved, _, _ in boundaries:
        matches = [use for use in uses if BRep_Tool.Curve_s(use, 0., 0.) == saved]
        if len(matches) != 1 or not matches[0].IsSame(source.wrapped):
            return boundaries
        turned.append(matches[0].Orientation() != source.wrapped.Orientation())
    if len(uses) != len(boundaries) or not turned or not all(turned):
        return boundaries
    return [(converter.cq.Edge(source.wrapped.Reversed()), saved, first, last)
            for source, saved, first, last in boundaries]


def _seam_on_a_vertex(converter, result, wires) -> bool:
    """Whether a seam edge of ``result`` passes within the tolerance of a source vertex."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    for edge in result.Edges():
        if BRep_Tool.IsClosed_s(edge.wrapped, result.wrapped):
            for wire in wires:
                for vertex in wire.Vertices():
                    distance = BRepExtrema_DistShapeShape(vertex.wrapped, edge.wrapped)
                    if not distance.IsDone() or distance.Value() <= converter.tolerance:
                        return True
    return False


def seam_pinches_a_hole(result) -> bool:
    """Whether a hole of the seamed face ``result`` hangs on the chart seam by a single vertex.

    Two boundary edges, or both ends of a closed one, then meet in that vertex on the same side of the seam. At the
    end of the seam a rim has one edge end on each side, a full turn apart, and so has a hole that the seam crosses.
    The edges are not walked in order: a wire explorer can take the wrong branch at such a vertex. A face that cannot
    be examined counts as sound.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.TopExp import TopExp
    try:
        on_seam, ends = [], []
        for edge in result.Edges():
            vertices = TopExp.FirstVertex_s(edge.wrapped), TopExp.LastVertex_s(edge.wrapped)
            if BRep_Tool.IsClosed_s(edge.wrapped, result.wrapped):
                on_seam.extend(vertices)
            else:
                curve = BRepAdaptor_Curve2d(edge.wrapped, result.wrapped)
                ends.extend(zip(vertices, (curve.Value(curve.FirstParameter()).X(),
                                           curve.Value(curve.LastParameter()).X())))
        for vertex in on_seam:
            sides = [u for other, u in ends if other.IsSame(vertex)]
            if any(abs(u - v) < math.pi for i, u in enumerate(sides) for v in sides[:i]):
                return True
    except Exception:
        return False
    return False


def _straight_in_chart(pcurve, first, last, angle_slack, length_slack) -> bool:
    """Whether a fitted UV curve is the straight segment between its ends.

    The UV curve of a generator or of a circular section of a cylinder is a
    straight line of the chart, run at a constant rate. The curve is taken as
    that line when no point of it leaves the chord, at the same fraction of
    the interval, by more than the roundoff of the chart.
    """
    start, end = pcurve.Value(first), pcurve.Value(last)
    for step in range(1, 16):
        fraction = step / 16
        point = pcurve.Value(first + (last - first) * fraction)
        if (abs(point.X() - (start.X() + (end.X() - start.X()) * fraction)) > angle_slack
                or abs(point.Y() - (start.Y() + (end.Y() - start.Y()) * fraction)) > length_slack):
            return False
    return True


def _check_elliptic_sections(converter, edges, curves, wires, geometry, placement):
    """Check each trim on its parent cylinder, then check the two rims are disjoint."""
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from .cadquery import CadQueryConversionError
    from .model import StraightCurveEntity
    sections = []
    tol, radius = converter.tolerance, geometry.radius
    for edge, curve in zip(edges, curves):
        if isinstance(curve, StraightCurveEntity):
            continue
        first, last = edge.start_parameter, edge.end_parameter
        if first is None or last is None or not math.isfinite(first + last):
            raise CadQueryConversionError('missing or nonfinite elliptic section interval',
                                          code='geometry.analytic_trim_mismatch')
        span = abs(last - first)
        full_turn = math.isclose(span, math.tau, rel_tol=0., abs_tol=1e-10)
        if span == 0 or span > math.tau + 1e-10 or full_turn != (edge.start_vertex == edge.end_vertex):
            raise CadQueryConversionError('elliptic section interval disagrees with its vertices',
                                          code='geometry.analytic_trim_mismatch')
        for t, ref in ((first, edge.start_vertex), (last, edge.end_vertex)):
            vertex = converter._vertex_location(ref, context='elliptic cylinder section')
            endpoint = curve.evaluate(-t if edge.reversed else t)
            if placement.vector(endpoint - vertex).magnitude > tol:
                raise CadQueryConversionError('elliptic section endpoint disagrees with its saved vertex',
                                              code='geometry.analytic_trim_mismatch')
        delta = placement.point_vector(curve.center) - geometry.center
        major = placement.vector(curve.major_axis)
        normal = placement.oriented_direction(curve.normal).normalized()
        minor = normal.cross(major) * abs(curve.ratio)
        axial = normal.dot(geometry.axis)
        radial_center = delta - geometry.axis * delta.dot(geometry.axis)
        projected = [v - geometry.axis * v.dot(geometry.axis) for v in (major, minor)]
        if (radial_center.magnitude > tol or abs(axial) < 1e-8 or abs(normal.dot(major)) > tol
                or any(abs(v.magnitude-radius) > tol for v in projected)
                or abs(projected[0].dot(projected[1])) > tol*radius):
            raise CadQueryConversionError('ellipse is not a section of the source cylinder',
                                          code='geometry.analytic_trim_mismatch')
        sections.append((delta.dot(geometry.axis), -radius*normal.dot(geometry.x_direction)/axial,
                         -radius*normal.dot(geometry.y_direction)/axial))
    if len(edges) == len(sections) == 2:
        # Complete rims have height c + a*cos(U) + b*sin(U) for all U.
        dc, da, db = (b-a for a, b in zip(*sections))
        separation = abs(dc) - math.hypot(da, db)
    else:
        # A mitre switches section planes at a vertex. Extrapolating either
        # ellipse past its saved interval can introduce a spurious crossing.
        distance = BRepExtrema_DistShapeShape(wires[0].wrapped, wires[1].wrapped)
        separation = distance.Value() if distance.IsDone() else math.nan
    if not math.isfinite(separation) or separation <= tol:
        raise CadQueryConversionError('cylinder section boundaries intersect or touch',
                                      code='geometry.analytic_trim_mismatch')


def _check_seam_boundaries(converter, result, surface, boundaries):
    from OCP.BRep import BRep_Tool
    from OCP.BRepLib import BRepLib
    from OCP.Geom import Geom_CylindricalSurface, Geom_RectangularTrimmedSurface
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from ._supported_curves import deviation

    support = BRep_Tool.Surface_s(result.wrapped)
    if isinstance(support, Geom_RectangularTrimmedSurface):
        support = support.BasisSurface()
    def frame(s):
        return (s.Radius(), s.Location().Coord(), s.Position().XDirection().Coord(),
                s.Position().YDirection().Coord(), s.Axis().Direction().Coord())
    if not isinstance(support, Geom_CylindricalSurface) or frame(support) != frame(surface):
        raise ValueError('cylinder support was changed')
    # The seam tool creates a new edge at its default tolerance and may split
    # circles with unset parameter flags. Recompute generated UV clocks and
    # their tolerances, then independently qualify every 3D curve below.
    # This path has no saved pcurves to refit.
    BRepLib.SameParameter_s(result.wrapped, converter.tolerance, True)
    spans = [[] for _ in boundaries]
    maximum = 0.
    seams = []
    # OCCT may round the scaled source precision (e.g. 1e-6 * 10) by one ulp.
    tolerance_limit = math.nextafter(converter.tolerance, math.inf)
    for edge in result.Edges():
        curve = BRep_Tool.Curve_s(edge.wrapped, 0., 0.)
        first, last = BRep_Tool.Range_s(edge.wrapped)
        seam = BRep_Tool.IsClosed_s(edge.wrapped, result.wrapped)
        if seam:
            seams.append(edge)
        else:
            matches = [i for i, (source, saved, _, _) in enumerate(boundaries)
                       if curve == saved and edge.wrapped.Orientation() == source.wrapped.Orientation()]
            if len(matches) != 1:
                raise ValueError('changed, ambiguous or reversed physical boundary')
            spans[matches[0]].append((first, last))
        uses = (edge.wrapped, TopoDS.Edge_s(edge.wrapped.Reversed())) if seam else (edge.wrapped,)
        for use in uses:
            pc = BRep_Tool.CurveOnSurface_s(use, result.wrapped, 0., 0.)
            if pc is None or BRep_Tool.Range_s(use, result.wrapped) != (first, last):
                raise ValueError('missing pcurve or inconsistent trim clock')
            distance = deviation(curve, pc, surface, first, last)
            if not math.isfinite(distance) or distance > converter.tolerance:
                raise ValueError('seam pcurve exceeds source precision')
            maximum = max(maximum, distance)
        if BRep_Tool.Tolerance_s(edge.wrapped) > tolerance_limit:
            raise ValueError('edge tolerance was enlarged')
    if len(seams) != 1 or len(result.Wires()) != 1:
        raise ValueError('expected one chart seam in one wire')
    explorer = TopExp_Explorer(result.wrapped, TopAbs_EDGE)
    senses = []
    while explorer.More():
        use = explorer.Current()
        if use.IsSame(seams[0].wrapped):
            senses.append(use.Orientation())
        explorer.Next()
    if len(senses) != 2 or senses[0] == senses[1]:
        raise ValueError('chart seam must have two opposite uses')
    for (_, curve, first, last), intervals in zip(boundaries, spans):
        epsilon = max(1e-12, 64 * math.ulp(max(1., abs(first), abs(last))))
        if curve.IsPeriodic():
            period = curve.Period()
            normalized = []
            for start, end in intervals:
                length = end - start
                if length <= 0 or length > period + epsilon:
                    raise ValueError('invalid periodic trim length')
                start = first + (start - first) % period
                if first + period - start <= epsilon:
                    start = first
                end = start + length
                if end > first + period + epsilon:
                    normalized.extend(((start, first + period), (first, end - period)))
                else:
                    normalized.append((start, min(end, first + period)))
            intervals = normalized
        cursor = first
        for start, end in sorted(intervals):
            if abs(start - cursor) > epsilon or end <= start:
                raise ValueError('source trim was omitted, overlapped or extended')
            cursor = end
        if not intervals or abs(cursor - last) > epsilon:
            raise ValueError('incomplete source trim coverage')
    vertices = result.Vertices()
    for source, _, _, _ in boundaries:
        for vertex in source.Vertices():
            if not any(math.dist(vertex.toTuple(), other.toTuple()) <= converter.tolerance for other in vertices):
                raise ValueError('source vertex was removed or moved')
    if any(BRep_Tool.Tolerance_s(v.wrapped) > tolerance_limit for v in vertices):
        raise ValueError('vertex tolerance was enlarged')
    if not result.isValid() or not math.isfinite(result.Area()) or result.Area() <= 0:
        raise ValueError('cylinder seam did not produce a valid bounded face')
    return dict(source_edges=len(boundaries), physical_edges=sum(map(len, spans)),
                seam_edges=len(seams), max_deviation_mm=maximum, tolerance_mm=converter.tolerance)


# ---------------------------------------------------------------- periodic faces without a chart seam

# The seam keeps this multiple of the face's largest edge/vertex tolerance away from every source vertex and
# every hole, so that no split point of the seam can be merged with, or mistaken for, a source vertex.
_SEAM_CLEARANCE_FACTOR = 100.0
_LINE_SAMPLES = 64  # Intervals at which the span of a line inside the face is read.
# Exact-inverse UV samples per edge; the count doubles until the UV curve meets the edge's own tolerance.
_UV_SAMPLES = (33, 65, 129, 257, 513, 1025, 2049)
# Largest relative difference between the area of a face whose seam crosses holes and that of its 3D source loops.
# The face area is integrated to 1e-9, and the interpolated UV curves add about as much; both stay well below this.
_LOOP_AREA_TOLERANCE = 1e-7
# Nodes and weights of the five-point Gauss-Legendre rule on [-1, 1].
_GAUSS = ((0., 128 / 225),
          *((side * math.sqrt(5 - 2 * math.sqrt(10 / 7)) / 3, (322 + 13 * math.sqrt(70)) / 900) for side in (-1, 1)),
          *((side * math.sqrt(5 + 2 * math.sqrt(10 / 7)) / 3, (322 - 13 * math.sqrt(70)) / 900) for side in (-1, 1)))


class _Refusal(Exception):
    """A periodic face that the qualified chart seam does not cover: the face stays geometry.face_invalid."""


def periodic_seam_face(converter, face, loops, wires, geometry, placement, *, after_heal=False,
                       default_cut_refused=None, closed_parts=True):
    """Add a chart seam to a circular cylinder/cone face whose boundary has none.

    Qualifies only two loops winding once around the axis in opposite senses plus any number of non-winding
    holes in the band's sense. The UV curves come from the support's exact inverse of each unchanged 3D
    boundary curve (never from a projection or a fit) and are checked against it within the edge's own
    tolerance. The seam lies at a parameter clear of every source vertex and hole; OCCT's ComposeShell inserts
    it on a one-patch grid of the unchanged support. The result keeps every source curve and trim interval,
    all in their source orientation or (a reversed-sense source) all turned into the chart's own sense, as an
    unseamed face leaves BRepLib_MakeFace; the caller applies the face sense. Anything else returns None (the
    caller's geometry.face_invalid) and is recorded in ``converter.periodic_seam_refusals``.

    It also keeps clear of the contact lines that the face will keep inside (``_retraced_edges.kept_lines``).

    Only when the holes leave no such parameter, the seam crosses holes: see ``_crossing_parameter``. Such a face
    must also pass ``_check_boundary_contacts``, and its area must be that of the 3D source loops.

    Only when that is refused and a loop passes one of its vertices twice, its closed parts are tried as loops of
    their own: see ``_seam_of_closed_parts``. ``closed_parts`` is false for a caller that has a valid face already.

    A face bounded by stored fits is first left to ``_heal_approximated_face`` exactly as before: copies of its
    wires wait in ``converter._deferred_periodic_seams`` until ``_face`` calls ``periodic_seam_after_heal``.

    ``default_cut_refused`` is the reason the default chart cut failed on a face handed over from there; every
    record of the face carries it, and its boundary must pass ``_check_boundary_contacts`` as well.
    """
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
    from OCP.Geom import Geom_ConicalSurface, Geom_CylindricalSurface
    from OCP.TopoDS import TopoDS
    from ._retraced_edges import kept_lines

    handover = {} if default_cut_refused is None else dict(default_cut_refused=default_cut_refused)

    def refuse(reason):
        converter.periodic_seam_refusals.append(dict(face=face.index, reason=reason, after_heal=after_heal, **handover))
        return None

    def copied(sources):
        # The seam is built on copies: the caller's wires are never touched, whatever the outcome.
        return tuple(converter.cq.Wire(TopoDS.Wire_s(BRepBuilderAPI_Copy(wire.wrapped, False, False).Shape()))
                     for wire in sources)

    if not isinstance(geometry.surface, (Geom_CylindricalSurface, Geom_ConicalSurface)):
        return refuse('support is not a circular cylinder or cone')
    # Fail closed: an OCCT failure or a conversion error anywhere in the seam code is a refusal of the seam
    # path, so the face stays geometry.face_invalid (never another code, never a later 'could not sew').
    try:
        source_surface = converter._resolve_geometry(face.surface)
        if not after_heal and converter._face_uses_approximation(source_surface, loops):
            converter._deferred_periodic_seams[face.index] = dict(
                loops=loops, wires=copied(wires), geometry=geometry, placement=placement,
                flip=face.reversed != (source_surface.cos_half_angle < 0), default_cut_refused=default_cut_refused)
            return None
        if placement.orientation_sign <= 0:
            return refuse('mirrored placement')
        reason = _unqualified_source(converter, face, loops, wires, placement)
        if reason is not None:
            return refuse(reason)
        if default_cut_refused is not None:
            _check_boundary_contacts(converter, wires)
        lines = kept_lines(loops)
        try:
            result, record = _compose_periodic_seam(converter, copied(wires), geometry, lines)
        except Exception as refused:
            found = None
            if closed_parts:
                try:
                    found = _seam_of_closed_parts(converter, loops, copied(wires), geometry, lines)
                except Exception as error:
                    handover['closed_parts_refused'] = _reason(error)
            if found is None:
                raise
            result, record = found
            record['loops_as_stored_refused'] = _reason(refused)
        converter.periodic_seam_faces.append(dict(face=face.index, loops=[loop.index for loop in loops],
            edges=[co.edge.index for loop in loops for co in converter._coedges(loop)],
            method=('periodic chart seam clear of every source vertex and hole; exact-inverse UV curves; '
                    'unchanged oriented 3D curves and complete trim intervals'),
            after_heal=after_heal, **record, **handover))
        return result
    except Exception as error:  # _Refusal, OCP Standard_Failure, CadQueryConversionError from a deviation check, ...
        return refuse(_reason(error))


def _reason(error):
    return str(error) if isinstance(error, _Refusal) else f'{type(error).__name__}: {error}'


def _seam_of_closed_parts(converter, loops, wires, geometry, lines):
    """``_compose_periodic_seam`` with every closed part of a loop as a loop of its own; None when no loop has two.

    A cutout that touches a rim in one point is stored in the loop of the rim, which then passes that vertex twice.
    Where the two are tangent, the validity check cannot tell which edge follows there (``_touching_wires``), and the
    cutout is not known as a hole that the seam has to miss. With the same edges and vertices in one wire per part, the
    part that winds around the axis is the rim and the others are holes: every condition on holes applies to them.

    The loops as stored must pass ``_check_boundary_contacts``, the parts must not cross each other, and the area must
    be that of the 3D source loops. A boundary that uses an edge twice is left alone: its parts can be lines that
    enclose nothing.
    """
    from ._touching_wires import closed_wires
    edges = [coedge.edge.index for loop in loops for coedge in converter._coedges(loop)]
    if len(edges) != len(set(edges)):
        return None
    found = closed_wires([wire.wrapped for wire in wires])
    if found is None:
        return None
    parts, points = found
    _check_boundary_contacts(converter, wires)
    result, record = _compose_periodic_seam(converter, [converter.cq.Wire(wire) for wire in parts], geometry, lines,
                                            closed_parts=True)
    record['contact_points'] = points
    return result, record


def periodic_seam_after_heal(converter, face, deferred, healed):
    """The deferred seam of a stored-fit face, in the face sense; ``healed`` when it refuses.

    For a face ``_heal_approximated_face`` left invalid, and on request for one whose seam it put in a hole's vertex.
    """
    result = periodic_seam_face(converter, face, deferred['loops'], deferred['wires'], deferred['geometry'],
                                deferred['placement'], after_heal=True,
                                default_cut_refused=deferred['default_cut_refused'])
    if result is None:
        return healed
    return converter._reverse_face(result) if deferred['flip'] else result


def _tolerant_record(converter, reference, view_type):
    """The converter's decoded view of a tolerant record, if it is one of ``view_type``; else None."""
    from .cadquery import CadQueryConversionError
    try:
        view = converter._tolerant_view(reference, context='periodic seam source')
    except CadQueryConversionError:
        return None
    return view if isinstance(view, view_type) else None


def _unqualified_source(converter, face, loops, wires, placement):
    """``cylinder_seam_face``'s source conditions; the reason one fails, else None.

    Tolerant coedges, edges and vertices qualify when the converter decodes them: the seam's UV curves are
    exact inverses of the built 3D curves, checked against each built edge's own tolerance, so a tolerant
    coedge's saved UV curve is not used.
    """
    from .extensions import TolerantCoedge, TolerantEdge, TolerantVertex
    from .model import EdgeEntity, VertexEntity
    source_surface = converter._resolve_geometry(face.surface)
    if any(r is not None and (r.lower is not None or r.upper is not None)
           for r in (source_surface.u_range, source_surface.v_range)):
        return 'saved chart range'
    coedges = [co for loop in loops for co in converter._coedges(loop)]
    for co in coedges:
        if co.raw.type_name == 'tcoedge-coedge':
            if _tolerant_record(converter, co.index, TolerantCoedge) is None:
                return 'saved UV curve or tolerant coedge'
        elif co.raw.type_name != 'coedge' or not co.pcurve.is_null:
            return 'saved UV curve or tolerant coedge'
    source_edges = []
    for co in coedges:
        edge = converter.model.resolve(co.edge)
        if getattr(edge, 'type_name', None) == 'tedge-edge':
            view = _tolerant_record(converter, co.edge, TolerantEdge)
            edge = view.edge if view is not None else None
        elif not isinstance(edge, EdgeEntity) or edge.raw.type_name != 'edge':
            edge = None
        if not isinstance(edge, EdgeEntity):
            return 'tolerant or unresolved edge record'
        source_edges.append(edge)
    for source_edge in source_edges:
        for reference in (source_edge.start_vertex, source_edge.end_vertex):
            vertex = converter.model.resolve(reference)
            if getattr(vertex, 'type_name', None) == 'tvertex-vertex':
                view = _tolerant_record(converter, reference, TolerantVertex)
                vertex = view.vertex if view is not None else None
            elif not isinstance(vertex, VertexEntity) or vertex.raw.type_name != 'vertex':
                vertex = None
            if not isinstance(vertex, VertexEntity):
                return 'tolerant or unresolved vertex record'
    boundary_points = [v.toTuple() for wire in wires for v in wire.Vertices()]
    for source_edge in source_edges:
        for vertex in (source_edge.start_vertex, source_edge.end_vertex):
            point = placement.point(converter._vertex_location(vertex, context='periodic seam source vertex'))
            if not any(math.dist(point, actual) <= converter.tolerance for actual in boundary_points):
                return 'the built boundary does not retain a saved source vertex'
    return None


# Pieces of curve the contact check may compare on one face; a face that needs more is refused.
_CONTACT_STEPS = 400_000


def _bezier_arcs(curve, first, last):
    """The trimmed curve as rational Bezier arcs, each a list of poles (x w, y w, z w, w): the same curve, not a fit."""
    from OCP.Geom import Geom_TrimmedCurve
    from OCP.GeomConvert import GeomConvert, GeomConvert_BSplineCurveToBezierCurve
    pieces = GeomConvert_BSplineCurveToBezierCurve(
        GeomConvert.CurveToBSplineCurve_s(Geom_TrimmedCurve(curve, first, last)))
    arcs = []
    for i in range(1, pieces.NbArcs() + 1):
        arc = pieces.Arc(i)
        poles = []
        for k in range(1, arc.NbPoles() + 1):
            point, weight = arc.Pole(k), arc.Weight(k)
            if not weight > 0:
                raise _Refusal('a contact of the boundary edges cannot be decided: weight not positive')
            poles.append((point.X() * weight, point.Y() * weight, point.Z() * weight, weight))
        arcs.append(poles)
    return arcs


def _halves(arc, s=.5):
    """The Bezier arc split at ``s`` (de Casteljau)."""
    left, right = [arc[0]], [arc[-1]]
    while len(arc) > 1:
        arc = [tuple(x + (y - x) * s for x, y in zip(p, q)) for p, q in zip(arc, arc[1:])]
        left.append(arc[0])
        right.append(arc[-1])
    return left, right[::-1]


def _split(arcs):
    """A run of successive arcs in two: between two arcs, or in the middle of the only one."""
    if len(arcs) > 1:
        return arcs[:len(arcs) // 2], arcs[len(arcs) // 2:]
    return tuple([half] for half in _halves(arcs[0]))


def _poles(arcs):
    return [(x / w, y / w, z / w) for arc in arcs for x, y, z, w in arc]


def _minus(p, q):
    return p[0] - q[0], p[1] - q[1], p[2] - q[2]


def _dot(p, q):
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def _between_chords(one, two):
    """A vector between the closest points of the chords of two pole lists. Only a direction to try."""
    d, e, r = _minus(one[-1], one[0]), _minus(two[-1], two[0]), _minus(one[0], two[0])
    a, b, c, f, g = _dot(d, d), _dot(d, e), _dot(e, e), _dot(d, r), _dot(e, r)
    clamp = lambda x: min(1., max(0., x))
    s = clamp((b * g - c * f) / (a * c - b * b)) if a * c - b * b > 0 else 0.
    v = clamp((b * s + g) / c) if c > 0 else 0.
    s = clamp((b * v - f) / a) if a > 0 else 0.
    return tuple(e[i] * v - d[i] * s - r[i] for i in range(3))


def _proven_gap(one, two):
    """A lower bound of the distance of two curves given by the poles of their arcs (zero or less: none known).

    A Bezier arc of positive weights lies in the convex hull of its poles. The distance of two hulls is at least
    their gap along any direction, so a direction that is not the best one makes the bound smaller, never wrong.
    """
    direction = _between_chords(one, two)
    size = math.sqrt(_dot(direction, direction))
    if not size > 0:
        return 0.
    n = tuple(x / size for x in direction)
    gap = min(_dot(_minus(p, one[0]), n) for p in two) - max(_dot(_minus(p, one[0]), n) for p in one)
    # Roundoff of the poles and of the differences.
    return gap - 32 * math.ulp(max(1., *(abs(x) for p in (*one, *two) for x in p)))


def _extent(poles):
    return max(math.dist(p, poles[0]) for p in poles)


class _ContactSearch:
    """Decides whether points and edges come within a limit, by subdivision with ``_proven_gap``.

    Nothing is found by an iteration that could fail to converge: a piece is left only when it is proven to be
    farther than the limit, and what cannot be decided within the budget is a refusal.
    """

    def __init__(self):
        self.steps = _CONTACT_STEPS

    def _step(self):
        self.steps -= 1
        if self.steps < 0:
            raise _Refusal('a contact of the boundary edges cannot be decided')

    def edges_touch(self, one, two, limit):
        """Whether two edges come within ``limit``; a gap wider by less than a thousandth may count as a contact."""
        pieces = [(one['arcs'], one['poles'], two['arcs'], two['poles'])]
        while pieces:
            self._step()
            a, a_poles, b, b_poles = pieces.pop()
            if _proven_gap(a_poles, b_poles) > limit:
                continue
            if any(math.dist(p, q) <= limit for p in (a_poles[0], a_poles[-1]) for q in (b_poles[0], b_poles[-1])):
                return True
            a_size, b_size = _extent(a_poles), _extent(b_poles)
            if max(a_size, b_size) <= limit / 1000:
                return True
            if a_size >= b_size:
                pieces.extend((half, _poles(half), b, b_poles) for half in _split(a))
            else:
                pieces.extend((a, a_poles, half, _poles(half)) for half in _split(b))
        return False

    def place_on(self, point, edge, limit):
        """Where ``edge`` passes within ``limit`` of ``point`` (arc number plus parameter in the arc), or None."""
        best = None
        pieces = [(0, len(edge['arcs']), edge['arcs'])]
        while pieces:
            self._step()
            low, high, arcs = pieces.pop()
            poles = _poles(arcs)
            for place, end in ((low, poles[0]), (high, poles[-1])):
                distance = math.dist(point, end)
                if distance <= limit and (best is None or distance < best[0]):
                    best = distance, place
            if best is not None and best[0] <= limit / 8:
                break
            if _proven_gap([point], poles) > (limit if best is None else best[0]):
                continue
            if _extent(poles) <= limit / 8:
                best = best or (limit, low)
                continue
            left, right = _split(arcs)
            middle = low + len(left) if len(arcs) > 1 else (low + high) / 2
            pieces.extend(((middle, high, right), (low, middle, left)))
        return None if best is None else best[1]


def _check_boundary_contacts(converter, wires):
    """Refuse a boundary loop that overlaps itself without retracing, and loops that touch each other.

    The validity check compares UV curves, and does not see a short overlap of two interpolated ones. This
    decides from the 3D source curves and their trims, within the tolerances of the edges and their vertices.

    Loops: every pair of edges of two loops must be proven farther apart than the limit.

    One loop: two edges may share a run only when it is all of both, walked in opposite senses; a retrace saved as
    one edge down and two edges back is refused. A shared run of two curves ends where an arc (the piece between
    two knots) of one of them ends. So the arc ends that lie on the other edge bound every run, and there is a run
    between two of them when a quarter point between them is on the other edge as well. Not seen are: a run no
    longer than the tolerances of both edges, which is taken for their joint; two different curves that come within
    the tolerances for a while between arc ends; an edge that runs back over itself; edges of one loop that cross
    or touch in a point, which are left to the validity check.
    """
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_REVERSED, TopAbs_VERTEX
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    search = _ContactSearch()

    def explore(shape, kind):
        explorer = TopExp_Explorer(shape, kind)
        while explorer.More():
            yield explorer.Current()
            explorer.Next()

    def trimmed(edge, loop):
        curve = BRep_Tool.Curve_s(edge, 0., 0.)
        if curve is None:
            raise _Refusal('boundary edge without a 3D curve')
        arcs = _bezier_arcs(curve, *BRep_Tool.Range_s(edge))
        slack = max([converter.tolerance, BRep_Tool.Tolerance_s(edge),
                     *(BRep_Tool.Tolerance_s(TopoDS.Vertex_s(v)) for v in explore(edge, TopAbs_VERTEX))])
        poles = _poles(arcs)
        joints = [_poles([arc])[0] for arc in arcs] + [poles[-1]]
        ends = joints[0], joints[-1]
        return dict(loop=loop, arcs=arcs, poles=poles, slack=slack, joints=joints,
                    low=[min(x) for x in zip(*poles)], high=[max(x) for x in zip(*poles)],
                    walk=ends[::-1] if edge.Orientation() == TopAbs_REVERSED else ends)

    def in_box(point, edge, limit):
        return all(low - limit <= x <= high + limit for x, low, high in zip(point, edge['low'], edge['high']))

    def on(point, edge, limit):
        return search.place_on(point, edge, limit) if in_box(point, edge, limit) else None

    def check_pair(one, two):
        limit = one['slack'] + two['slack']
        marks = [i for i, joint in enumerate(one['joints']) if on(joint, two, limit) is not None]
        marks.extend(place for place in (on(joint, one, limit) for joint in two['joints']) if place is not None)
        marks.sort()
        common = []
        for low, high in zip(marks, marks[1:]):
            points = []
            for k in range(5):
                place = low + (high - low) * k / 4
                arc = min(int(place), len(one['arcs']) - 1)
                points.append(_poles([_halves(one['arcs'][arc], place - arc)[1]])[0])
            if sum(map(math.dist, points, points[1:])) > limit:
                common.extend(on(point, two, limit) is not None for point in points[1:-1])
        if any(common) and not (all(common) and math.dist(*one['walk']) > limit
                                and math.dist(one['walk'][0], two['walk'][1]) <= limit
                                and math.dist(one['walk'][1], two['walk'][0]) <= limit):
            raise _Refusal('a boundary loop overlaps itself without retracing')

    edges = [trimmed(TopoDS.Edge_s(edge), i) for i, wire in enumerate(wires)
             for edge in explore(wire.wrapped, TopAbs_EDGE)]
    widest = [max((edge['slack'] for edge in edges if edge['loop'] == i), default=0.) for i in range(len(wires))]
    # Edges whose pole boxes are apart cannot meet: sorted along the longest side, only neighbours are compared.
    axis = max(range(3), key=lambda i: max(e['high'][i] for e in edges) - min(e['low'][i] for e in edges))
    edges.sort(key=lambda edge: edge['low'][axis])
    near = []
    for i, one in enumerate(edges):
        for two in edges[i + 1:]:
            limit = widest[one['loop']] + widest[two['loop']]
            if two['low'][axis] > one['high'][axis] + 2 * max(widest):
                break
            if all(one['low'][i] <= two['high'][i] + limit and two['low'][i] <= one['high'][i] + limit
                   for i in range(3)):
                near.append((one, two, limit))
    for one, two, _ in near:
        if one['loop'] == two['loop']:
            check_pair(one, two)
    for one, two, limit in near:
        if one['loop'] != two['loop'] and search.edges_touch(one, two, limit):
            raise _Refusal('two boundary loops touch')


class _Chart:
    """The exact inverse of an OCCT circular cylinder/cone chart (u = atan2 in the frame, v along the axis)."""

    def __init__(self, surface):
        from OCP.Geom import Geom_ConicalSurface
        position = surface.Position()
        o, x, y, z = position.Location(), position.XDirection(), position.YDirection(), position.Direction()
        self.origin = (o.X(), o.Y(), o.Z())
        self.axes = tuple((d.X(), d.Y(), d.Z()) for d in (x, y, z))
        self.cone = isinstance(surface, Geom_ConicalSurface)
        angle = surface.SemiAngle() if self.cone else 0.
        self.reference = surface.RefRadius() if self.cone else surface.Radius()
        self.sin, self.cos = math.sin(angle), math.cos(angle)

    def inverse(self, point):
        d = (point.X() - self.origin[0], point.Y() - self.origin[1], point.Z() - self.origin[2])
        x, y, z = (sum(a * b for a, b in zip(d, axis)) for axis in self.axes)
        v = z / self.cos
        if self.radius(v) <= 0:
            raise _Refusal('boundary point at or beyond the cone apex')
        return math.atan2(y, x), v

    def radius(self, v):
        return self.reference + v * self.sin


def _uv_curve(curve, first, last, chart, surface, limit):
    """The UV curve of one edge: exact-inverse points at the edge's own 3D parameters, exact when linear,
    otherwise interpolated; accepted only within ``limit`` of the 3D curve. Returns (pcurve, samples, deviation,
    kind) with samples ``(t, u, v)``, u continuous."""
    from OCP.Geom2d import Geom2d_BSplineCurve
    from OCP.Geom2dAPI import Geom2dAPI_Interpolate
    from OCP.TColgp import TColgp_Array1OfPnt2d, TColgp_HArray1OfPnt2d
    from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_HArray1OfReal
    from OCP.gp import gp_Pnt2d
    from .cadquery import CadQueryConversionError
    from ._supported_curves import deviation
    for count in _UV_SAMPLES:
        samples = []
        for i in range(count):
            t = first + (last - first) * i / (count - 1)
            u, v = chart.inverse(curve.Value(t))
            if samples:
                u += round((samples[-1][1] - u) / (2 * math.pi)) * 2 * math.pi
            samples.append((t, u, v))
        (t0, u0, v0), (t1, u1, v1) = samples[0], samples[-1]
        scale = max(1., abs(u0), abs(u1), abs(v0), abs(v1))
        linear = all(abs(u - u0 - (u1 - u0) * (t - t0) / (t1 - t0)) <= 1e-12 * scale
                     and abs(v - v0 - (v1 - v0) * (t - t0) / (t1 - t0)) <= 1e-12 * scale for t, u, v in samples)
        if linear:
            poles = TColgp_Array1OfPnt2d(1, 2)
            poles.SetValue(1, gp_Pnt2d(u0, v0))
            poles.SetValue(2, gp_Pnt2d(u1, v1))
            knots = TColStd_Array1OfReal(1, 2)
            knots.SetValue(1, first)
            knots.SetValue(2, last)
            multiplicities = TColStd_Array1OfInteger(1, 2)
            multiplicities.SetValue(1, 2)
            multiplicities.SetValue(2, 2)
            pcurve = Geom2d_BSplineCurve(poles, knots, multiplicities, 1)
        else:
            points = TColgp_HArray1OfPnt2d(1, count)
            parameters = TColStd_HArray1OfReal(1, count)
            for i, (t, u, v) in enumerate(samples, 1):
                points.SetValue(i, gp_Pnt2d(u, v))
                parameters.SetValue(i, t)
            interpolation = Geom2dAPI_Interpolate(points, parameters, False, 1e-12)
            interpolation.Perform()
            if not interpolation.IsDone():
                continue
            pcurve = interpolation.Curve()
        try:
            distance = deviation(curve, pcurve, surface, first, last)
        except CadQueryConversionError:
            continue
        if distance <= limit:
            return pcurve, samples, distance, 'linear' if linear else f'interpolated {count}'
        if linear:
            break
    raise _Refusal('exact-inverse UV curve exceeds the edge tolerance')


def _free_parameter(intervals):
    """The middle of the largest gap of [0, 2 pi) left by ``intervals`` (any real bounds), or None."""
    two_pi = 2 * math.pi
    pieces = []
    for low, high in intervals:
        if high - low >= two_pi:
            return None
        start = low % two_pi
        end = start + (high - low)
        if end > two_pi:
            pieces.extend(((start, two_pi), (0., end - two_pi)))
        else:
            pieces.append((start, end))
    if not pieces:
        return None
    pieces.sort()
    merged = [list(pieces[0])]
    for low, high in pieces[1:]:
        if low <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], high)
        else:
            merged.append([low, high])
    gaps = [(merged[i + 1][0] - merged[i][1], merged[i][1]) for i in range(len(merged) - 1)]
    gaps.append((merged[0][0] + two_pi - merged[-1][1], merged[-1][1]))
    width, start = max(gaps)
    if width <= 0:
        return None
    return (start + width / 2) % two_pi


def _crossing_parameter(loops, holes, chart, clearance, inside=()):
    """The seam parameter of a band whose holes leave no generator free, or None.

    The seam may run through holes, but keeps the clearance from every source vertex and from both turning points
    in u of every hole, so that it passes from one side of a hole to the other. Of the gaps left the widest is taken.
    The spans ``inside`` are forbidden as a whole.
    """
    forbidden = list(inside)
    for loop in loops:
        for u, v in loop['vertices']:
            half = clearance / chart.radius(v)
            forbidden.append((u - half, u + half))
    for hole in holes:
        half = clearance / min(chart.radius(v) for _, v in hole['samples'])
        forbidden.extend((u - half, u + half) for u in hole['span'])
    return _free_parameter(forbidden)


def _source_loop_area(sources, surface, natural):
    """The area the source loops enclose on the support, from their 3D curves alone.

    With r(v) the radius at v, the area is the integral of r dv du over the face, by Green's theorem the integral of
    -(F(v) - F(v0)) du over its boundary, F' = r. The loops wind as often forward as back, so v0 is free; a point of
    the boundary keeps the terms small. du comes from the tangent, so no angle is unwrapped and no curve is sampled
    into a polygon. Positive for loops that run counterclockwise in the chart round the band (``natural``).
    """
    from OCP.GeomAbs import GeomAbs_CN
    from OCP.GeomAdaptor import GeomAdaptor_Curve
    from OCP.TColStd import TColStd_Array1OfReal
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.gp import gp_Pnt, gp_Vec
    chart = _Chart(surface)
    _, origin = chart.inverse(sources[0]['curve'].Value(sources[0]['first']))
    point, tangent = gp_Pnt(), gp_Vec()

    def panel(curve, low, high):
        """The integral over one panel, and that of its absolute value."""
        total = size = 0.
        middle, half = (low + high) / 2, (high - low) / 2
        for node, weight in _GAUSS:
            curve.D1(middle + half * node, point, tangent)
            d = (point.X() - chart.origin[0], point.Y() - chart.origin[1], point.Z() - chart.origin[2])
            along = (tangent.X(), tangent.Y(), tangent.Z())
            x, y, z = (_dot(d, axis) for axis in chart.axes)
            dx, dy = (_dot(along, axis) for axis in chart.axes[:2])
            v = z / chart.cos
            value = weight * half * (v - origin) * chart.radius((v + origin) / 2) * (x * dy - y * dx) / (x * x + y * y)
            total += value
            size += abs(value)
        return total, size

    spans = []
    for source in sources:
        adaptor = GeomAdaptor_Curve(source['curve'], source['first'], source['last'])
        knots = TColStd_Array1OfReal(1, adaptor.NbIntervals(GeomAbs_CN) + 1)
        adaptor.Intervals(knots, GeomAbs_CN)
        sense = 1. if (source['orientation'] == TopAbs_REVERSED) == natural else -1.
        spans.extend((sense, source['curve'], knots.Value(i), knots.Value(i + 1)) for i in range(1, knots.Length()))
    previous = None
    for halvings in range(10):
        parts = 2 ** halvings
        panels = [(sense, *panel(curve, low + (high - low) * i / parts, low + (high - low) * (i + 1) / parts))
                  for sense, curve, low, high in spans for i in range(parts)]
        area = math.fsum(sense * total for sense, total, _ in panels)
        if previous is not None and abs(area - previous) <= 1e-10 * math.fsum(size for _, _, size in panels):
            return area
        previous = area
    raise ValueError('the area of the source loops does not converge')


def _line_span(line, chart, clearance):
    """The span of u that an edge inside the face covers, with the clearance on both sides."""
    from OCP.BRep import BRep_Tool
    curve, (first, last) = BRep_Tool.Curve_s(line, 0., 0.), BRep_Tool.Range_s(line)
    us, half = [], 0.
    for step in range(_LINE_SAMPLES + 1):
        u, v = chart.inverse(curve.Value(first + (last - first) * step / _LINE_SAMPLES))
        us.append(u + round(((us[-1] if us else u) - u) / (2 * math.pi)) * 2 * math.pi)
        half = max(half, clearance / chart.radius(v))
    return min(us) - half, max(us) + half


def _compose_periodic_seam(converter, wires, geometry, lines=(), closed_parts=False):
    """The seamed face of ``wires`` and its record.

    ``closed_parts``: the wires are closed parts of the source loops, which passed ``_check_boundary_contacts``.
    """
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.BRepTools import BRepTools_WireExplorer
    from OCP.Geom import Geom_RectangularTrimmedSurface
    from OCP.Precision import Precision
    from OCP.ShapeBuild import ShapeBuild_ReShape
    from OCP.ShapeExtend import ShapeExtend_CompositeSurface
    from OCP.ShapeFix import ShapeFix_ComposeShell
    from OCP.TColGeom import TColGeom_HArray2OfSurface
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED, TopAbs_VERTEX
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS, TopoDS_Face
    from OCP.gp import gp_Vec2d
    from ._touching_wires import separated_face, wires_cross_nowhere

    two_pi = 2 * math.pi
    surface = geometry.surface
    tolerance = converter.tolerance
    chart = _Chart(surface)
    location = TopLoc_Location()
    builder = BRep_Builder()

    def explore(shape, kind):
        found = []
        explorer = TopExp_Explorer(shape, kind)
        while explorer.More():
            found.append(explorer.Current())
            explorer.Next()
        return found

    loops, sources, vertex_tolerances, uv_kinds = [], [], [], []
    for wire in wires:
        uses = []
        explorer = BRepTools_WireExplorer(wire.wrapped)
        while explorer.More():
            uses.append(TopoDS.Edge_s(explorer.Current()))
            explorer.Next()
        if not uses or len(uses) != len(explore(wire.wrapped, TopAbs_EDGE)):
            raise _Refusal('a boundary wire is not one connected chain')
        loop = dict(uses=[], vertices=[], samples=[])
        previous = None
        for edge in uses:
            if BRep_Tool.Degenerated_s(edge):
                raise _Refusal('degenerated boundary edge')
            curve = BRep_Tool.Curve_s(edge, 0., 0.)
            if curve is None:
                raise _Refusal('boundary edge without a 3D curve')
            first, last = BRep_Tool.Range_s(edge)
            limit = max(tolerance, BRep_Tool.Tolerance_s(edge))
            pcurve, samples, distance, kind = _uv_curve(curve, first, last, chart, surface, limit)
            uv_kinds.append(kind)
            traversal = samples[::-1] if edge.Orientation() == TopAbs_REVERSED else samples
            shift = 0.
            if previous is not None:
                shift = round((previous[0][0] - traversal[0][1]) / two_pi) * two_pi
                gap = surface.Value(*previous[0]).Distance(surface.Value(traversal[0][1] + shift, traversal[0][2]))
                if gap > previous[1] + limit + tolerance:
                    raise _Refusal('boundary UV chain is not continuous')
            pcurve.Translate(gp_Vec2d(shift, 0.))
            points = [(u + shift, v) for _, u, v in traversal]
            loop['uses'].append(dict(edge=edge, pcurve=pcurve, first=first, last=last, limit=limit))
            loop['vertices'].append(points[0])
            loop['samples'].extend(points)
            sources.append(dict(edge=edge, curve=curve, first=first, last=last, limit=limit,
                                orientation=edge.Orientation(), distance=distance))
            previous = (points[-1], limit)
        start, end = loop['vertices'][0], previous[0]
        closing = surface.Value(*start).Distance(surface.Value(*end))
        turns = round((end[0] - start[0]) / two_pi)
        if (closing > previous[1] + loop['uses'][0]['limit'] + tolerance or turns not in (-1, 0, 1)
                or abs(end[0] - start[0] - turns * two_pi) > math.pi / 2):
            raise _Refusal('a boundary loop does not close in the chart')
        loop['winding'] = turns
        us = [u for u, _ in loop['samples']]
        vs = [v for _, v in loop['samples']]
        loop['span'] = (min(us), max(us))
        loop['mean_v'] = sum(vs) / len(vs)
        polygon = loop['samples']
        loop['area'] = sum(polygon[i - 1][0] * polygon[i][1] - polygon[i][0] * polygon[i - 1][1]
                           for i in range(len(polygon))) / 2
        loops.append(loop)
        vertex_tolerances.extend(BRep_Tool.Tolerance_s(TopoDS.Vertex_s(v))
                                 for v in explore(wire.wrapped, TopAbs_VERTEX))

    rims = [loop for loop in loops if loop['winding']]
    holes = [loop for loop in loops if not loop['winding']]
    if len(rims) != 2:
        raise _Refusal(f'{len(rims)} loops wind around the axis; a band needs two')
    if rims[0]['winding'] == rims[1]['winding']:
        raise _Refusal('both rim windings have the same sense (winding mismatch)')
    lower = min(rims, key=lambda loop: loop['mean_v'])
    natural = lower['winding'] > 0  # OCCT's chart orientation: the lower rim runs in +u
    for hole in holes:
        if hole['area'] == 0 or (hole['area'] > 0) == natural:
            raise _Refusal('a hole is oriented against the band sense')

    widest = max([tolerance, *vertex_tolerances, *(s['limit'] for s in sources)])
    clearance = _SEAM_CLEARANCE_FACTOR * widest
    forbidden = []
    for loop in loops:
        for u, v in loop['vertices']:
            half = clearance / chart.radius(v)
            forbidden.append((u - half, u + half))
    for hole in holes:
        half = clearance / min(chart.radius(v) for _, v in hole['samples'])
        forbidden.append((hole['span'][0] - half, hole['span'][1] + half))
    inside = [_line_span(line, chart, clearance) for line in lines]
    theta = _free_parameter(forbidden + inside)
    crossing = theta is None and bool(holes)
    if crossing:
        theta = _crossing_parameter(loops, holes, chart, clearance, inside)
    if theta is None:
        raise _Refusal('no seam parameter clear of every source vertex' + (', hole and contact line' if lines else ' and hole'))
    if crossing and not closed_parts:
        _check_boundary_contacts(converter, wires)

    crossed = 0
    for loop in loops:
        anchor = loop['span'][0] if not loop['winding'] else loop['vertices'][0][0]
        shift = theta + (anchor - theta) % two_pi - anchor
        if not loop['winding'] and loop['span'][1] + shift >= theta + two_pi:
            if not crossing:
                raise _Refusal('a hole crosses the seam parameter')
            turns = [math.floor((u + shift - theta) / two_pi) for u, _ in loop['samples']]
            if sum(abs(turns[i] - turns[i - 1]) for i in range(len(turns))) != 2:
                raise _Refusal('a hole meets the seam parameter more than twice')
            crossed += 1
        for use in loop['uses']:
            use['pcurve'].Translate(gp_Vec2d(shift, 0.))
            edge = use['edge']
            builder.UpdateEdge(edge, use['pcurve'], surface, location, BRep_Tool.Tolerance_s(edge))
            builder.Range(edge, surface, location, use['first'], use['last'])
            builder.SameRange(edge, True)
            builder.SameParameter(edge, True)

    vs = [v for loop in loops for _, v in loop['samples']]
    low, high = min(vs), max(vs)
    margin = .01 * (high - low) + 10 * widest
    if chart.sin:
        apex = -chart.reference / chart.sin
        margin = min(margin, (low - apex) / 2 if apex < low else (apex - high) / 2)
    face = TopoDS_Face()
    builder.MakeFace(face, surface, location, tolerance)
    for wire in wires:
        builder.Add(face, wire.wrapped if natural else wire.wrapped.Reversed())
    grid = TColGeom_HArray2OfSurface(1, 1, 1, 1)
    grid.SetValue(1, 1, Geom_RectangularTrimmedSurface(surface, theta, theta + two_pi, low - margin, high + margin))
    compose = ShapeFix_ComposeShell()
    compose.Init(ShapeExtend_CompositeSurface(grid), location, face, Precision.Confusion_s())
    try:
        compose.ClosedMode = True
    except Exception as error:  # OCP binding without a settable flag
        raise _Refusal(f'ComposeShell closed mode unavailable: {type(error).__name__}') from error
    if compose.ClosedMode is not True:
        raise _Refusal('ComposeShell closed mode unavailable')
    compose.SetContext(ShapeBuild_ReShape())
    compose.SetMaxTolerance(widest)
    compose.Perform()
    faces = explore(compose.Result(), TopAbs_FACE)
    if len(faces) != 1:
        raise _Refusal(f'the seam composition gave {len(faces)} faces')
    # The face keeps the chart's own sense, as BRepLib_MakeFace's inside check leaves an unseamed face: the
    # caller applies the face sense (``_cone_face``: face.reversed against the sign of cos).
    result = converter.cq.Face(TopoDS.Face_s(faces[0]))
    try:
        _settle_seam(converter, result, surface, theta, 1 + crossed)
        if closed_parts:
            # The contact check of the source loops leaves a crossing within one loop to the validity check, and that
            # one does not see it between two wires.
            if not wires_cross_nowhere(result.wrapped):
                raise ValueError('the closed parts of a loop cross each other')
            # ComposeShell joins loops that share a vertex again.
            separated = separated_face(converter, result)
            result = result if separated is None else separated[0]
        proof = _check_periodic_seam(converter, result, surface, sources, natural, len(holes), clearance,
                                     widest, [v for wire in wires for v in wire.Vertices()], crossed=crossed)
        if crossing or closed_parts:
            # A check that uses neither the UV curves nor their samples. A wrong count of the crossings shows in the
            # faces, seam pieces and wires above, not in the area.
            expected = _source_loop_area(sources, surface, natural)
            if not abs(proof['area_mm2'] - expected) <= _LOOP_AREA_TOLERANCE * expected:
                raise ValueError(f"the area {proof['area_mm2']!r} is not that of the source loops {expected!r}")
            proof.update(source_loop_area_mm2=expected)
        if crossing:
            proof.update(holes_on_the_seam=crossed)
    except ValueError as error:
        raise _Refusal(f'seam verification: {error}') from error
    proof.update(surface='cone' if chart.cone else 'cylinder', holes=len(holes), seam_parameter=theta,
                 seam_clearance_mm=clearance, loops_reversed_to_chart_sense=not natural,
                 uv_curves=sorted(set(uv_kinds)))
    return result, proof


def _seam_pairs(uses):
    """The uses of the seam edges, grouped by edge."""
    pairs = []
    for use in uses:
        pair = next((pair for pair in pairs if pair[0].IsSame(use)), None)
        if pair is None:
            pairs.append([use])
        else:
            pair.append(use)
    return pairs


def _settle_seam(converter, result, surface, theta, pieces_expected=1):
    """Give the generated seam its exact 3D iso-line and the source precision, and align split trim clocks.

    ComposeShell builds the seam's 3D curve by approximation at OCCT's default 1e-5, computes the split
    parameters of a piece separately in 3D and 2D and leaves the pieces' same-range flag unset. The seam's two
    UV uses must be the iso-line u = theta; its 3D curve becomes that exact surface line (same parameter as the
    UV line) and its tolerance the source precision. A piece whose 3D clock restarted one period away takes
    the equivalent values of its UV clock, a piece whose UV range differs from its 3D range by rounding only
    takes the 3D range, and a piece with one range is flagged same-range and same-parameter. Every value is
    then checked independently by ``_check_periodic_seam`` and BRepCheck.
    """
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    builder = BRep_Builder()
    face = result.wrapped
    seams, pieces = [], []
    explorer = TopExp_Explorer(face, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        (seams if BRep_Tool.IsClosed_s(edge, face) else pieces).append(edge)
        explorer.Next()
    for edge in pieces:
        first, last = BRep_Tool.Range_s(edge)
        low, high = BRep_Tool.Range_s(edge, face)
        epsilon = max(1e-12, 64 * math.ulp(max(1., abs(first), abs(last), abs(low), abs(high))))
        curve = BRep_Tool.Curve_s(edge, 0., 0.)
        if curve is not None and curve.IsPeriodic():
            # A split periodic 3D curve may restart its clock one period away from the UV clock; the UV
            # curve keeps the source edge's parameters, so the 3D range takes the same (equivalent) values.
            turns = round((low - first) / curve.Period())
            shift = turns * curve.Period()
            if turns and all(abs(a - b - shift) <= max(epsilon, 1e-9 * max(1., abs(a)))
                             for a, b in ((low, first), (high, last))):
                first, last = first + shift, last + shift
                builder.Range(edge, first, last, True)
        if (low, high) != (first, last) and curve is not None and all(
                abs(a - b) <= max(epsilon, 1e-9 * max(1., abs(a)))
                and curve.Value(a).Distance(curve.Value(b)) <= 1e-3 * converter.tolerance
                for a, b in ((low, first), (high, last))):
            # The split computed the UV and 3D clocks of the same point separately (rounding only, the 3D
            # points within 1e-3 of the source precision): the UV curve takes the 3D clock.
            builder.Range(edge, face, first, last)
        if BRep_Tool.Range_s(edge, face) == (first, last):
            # One clock again: the flags say so, and the deviation is checked afterwards (here and by BRepCheck).
            if not BRep_Tool.SameRange_s(edge):
                builder.SameRange(edge, True)
            if not BRep_Tool.SameParameter_s(edge):
                builder.SameParameter(edge, True)
    pairs = _seam_pairs(seams)
    if len(pairs) != pieces_expected or any(len(pair) != 2 for pair in pairs):
        return
    for pair in pairs:
        _settle_seam_piece(converter, face, surface, theta, pair)


def _settle_seam_piece(converter, face, surface, theta, seams):
    """One seam edge, given by its two uses."""
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.Geom import Geom_Line
    from OCP.Geom2d import Geom2d_Line
    from OCP.ShapeFix import ShapeFix_ShapeTolerance
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopLoc import TopLoc_Location
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Vec

    builder = BRep_Builder()
    seam = seams[0]
    first, last = BRep_Tool.Range_s(seam, face)
    lines = [BRep_Tool.CurveOnSurface_s(use, face, 0., 0.) for use in seams]
    if not all(isinstance(line, Geom2d_Line) for line in lines):
        raise ValueError('the generated seam is not an iso-line of the support')
    for line in lines:
        origin, direction = line.Location(), line.Direction()
        if (abs(direction.X()) > 1e-12 or abs(abs(direction.Y()) - 1) > 1e-12
                or abs((origin.X() - theta + math.pi) % (2 * math.pi) - math.pi) > 1e-9):
            raise ValueError('the generated seam is not the iso-line of the seam parameter')
    line = lines[0]
    origin, sense = line.Location(), line.Direction().Y()
    start = surface.Value(origin.X(), origin.Y())
    along = surface.Value(origin.X(), origin.Y() + sense)
    axis = gp_Ax1(gp_Pnt(start.X(), start.Y(), start.Z()),
                  gp_Dir(gp_Vec(start, along)))
    builder.UpdateEdge(seam, Geom_Line(axis), TopLoc_Location(), converter.tolerance)
    builder.Range(seam, first, last, True)
    ShapeFix_ShapeTolerance().SetTolerance(seam, converter.tolerance, TopAbs_EDGE)


def _check_periodic_seam(converter, result, surface, sources, natural, holes, clearance, widest, source_vertices,
                         crossed=0):
    """Verify the seamed face against its sources. ``crossed`` of the ``holes`` lie on the seam: each adds one piece
    to the seam and is part of the outer wire."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepLib import BRepLib
    from OCP.GProp import GProp_GProps
    from OCP.Geom import Geom_ConicalSurface, Geom_RectangularTrimmedSurface
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_WIRE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from ._supported_curves import deviation

    tolerance = converter.tolerance
    support = BRep_Tool.Surface_s(result.wrapped)
    if isinstance(support, Geom_RectangularTrimmedSurface):
        support = support.BasisSurface()

    def frame(s):
        p = s.Position()
        shape = (s.SemiAngle(), s.RefRadius()) if isinstance(s, Geom_ConicalSurface) else (s.Radius(),)
        return (type(s).__name__, shape) + tuple((d.X(), d.Y(), d.Z()) for d in (
            p.Location(), p.XDirection(), p.YDirection(), p.Direction()))
    if frame(support) != frame(surface):
        raise ValueError('support was changed')
    spans = [[] for _ in sources]
    seams = []
    maximum = 0.
    explorer = TopExp_Explorer(result.wrapped, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge_s(explorer.Current())
        explorer.Next()
        if BRep_Tool.IsClosed_s(edge, result.wrapped):
            seams.append(edge)
            continue
        curve = BRep_Tool.Curve_s(edge, 0., 0.)
        # Every physical use keeps its source orientation, or all of them are turned (a reversed-sense source
        # in the chart's own sense); a mixture never matches.
        matches = [i for i, s in enumerate(sources)
                   if curve == s['curve'] and (edge.Orientation() == s['orientation']) == natural]
        if len(matches) != 1:
            raise ValueError('changed, ambiguous or reversed physical boundary')
        source = sources[matches[0]]
        first, last = BRep_Tool.Range_s(edge)
        spans[matches[0]].append((first, last))
        pc = BRep_Tool.CurveOnSurface_s(edge, result.wrapped, 0., 0.)
        if pc is None or BRep_Tool.Range_s(edge, result.wrapped) != (first, last):
            raise ValueError(f'missing UV curve or inconsistent trim clock ({pc is None}, '
                             f'{BRep_Tool.Range_s(edge, result.wrapped)} != {(first, last)})')
        distance = deviation(curve, pc, surface, first, last)
        if not math.isfinite(distance) or distance > source['limit']:
            raise ValueError('UV curve exceeds the source edge tolerance')
        maximum = max(maximum, distance)
        if BRep_Tool.Tolerance_s(edge) > math.nextafter(source['limit'], math.inf):
            raise ValueError('edge tolerance was enlarged')
    pairs = _seam_pairs(seams)
    if len(pairs) != 1 + crossed or any(
            len(pair) != 2 or pair[0].Orientation() == pair[1].Orientation() for pair in pairs):
        raise ValueError('expected one chart seam with two opposite uses' if not crossed else
                         f'expected a chart seam of {1 + crossed} pieces with two opposite uses each')
    for pair in pairs:
        seam = pair[0]
        if BRep_Tool.Curve_s(seam, 0., 0.) is None:
            BRepLib.BuildCurve3d_s(seam, tolerance)
        seam_curve = BRep_Tool.Curve_s(seam, 0., 0.)
        first, last = BRep_Tool.Range_s(seam)
        for use in pair:
            pc = BRep_Tool.CurveOnSurface_s(use, result.wrapped, 0., 0.)
            if seam_curve is None or pc is None or BRep_Tool.Range_s(use, result.wrapped) != (first, last):
                raise ValueError('seam without a 3D curve, a UV curve or a consistent trim clock')
            distance = deviation(seam_curve, pc, surface, first, last)
            if not math.isfinite(distance) or distance > tolerance:
                raise ValueError('seam UV curve exceeds source precision')
            maximum = max(maximum, distance)
        if BRep_Tool.Tolerance_s(seam) > math.nextafter(tolerance, math.inf):
            raise ValueError(f'seam tolerance {BRep_Tool.Tolerance_s(seam)!r} exceeds source precision '
                             f'(curve {seam_curve.DynamicType().Name()}, max deviation {maximum!r})')
    wires = TopExp_Explorer(result.wrapped, TopAbs_WIRE)
    count = 0
    while wires.More():
        count += 1
        wires.Next()
    if count != 1 + holes - crossed:
        raise ValueError(f'{count} wires for two rims and {holes - crossed} holes: a hole was merged or split')
    for source, intervals in zip(sources, spans):
        _check_complete_trim(source['curve'], source['first'], source['last'], intervals)
    vertices = result.Vertices()
    nearest = math.inf
    for vertex in source_vertices:
        if not any(math.dist(vertex.toTuple(), other.toTuple()) <= tolerance for other in vertices):
            raise ValueError('source vertex was removed or moved')
        for seam, _ in pairs:
            distance = BRepExtrema_DistShapeShape(vertex.wrapped, seam)
            if not distance.IsDone() or distance.Value() < clearance:
                raise ValueError('the seam is not clear of a source vertex')
            nearest = min(nearest, distance.Value())
    if any(BRep_Tool.Tolerance_s(v.wrapped) > math.nextafter(widest, math.inf) for v in vertices):
        raise ValueError('vertex tolerance was enlarged')
    # Adaptive integration: the fixed-order area of a face bounded by many-span spline UV curves can be far off.
    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(result.wrapped, properties, 1e-9)
    area = properties.Mass()
    valid = result.isValid()
    if not valid or not math.isfinite(area) or area <= 0:
        raise ValueError(f'the seamed face is not a valid bounded face (valid {valid}, area {area!r}; '
                         f'{_check_statuses(result)})')
    return dict(source_edges=len(sources), physical_edges=sum(map(len, spans)), seam_edges=len(pairs),
                max_deviation_mm=maximum, tolerance_mm=tolerance, min_vertex_seam_distance_mm=nearest,
                area_mm2=area, source_limits_mm=[source['limit'] for source in sources])


def _check_statuses(result):
    """BRepCheck statuses other than NoError of a face and its sub-shapes (for the refusal reason)."""
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX, TopAbs_WIRE
    from OCP.TopExp import TopExp_Explorer
    analyzer = BRepCheck_Analyzer(result.wrapped)
    found = []
    for kind, label in ((None, 'face'), (TopAbs_WIRE, 'wire'), (TopAbs_EDGE, 'edge'), (TopAbs_VERTEX, 'vertex')):
        shapes = [result.wrapped]
        if kind is not None:
            shapes = []
            explorer = TopExp_Explorer(result.wrapped, kind)
            while explorer.More():
                shapes.append(explorer.Current())
                explorer.Next()
        for shape in shapes:
            try:
                checked = analyzer.Result(shape)
                statuses = [str(s) for s in checked.Status()]
                if kind is not None:  # the statuses of the sub-shape in its contexts (face, wire, edge)
                    checked.InitContextIterator()
                    while checked.MoreShapeInContext():
                        context = checked.ContextualShape().ShapeType()
                        statuses.extend(f'{s} in {str(context).split("_")[-1]}' for s in checked.StatusOnShape())
                        checked.NextShapeInContext()
            except Exception as error:  # a binding detail must not hide the refusal
                statuses = [f'unreadable {type(error).__name__}: {error}']
            bad = [s for s in statuses if 'NoError' not in s]
            if bad and kind == TopAbs_EDGE:
                bad = [f'{s} [{_edge_facts(result, shape)}]' for s in bad]
            found.extend(f'{label} {s}' for s in bad)
    return ', '.join(sorted(set(found))) or 'no BRepCheck status'


def _edge_facts(result, shape):
    """Curve kinds, ranges, tolerance and same-parameter deviation of one edge on the face (refusal detail)."""
    from OCP.BRep import BRep_Tool
    from OCP.TopoDS import TopoDS
    from ._supported_curves import deviation
    try:
        edge = TopoDS.Edge_s(shape)
        curve = BRep_Tool.Curve_s(edge, 0., 0.)
        pc = BRep_Tool.CurveOnSurface_s(edge, result.wrapped, 0., 0.)
        first, last = BRep_Tool.Range_s(edge)
        support = BRep_Tool.Surface_s(result.wrapped)
        distance = deviation(curve, pc, support, first, last) if curve is not None and pc is not None else None
        return (f'{curve.DynamicType().Name() if curve is not None else None}/'
                f'{pc.DynamicType().Name() if pc is not None else None} 3d {(first, last)} '
                f'2d {BRep_Tool.Range_s(edge, result.wrapped)} tol {BRep_Tool.Tolerance_s(edge)!r} '
                f'deviation {distance!r} sp {BRep_Tool.SameParameter_s(edge)} sr {BRep_Tool.SameRange_s(edge)}')
    except Exception as error:  # detail only
        return f'unreadable {type(error).__name__}: {error}'


def _check_complete_trim(curve, first, last, intervals):
    """Every piece of one source edge together covers its trim interval exactly once (periodic curves too)."""
    epsilon = max(1e-12, 64 * math.ulp(max(1., abs(first), abs(last))))
    if curve.IsPeriodic():
        period = curve.Period()
        normalized = []
        for start, end in intervals:
            length = end - start
            if length <= 0 or length > period + epsilon:
                raise ValueError('invalid periodic trim length')
            start = first + (start - first) % period
            if first + period - start <= epsilon:
                start = first
            end = start + length
            if end > first + period + epsilon:
                normalized.extend(((start, first + period), (first, end - period)))
            else:
                normalized.append((start, min(end, first + period)))
        intervals = normalized
    cursor = first
    for start, end in sorted(intervals):
        if abs(start - cursor) > epsilon or end <= start:
            raise ValueError('source trim was omitted, overlapped or extended')
        cursor = end
    if not intervals or abs(cursor - last) > epsilon:
        raise ValueError('incomplete source trim coverage')
