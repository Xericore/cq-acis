"""Sphere faces whose boundary winds around the chart's pole, rebuilt on a qualified chart of the same sphere.

OCCT's spherical surface has its poles on the frame's main axis and its seam on the half meridian through the frame's
X direction. A face around the source pole is crossed by that seam; trimmed by its loop alone it has no seam edge and
is usually invalid (BRepCheck: unorientable). Only the parametrisation is changed here; the sphere and every boundary
curve stay the source's.

Which side of the boundary is the face follows from the source loop: it runs counter-clockwise about the face normal
around the face. With m the mean direction of the boundary there are three kinds of chart. Where the boundary lies
within MAX_BOUNDARY_ANGLE_DEG of m, the chart follows from m:

* ``cap``: the face holds m. Pole axis perpendicular to m, seam through -m: both poles and the seam lie at least
  90 - 80 = 10 degrees off the boundary, outside the face, which becomes a plain trimmed patch.
* ``cap_complement``: the face holds -m (it is larger than a hemisphere, so no chart keeps both poles and the seam off
  it). Pole axis through m: one pole lies in the removed cap, at least 10 degrees off the boundary; the face carries
  the opposite pole and a seam through the loop's first vertex, which ``ShapeFix_Face.FixMissingSeam`` adds to the
  face built from the source loop.

A wider boundary promises no such distance, but a chart that keeps it can exist: a quarter sphere between two half
circles reaches 90 degrees from m, and 45 degrees are free on the other side. There the distance is measured:

* ``patch``: the boundary runs once around m, so it parts m from -m and the face holds one of them, its middle. The seam
  runs through the point opposite to the middle; the pole axis is turned about it to where poles and seam are farthest
  from the boundary, which must be at least the same 10 degrees along the whole curves. The seam is one connected arc
  that does not meet the boundary and starts outside the face, so it lies outside as a whole. The size of the face says
  nothing about its side here. The rebuilt face must have the area that the source loop encloses and lie to the left of
  every source edge. A face that has to carry a pole stays refused.

Fallback only: ``CadQueryConverter._face`` calls this for a sphere face that every existing path left invalid.
"""
import math

from .model import Vec3

MAX_BOUNDARY_ANGLE_DEG = 80.0
_SAMPLES_PER_EDGE = 32
MIN_CLEARANCE_DEG = 90.0 - MAX_BOUNDARY_ANGLE_DEG  # what the limit leaves between the boundary and poles and seam
_PIECES_PER_EDGE = 128  # for a measured chart; a half circle gives pieces of 1.4 degrees
# Pole axes tried over half a turn, 5 degrees apart: the clearance is at most 2.5 degrees below that of the best axis. No
# direct choice was as good. The narrow direction of the boundary is right between two half circles, but a boundary like
# the seam of a tennis ball is as wide one way as the other, and only one of the two leaves room for the seam.
_AXES = 36
_SIDE_STEP = 1e-3  # radians from an edge to the points that must lie inside and outside the face


class _Refused(Exception):
    """A qualification that does not hold; its text is the recorded reason."""


def _angle(p, q):
    return math.atan2(p.cross(q).magnitude, p.dot(q))


def _pieces(spans, center, parts):
    """The boundary cut into ``parts`` pieces per edge, in loop order: ``(point, tangent * weight)`` at the Gauss nodes.

    ``spans`` are ``(curve, begin, end)`` with the parameters in the direction of the loop. Points are seen from the
    centre, and the weighted tangents sum up to the step along the piece.
    """
    from OCP.gp import gp_Pnt, gp_Vec
    from ._analytic_seams import _GAUSS
    point, tangent = gp_Pnt(), gp_Vec()
    for curve, begin, end in spans:
        half = (end - begin) / parts / 2
        for i in range(parts):
            nodes = []
            for node, weight in _GAUSS:
                curve.D1(begin + half * (2 * i + 1 + node), point, tangent)
                nodes.append((Vec3(point.X(), point.Y(), point.Z()) - center,
                              Vec3(tangent.X(), tangent.Y(), tangent.Z()) * (weight * half)))
            yield nodes


def _measured_boundary(spans, center):
    """``(points, lengths)``: the unit vectors where the pieces of the boundary start, and the angle each piece runs."""
    points = []
    for curve, begin, end in spans:
        for i in range(_PIECES_PER_EDGE):
            p = curve.Value(begin + (end - begin) * i / _PIECES_PER_EDGE)
            points.append((Vec3(p.X(), p.Y(), p.Z()) - center).normalized())
    lengths = [math.fsum(p.cross(d).magnitude / p.dot(p) for p, d in nodes)
               for nodes in _pieces(spans, center, _PIECES_PER_EDGE)]
    return points, lengths


def _turns(points, lengths, m):
    """How often the closed boundary runs counter-clockwise around the axis m. Once either way parts m from -m."""
    total = 0.
    for p, q, length in zip(points, points[1:] + points[:1], lengths):
        # A piece that is shorter than its distance to the axis runs less than a quarter turn around it, so its two ends
        # tell its share.
        if not length < min(_angle(p, m), _angle(p, -m)):
            raise _Refused("the boundary runs through its mean direction or the point opposite to it")
        a, b = p - m * p.dot(m), q - m * q.dot(m)
        total += math.atan2(a.cross(b).dot(m), a.dot(b))
    return round(total / (2 * math.pi))


def _clearance(points, lengths, axis, middle):
    """A lower bound of the angle between the boundary and the seam from pole to pole through ``-middle``.

    The angle to the seam changes by no more than the way along the curve. On a piece of length s between points at the
    angles a and b it is therefore nowhere below (a + b - s) / 2, as far as the integral behind s sees the whole curve.
    """
    normal = axis.cross(middle)

    def off_seam(p):
        if p.dot(middle) <= 0:  # nearest to the seam's great circle on the seam's own half
            return math.asin(min(1., abs(p.dot(normal))))
        return min(_angle(p, axis), _angle(p, -axis))

    angles = [off_seam(p) for p in points]
    return min((a + b - s) / 2 for a, b, s in zip(angles, angles[1:] + angles[:1], lengths))


def _measured_chart(points, lengths, middle):
    """``(pole axis, clearance in degrees)`` for a face that holds ``middle`` and not the point opposite to it."""
    start = middle.cross(min((Vec3(1., 0., 0.), Vec3(0., 1., 0.), Vec3(0., 0., 1.)),
                             key=lambda axis: abs(axis.dot(middle)))).normalized()
    other = middle.cross(start)
    axes = [start * math.cos(math.pi * k / _AXES) + other * math.sin(math.pi * k / _AXES) for k in range(_AXES)]
    clearance, axis = max(((_clearance(points, lengths, axis, middle), axis) for axis in axes),
                          key=lambda found: found[0])
    clearance = math.degrees(clearance)
    if not clearance >= MIN_CLEARANCE_DEG:
        raise _Refused(f"no chart keeps both poles and the seam outside the face and {MIN_CLEARANCE_DEG:g} degrees off "
                       f"the boundary (best {max(0., clearance):.3g})")
    return axis, clearance


def _enclosed_area(spans, center, m, radius):
    """The area to the left of the boundary seen from outside, from the 3D source curves alone.

    The solid angle is the integral of (1 - cos(angle from m)) over the turn around m, written so that only -m is
    singular. A boundary that comes too close to -m does not converge.
    """
    previous = None
    for halvings in range(3, 12):
        total = math.fsum(p.cross(d).dot(m) / (p.magnitude * (p.magnitude + p.dot(m)))
                          for nodes in _pieces(spans, center, 2 ** halvings) for p, d in nodes)
        if previous is not None and abs(total - previous) <= 1e-10:
            return (total if total > 0 else total + 4 * math.pi) * radius ** 2
        previous = total
    raise _Refused("the area of the source loop does not converge")


def _check_patch(result, spans, center, radius, inward, expected, allowed):
    """Raise unless the face has the area ``expected`` and lies to the left of every source edge seen from its normal.

    ``inward`` says that the source normal points to the centre. Both sides of a boundary can have the same area, so
    the area alone does not tell them apart. The points beside the edges come from the 3D source curves and the source
    normal only, not from the choice of the chart.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepGProp import BRepGProp_Face
    from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
    from OCP.TopAbs import TopAbs_IN, TopAbs_OUT
    from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec
    from ._touching_wires import _area
    area = _area(result.wrapped)
    if not abs(area - expected) <= allowed:
        raise _Refused(f"the area {area:.12g} mm2 is not that of the source loop {expected:.12g} mm2")
    # Not BRepClass_FaceClassifier: it can take a point of a sphere for the one opposite to it.
    classifier, surface = BRepTopAdaptor_FClass2d(result.wrapped, 1e-9), BRep_Tool.Surface_s(result.wrapped)
    for curve, begin, end in spans:
        point, tangent = gp_Pnt(), gp_Vec()
        curve.D1((begin + end) / 2, point, tangent)
        outward = (Vec3(point.X(), point.Y(), point.Z()) - center).normalized()
        left = outward.cross(Vec3(tangent.X(), tangent.Y(), tangent.Z())).normalized()
        if (end < begin) != inward:
            left = -left
        for side, state in ((left, TopAbs_IN), (-left, TopAbs_OUT)):
            p = center + (outward * math.cos(_SIDE_STEP) + side * math.sin(_SIDE_STEP)) * radius
            at = GeomAPI_ProjectPointOnSurf(gp_Pnt(p.x, p.y, p.z), surface).LowerDistanceParameters()
            if classifier.Perform(gp_Pnt2d(*at)) != state:
                raise _Refused("the rebuilt face does not lie to the left of its source edges")
            if state == TopAbs_IN:
                BRepGProp_Face(result.wrapped).Normal(*at, point, tangent)
                if not outward.dot(Vec3(tangent.X(), tangent.Y(), tangent.Z())) * (-1. if inward else 1.) > 0:
                    raise _Refused("the rebuilt face looks to the other side")
    return area


def sphere_face_on_qualified_chart(converter, face, surface, loops, placement, failed):
    """The face rebuilt on a qualified chart, or ``failed`` with the reason in ``converter.sphere_chart_refusals``.

    Qualifies one loop without inline curves under an unmirrored placement. The rebuilt face must be one valid face with
    one wire whose non-seam, non-degenerated edges are exactly as many as the source edges and lie on the unchanged
    source curves. A cap or a patch must be a plain patch (no pole, no seam). A cap must hold the point at m and cover
    less than a hemisphere; a cap complement must carry exactly one degenerated pole edge and one seam and cover more
    than a hemisphere; for a patch see ``_check_patch``. The boundary edges are rebuilt from the unchanged source curves
    and get their UV curves on the new chart under the converter's usual 2D/3D check, whose records are appended again.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepClass import BRepClass_FaceClassifier
    from OCP.Geom import Geom_SphericalSurface
    from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
    from OCP.ShapeFix import ShapeFix_Face
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_IN, TopAbs_REVERSED
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt
    from .cadquery import CadQueryConversionError, _SphereGeometry
    from ._touching_wires import AREA_EPS

    def refuse(reason):
        converter.sphere_chart_refusals.append(dict(face=face.index, reason=reason))
        return failed

    def state(shape, point):
        return BRepClass_FaceClassifier(shape.wrapped, gp_Pnt(point.x, point.y, point.z), converter.tolerance).State()

    def on_source_curve(edge):
        adaptor = BRepAdaptor_Curve(edge.wrapped)
        first, last = adaptor.FirstParameter(), adaptor.LastParameter()
        for f in (0., .25, .5, .75, 1.):
            p = adaptor.Value(first + (last - first) * f)
            projections = [GeomAPI_ProjectPointOnCurve(p, c) for c in curves]
            if not any(pr.NbPoints() and pr.LowerDistance() <= converter.tolerance for pr in projections):
                return False
        return True

    def all_edges(shape):
        """Every distinct edge of the face, degenerated ones included (cadquery's Edges() leaves those out)."""
        edges = TopTools_IndexedMapOfShape()
        TopExp.MapShapes_s(shape.wrapped, TopAbs_EDGE, edges)
        return [converter.cq.Edge(TopoDS.Edge_s(edges.FindKey(i))) for i in range(1, edges.Extent() + 1)]

    try:
        if len(loops) != 1:
            return refuse("not exactly one loop")
        coedges = converter._coedges(loops[0])
        if any(converter._inline_curve(coedge) for coedge in coedges):
            return refuse("inline boundary curve")
        if placement.orientation_sign <= 0:
            return refuse("mirrored placement")
        source = converter._closed_analytic_geometry(face, surface, placement)
        center, radius = source.center, source.radius
        # The boundary in loop order: each built edge is oriented along its coedge.
        samples, curves, spans = [], [], []
        for coedge in coedges:
            edge = converter._edge(coedge, placement)
            adaptor = BRepAdaptor_Curve(edge.wrapped)
            first, last = adaptor.FirstParameter(), adaptor.LastParameter()
            curves.append(BRep_Tool.Curve_s(edge.wrapped, 0., 0.))
            fractions = [k / _SAMPLES_PER_EDGE for k in range(_SAMPLES_PER_EDGE)]
            turned = edge.wrapped.Orientation() == TopAbs_REVERSED
            if turned:
                fractions = [1. - f for f in fractions]
            spans.append((adaptor, last, first) if turned else (adaptor, first, last))
            for f in fractions:
                p = adaptor.Value(first + (last - first) * f)
                samples.append(Vec3(p.X(), p.Y(), p.Z()) - center)
        total = Vec3(0., 0., 0.)
        for p in samples:
            total = total + p.normalized()
        if not total.magnitude > 1e-9 * len(samples):
            return refuse("the boundary has no mean direction")
        m = total.normalized()
        widest = max(math.degrees(math.acos(max(-1., min(1., p.normalized().dot(m))))) for p in samples)
        sense = -1. if converter._closed_analytic_flip(face, surface) else 1.
        measured = {}
        if not widest <= MAX_BOUNDARY_ANGLE_DEG:
            kind = "patch"
            try:
                points, lengths = _measured_boundary(spans, center)
                turns = _turns(points, lengths, m)
                if abs(turns) != 1:
                    raise _Refused(f"the boundary runs {turns} times around its mean direction")
                middle = m * (turns * sense)
                axis, clearance = _measured_chart(points, lengths, middle)
                expected = _enclosed_area(spans, center, m, radius)
            except _Refused as error:
                return refuse(f"the boundary reaches {widest:.9g} degrees from its mean direction "
                              f"(limit {MAX_BOUNDARY_ANGLE_DEG:g}) and {error}")
            if sense < 0:
                expected = 4 * math.pi * radius ** 2 - expected
            x_direction = -middle
            measured = dict(clearance_deg=clearance, loop_area_mm2=expected)
        else:
            winding = sum(p.cross(q).dot(m) for p, q in zip(samples, samples[1:] + samples[:1]))
            if not math.isfinite(winding) or winding == 0:
                return refuse("the boundary does not wind around its mean direction")
            kind = "cap" if winding * sense > 0 else "cap_complement"
            if kind == "cap":
                reference = source.axis if abs(source.axis.dot(m)) < 0.9 else source.x_direction
                axis = m.cross(reference).normalized()
                x_direction = m * -1.
            else:
                # The seam runs through the loop's first vertex, so it splits no source edge.
                axis = m
                x_direction = (samples[0] - m * samples[0].dot(m)).normalized()
        y_direction = axis.cross(x_direction)
        frame = gp_Ax3(gp_Pnt(center.x, center.y, center.z), gp_Dir(axis.x, axis.y, axis.z),
                       gp_Dir(x_direction.x, x_direction.y, x_direction.z))
        geometry = _SphereGeometry(Geom_SphericalSurface(frame, radius), center, axis, x_direction, y_direction,
                                   radius, converter.tolerance)
        wire = converter._wire(loops[0], placement, geometry)
        if sense < 0:  # build on the natural (outward) side, then turn the face as the default path does
            wire = converter.cq.Wire(TopoDS.Wire_s(wire.wrapped.Reversed()))
        builder = BRepBuilderAPI_MakeFace(geometry.surface, wire.wrapped, False)
        if not builder.IsDone():
            return refuse("face construction failed")
        result = converter.cq.Face(builder.Face())
        if kind == "cap_complement":
            fixer = ShapeFix_Face(result.wrapped)
            if not fixer.FixMissingSeam():
                return refuse("no seam could be added")
            faces = converter.cq.Shape.cast(fixer.Result()).Faces()
            if len(faces) != 1:
                return refuse("the seam split the face")
            result = faces[0]
        if sense < 0:
            result = converter._reverse_face(result)
        if not result.isValid():
            return refuse("the rebuilt face is invalid")
        edges = all_edges(result)
        degenerated = [e for e in edges if BRep_Tool.Degenerated_s(e.wrapped)]
        seams = [e for e in edges if not BRep_Tool.Degenerated_s(e.wrapped)
                 and BRep_Tool.IsClosed_s(e.wrapped, result.wrapped)]
        pieces = [e for e in edges if not BRep_Tool.Degenerated_s(e.wrapped)
                  and not BRep_Tool.IsClosed_s(e.wrapped, result.wrapped)]
        if len(result.Wires()) != 1 or len(pieces) != len(coedges) or not all(on_source_curve(e) for e in pieces):
            return refuse("the rebuilt face is not one wire of exactly the source edges on their unchanged curves")
        if kind != "cap_complement" and (degenerated or seams):
            return refuse(f"the rebuilt {kind} carries a pole or seam")
        if kind == "cap_complement" and (len(degenerated) != 1 or not seams):
            return refuse(f"the rebuilt complement does not carry exactly one pole and a seam "
                          f"({len(degenerated)} degenerated, {len(seams)} seam edges)")
        area = result.Area()
        if not (math.isfinite(area) and area > 0):
            return refuse("the rebuilt face has no positive area")
        # A boundary within MAX_BOUNDARY_ANGLE_DEG < 90 of m leaves less than a hemisphere on the side holding m and
        # more on the other side: the area tells the sides of a cap apart.
        hemisphere = 2 * math.pi * radius ** 2
        if kind == "cap" and not (area < hemisphere and state(result, center + m * radius) == TopAbs_IN):
            return refuse(f"the rebuilt cap is not the side of its boundary holding the mean direction "
                          f"(area {area:.9g} mm2)")
        if kind == "cap_complement" and not area > hemisphere:
            return refuse(f"the rebuilt complement is not the side of its boundary away from the mean direction "
                          f"(area {area:.9g} mm2)")
        if kind == "patch":
            # The UV curves follow the source curves within the tolerance, so the two areas differ by no more than a strip
            # of that width along the boundary, and by the accuracy of the integral.
            allowed = converter.tolerance * math.fsum(lengths) * radius + AREA_EPS * expected
            area = _check_patch(result, spans, center, radius, converter._closed_analytic_flip(face, surface), expected,
                                allowed)
    except MemoryError:
        raise
    except _Refused as error:
        return refuse(str(error))
    except CadQueryConversionError as error:
        return refuse(f"{error.code}: {error}")
    except Exception as error:  # OCP Standard_Failure and friends: the face stays invalid
        return refuse(f"{type(error).__name__}: {error}")
    converter.sphere_chart_faces.append(dict(
        face=face.index, kind=kind, loops=[loops[0].index], edges=[coedge.edge.index for coedge in coedges],
        axis=[axis.x, axis.y, axis.z], x_direction=[x_direction.x, x_direction.y, x_direction.z],
        boundary_half_angle_deg=widest, area_mm2=area, boundary_pieces=len(pieces), **measured,
        method=("same sphere; pole axis through the removed cap, the opposite pole and a seam on the face "
                "(ShapeFix_Face.FixMissingSeam)" if kind == "cap_complement" else
                "same sphere; poles and seam at least "
                f"{MIN_CLEARANCE_DEG:g} degrees off the boundary and outside the face") + "; unchanged source curves"))
    return result
