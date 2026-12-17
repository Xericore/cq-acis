"""Sphere faces whose boundary winds around the chart's pole, rebuilt on a qualified chart of the same sphere.

OCCT's spherical surface has its poles on the frame's main axis and its seam on the half meridian through the frame's
X direction. A face around the source pole is crossed by that seam; trimmed by its loop alone it has no seam edge and
is invalid (BRepCheck: unorientable). Only the parametrisation is changed here; the sphere and every boundary curve
stay the source's.

The boundary must lie within MAX_BOUNDARY_ANGLE_DEG of its mean direction m. Which side of it is the face follows from
the source loop: it runs counter-clockwise about the face normal around the face.

* ``cap``: the face holds m. Pole axis perpendicular to m, seam through -m: both poles and the seam lie at least
  90 - 80 = 10 degrees off the boundary, outside the face, which becomes a plain trimmed patch.
* ``cap_complement``: the face holds -m (it is larger than a hemisphere, so no chart keeps both poles and the seam off
  it). Pole axis through m: one pole lies in the removed cap, at least 10 degrees off the boundary; the face carries
  the opposite pole and a seam through the loop's first vertex, which ``ShapeFix_Face.FixMissingSeam`` adds to the
  face built from the source loop.

Fallback only: ``CadQueryConverter._face`` calls this for a sphere face that every existing path left invalid.
"""
import math

from .model import Vec3

MAX_BOUNDARY_ANGLE_DEG = 80.0
_SAMPLES_PER_EDGE = 32


def sphere_face_on_qualified_chart(converter, face, surface, loops, placement, failed):
    """The face rebuilt on a qualified chart, or ``failed`` with the reason in ``converter.sphere_chart_refusals``.

    Qualifies one loop without inline curves under an unmirrored placement, its boundary within
    MAX_BOUNDARY_ANGLE_DEG of its mean direction m. The rebuilt face must be one valid face with one wire whose
    non-seam, non-degenerated edges are exactly as many as the source edges and lie on the unchanged source curves.
    A cap must be a plain patch (no pole, no seam) holding the point at m and covering less than a hemisphere; a cap
    complement must carry exactly one degenerated pole edge and one seam and cover more than a hemisphere. The
    boundary edges are rebuilt from the unchanged source curves and get their UV curves on the new chart under the
    converter's usual 2D/3D check, whose records are appended again.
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
        samples, curves = [], []
        for coedge in coedges:
            edge = converter._edge(coedge, placement)
            adaptor = BRepAdaptor_Curve(edge.wrapped)
            first, last = adaptor.FirstParameter(), adaptor.LastParameter()
            curves.append(BRep_Tool.Curve_s(edge.wrapped, 0., 0.))
            fractions = [k / _SAMPLES_PER_EDGE for k in range(_SAMPLES_PER_EDGE)]
            if edge.wrapped.Orientation() == TopAbs_REVERSED:
                fractions = [1. - f for f in fractions]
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
        if not widest <= MAX_BOUNDARY_ANGLE_DEG:
            return refuse(f"the boundary reaches {widest:.9g} degrees from its mean direction "
                          f"(limit {MAX_BOUNDARY_ANGLE_DEG:g})")
        sense = -1. if face.reversed ^ bool(surface.reversed) ^ (surface.radius < 0) else 1.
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
        if kind == "cap" and (degenerated or seams):
            return refuse("the rebuilt cap carries a pole or seam")
        if kind == "cap_complement" and (len(degenerated) != 1 or not seams):
            return refuse(f"the rebuilt complement does not carry exactly one pole and a seam "
                          f"({len(degenerated)} degenerated, {len(seams)} seam edges)")
        area = result.Area()
        if not (math.isfinite(area) and area > 0):
            return refuse("the rebuilt face has no positive area")
        # The boundary lies within MAX_BOUNDARY_ANGLE_DEG < 90 of m, so the side holding m covers less than a
        # hemisphere and the other side more: the area tells the sides apart.
        hemisphere = 2 * math.pi * radius ** 2
        if kind == "cap" and not (area < hemisphere and state(result, center + m * radius) == TopAbs_IN):
            return refuse(f"the rebuilt cap is not the side of its boundary holding the mean direction "
                          f"(area {area:.9g} mm2)")
        if kind == "cap_complement" and not area > hemisphere:
            return refuse(f"the rebuilt complement is not the side of its boundary away from the mean direction "
                          f"(area {area:.9g} mm2)")
    except CadQueryConversionError as error:
        return refuse(f"{error.code}: {error}")
    except Exception as error:  # OCP Standard_Failure and friends: the face stays invalid
        return refuse(f"{type(error).__name__}: {error}")
    converter.sphere_chart_faces.append(dict(
        face=face.index, kind=kind, loops=[loops[0].index], edges=[coedge.edge.index for coedge in coedges],
        axis=[axis.x, axis.y, axis.z], x_direction=[x_direction.x, x_direction.y, x_direction.z],
        boundary_half_angle_deg=widest, area_mm2=area, boundary_pieces=len(pieces),
        method=("same sphere; poles and seam at least "
                f"{90 - MAX_BOUNDARY_ANGLE_DEG:g} degrees off the boundary and outside the face" if kind == "cap" else
                "same sphere; pole axis through the removed cap, the opposite pole and a seam on the face "
                "(ShapeFix_Face.FixMissingSeam)") + "; unchanged source curves"))
    return result
