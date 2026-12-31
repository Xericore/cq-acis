"""Restore the range flag that sewing leaves off an edge whose curves all have the same range.

``BRepBuilderAPI_Sewing`` clears the *same range* and *same parameter* flags of an edge it merges and lets
``BRepLib::SameParameter`` set them again. That call can raise an exception for a C0 B-spline pcurve with a knot at zero,
for example a line and an arc in one curve whose range ends there. Sewing swallows the exception, measures the distance
of the curves itself and sets *same parameter* only. ``BRepCheck_Edge`` refuses that pair of flags whatever the geometry
is, and with it the whole shell.

Fallback only: called after the sewn shell was refused as invalid. The flag is set where it is true:

* every pcurve of the edge has exactly the range of the 3D curve;
* every pcurve lies within the default sewing tolerance of the 3D curve, and within the edge's own tolerance if that is
  smaller. The edge's tolerance alone proves nothing: for curves that run out of step sewing has raised it to the very
  distance it measured. The limit stays the same for a shell that was sewn at a wider tolerance;
* the distance is measured where it counts. Sewing and ``BRepCheck_Edge`` compare the curves at 23 parameters and can step
  over a kink. Here every piece between two knots, of either curve or of the surface, is measured at its ends and between
  them. An empty or endless range is refused.

No curve, range, vertex or tolerance changes. The unchanged validity check decides on the result; if the shell is still
invalid, or cannot be checked, the flags are taken back.
"""

from __future__ import annotations

import math

METHOD = "same-range flag restored on a sewn edge whose curves have one range"
STEPS = 22  # per piece between two knots; the kernel uses as many for the whole edge


def restore_same_range(shell, sewing_tolerance: float) -> list[dict]:
    """One record per edge of ``shell`` that got its flag back; ``[]`` when the shell stays invalid, and as it was.

    ``sewing_tolerance`` is the most that a pcurve may lie off the 3D curve.
    """
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shell.wrapped, TopAbs_EDGE, found)
    edges = [TopoDS.Edge_s(found.FindKey(position)) for position in range(1, found.Extent() + 1)]
    edges = [edge for edge in edges if BRep_Tool.SameParameter_s(edge) and not BRep_Tool.SameRange_s(edge)]
    records = []
    for edge in edges:
        try:
            distance = _largest_distance(edge)
        except Exception:  # OCP raises unrelated Standard_* classes.
            return []
        limit = min(sewing_tolerance, BRep_Tool.Tolerance_s(edge))
        if not distance <= limit:
            return []
        records.append({"distance_mm": distance, "limit_mm": limit, "method": METHOD})
    if not records:
        return []
    builder = BRep_Builder()
    for edge in edges:
        builder.SameRange(edge, True)
    try:
        if shell.isValid():
            return records
    except Exception:  # As above: a shell that cannot be checked stays refused.
        pass
    for edge in edges:
        builder.SameRange(edge, False)
    return []


def _largest_distance(edge) -> float:
    """The largest distance of the edge's pcurves from its 3D curve; infinite when a range differs, is empty or endless."""
    from OCP.Adaptor3d import Adaptor3d_CurveOnSurface
    from OCP.BRep import BRep_Tool
    from OCP.Geom2dAdaptor import Geom2dAdaptor_Curve
    from OCP.GeomAdaptor import GeomAdaptor_Curve, GeomAdaptor_Surface
    from OCP.Precision import Precision
    first, last = BRep_Tool.Range_s(edge)
    if not first < last or Precision.IsInfinite_s(first) or Precision.IsInfinite_s(last):
        return math.inf
    curve, sides = None, []
    # All in the frame of the edge: its own location moves the 3D curve and the surfaces alike.
    for item in edge.TShape().Curves():
        placed = item.Location().Transformation()
        if item.IsCurve3D():
            curve = GeomAdaptor_Curve(item.Curve3D().Transformed(placed), first, last)
        elif item.IsCurveOnSurface():
            if (item.First(), item.Last()) != (first, last):
                return math.inf
            surface = GeomAdaptor_Surface(item.Surface().Transformed(placed))
            pcurves = [item.PCurve(), item.PCurve2()] if item.IsCurveOnClosedSurface() else [item.PCurve()]
            sides.extend(Adaptor3d_CurveOnSurface(Geom2dAdaptor_Curve(p, first, last), surface) for p in pcurves)
    worst = 0.
    for side in sides:
        knots = sorted({*_knots(curve), *_knots(side)})
        for start, end in zip(knots, knots[1:]):
            for step in range(STEPS + 1):
                parameter = start + (end - start) * step / STEPS
                worst = max(worst, curve.Value(parameter).Distance(side.Value(parameter)))
    return worst


def _knots(curve) -> list[float]:
    """The ends of the range and every knot between them; for a curve on a surface also where it crosses a knot line."""
    from OCP.GeomAbs import GeomAbs_CN
    from OCP.TColStd import TColStd_Array1OfReal
    count = curve.NbIntervals(GeomAbs_CN) + 1
    values = TColStd_Array1OfReal(1, count)
    curve.Intervals(values, GeomAbs_CN)
    return [values.Value(position) for position in range(1, count + 1)]
