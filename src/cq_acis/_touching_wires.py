"""Give each closed part of a wire that touches itself in one point a wire of its own.

A source loop can run through one vertex twice: a hole that touches the outer boundary there is stored in the same loop
as the boundary. ``BRepCheck_Wire`` walks such a wire and picks the next edge at that vertex by the angle between the
edges. Where the hole touches the boundary tangentially, every angle there is 0 or pi, rounding decides, and the same
wire is reported valid or ``BRepCheck_BadOrientationOfSubshape`` depending on the first edge of its edge list. A shell
with such a face is refused although its boundary is closed and oriented.

The parts of the wire between two passes of the vertex are closed on their own. As separate wires that share the vertex
they bound the same region of the same surface, and no wire has a choice of edges at any vertex.

Fallback only: ``_shell`` calls this after the sewn shell was refused as invalid. The edges, their curves, pcurves,
vertices and tolerances are the same objects; nothing is moved or fitted. Every face of the shell with such a wire is
rebuilt, because the verdict on the ones that passed depends on the same rounding, and the second sewing asks for it
again. A face stays as it is when

* a wire is not one closed chain in the chart of the face, in the order in which it lists its edges;
* a wire uses an edge twice that is not a chart seam (a slit), or an edge that bounds no side;
* two contact points alternate along a wire, so that it falls apart in more than one way;
* the rebuilt face is not valid, or its area differs.

A chart seam also passes a vertex twice, but at different surface parameters, so it separates nothing. The shell is sewn
again and has to pass the unchanged checks; otherwise the first refusal is reported.
"""

from __future__ import annotations

import math

METHOD = "self-touching wire separated at its contact vertex"
AREA_EPS = 1e-9  # relative accuracy asked of the area integral
# Relative. Both areas are integrals over the same edges, so they differ by rounding only: a consistency check that no
# edge was lost or turned around, not a modelling tolerance.
AREA_AGREEMENT = 1e-9


def separate_touching_wires(converter, built):
    """``built`` with every self-touching face that qualifies rebuilt, and one record per such face."""
    rebuilt, records = [], []
    for index, shape in built:
        try:
            found = _separated(converter, shape)
        except Exception:  # OCP raises unrelated Standard_* classes; the face stays as it is.
            found = None
        if found is not None:
            shape, wires, points = found
            records.append({"face": index, "wires": wires, "points": points, "method": METHOD})
        rebuilt.append((index, shape))
    return rebuilt, records


def _children(shape):
    from OCP.TopoDS import TopoDS_Iterator
    iterator, found = TopoDS_Iterator(shape), []
    while iterator.More():
        found.append(iterator.Value())
        iterator.Next()
    return found


def _separated(converter, shape):
    """``(face, number of wires, contact points)``, or ``None`` for a face that stays as it is."""
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopAbs import TopAbs_WIRE
    from OCP.TopoDS import TopoDS, TopoDS_Wire
    face = TopoDS.Face_s(shape.wrapped)
    builder = BRep_Builder()
    result = TopoDS.Face_s(face.EmptyCopied())
    count, points = 0, []
    for wire in _children(face):
        if wire.ShapeType() != TopAbs_WIRE:
            return None
        chain = _chain(wire, face)
        parts = _closed_parts(chain, face)
        if parts is None:
            return None
        count += len(parts)
        if len(parts) == 1:
            builder.Add(result, wire)
            continue
        for part in parts:
            new = TopoDS_Wire()
            builder.MakeWire(new)
            for k in part:
                builder.Add(new, chain[k][0])
            new.Closed(True)
            builder.Add(result, new)
        for part in parts[:-1]:
            point = BRep_Tool.Pnt_s(chain[part[0]][1])
            points.append((point.X(), point.Y(), point.Z()))
    if not points:
        return None
    candidate = converter.cq.Face(result)
    if not candidate.isValid():
        return None
    before, after = _area(face), _area(candidate.wrapped)
    if not (math.isfinite(after) and after > 0 and abs(after - before) <= AREA_AGREEMENT * before):
        return None
    return candidate, count, points


def _chain(wire, face):
    """``(edge, start vertex, end vertex, start uv, end uv)`` for every edge of the wire, in the wire's direction.

    In a reversed face or a reversed wire the edges come reversed, so their list is read from its end.
    """
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.TopExp import TopExp
    from OCP.TopoDS import TopoDS
    edges = [TopoDS.Edge_s(child) for child in _children(wire)]
    if wire.Orientation() == TopAbs_REVERSED:
        edges.reverse()
    chain = []
    for edge in edges:
        curve = BRepAdaptor_Curve2d(edge, face)
        ends = [curve.Value(curve.FirstParameter()), curve.Value(curve.LastParameter())]
        if edge.Orientation() == TopAbs_REVERSED:
            ends.reverse()
        chain.append((edge, TopExp.FirstVertex_s(edge, True), TopExp.LastVertex_s(edge, True),
                      *((end.X(), end.Y()) for end in ends)))
    return chain


def _closed_parts(chain, face):
    """Positions of the edges of each closed part of ``chain``; ``None`` when it does not fall apart in one way only."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    surface = BRepAdaptor_Surface(face)

    def same_point(vertex, uv, other, other_uv):
        if vertex.IsNull() or not vertex.IsSame(other):
            return False
        tolerance = BRep_Tool.Tolerance_s(vertex)
        return (abs(uv[0] - other_uv[0]) <= surface.UResolution(tolerance)
                and abs(uv[1] - other_uv[1]) <= surface.VResolution(tolerance))

    size = len(chain)
    starts = []  # per edge, the first edge that starts at the same point of the chart
    for k, (edge, start, _, uv, _) in enumerate(chain):
        _, _, end, _, end_uv = chain[k - 1]
        if not same_point(end, end_uv, start, uv):  # An edge that bounds no side has no start or end vertex here.
            return None
        if any(edge.IsSame(other[0]) for other in chain[:k]) and not BRep_Tool.IsClosed_s(edge, face):
            return None
        starts.append(next((j for j in range(k) if same_point(start, uv, chain[j][1], chain[j][3])), k))
    parts, open_edges = [], []
    for k in range(size):
        open_edges.append(k)
        following = starts[(k + 1) % size]
        at = next((at for at, first in enumerate(open_edges) if starts[first] == following), None)
        if at is not None:
            parts.append(open_edges[at:])
            del open_edges[at:]
    # Every further pass of a point closes one part, unless the passes of two points alternate.
    if len(parts) != size - len(set(starts)) + 1:
        return None
    return parts


def _area(face):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, properties, AREA_EPS)
    return properties.Mass()
