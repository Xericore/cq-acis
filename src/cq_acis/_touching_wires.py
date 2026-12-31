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
* a wire crosses itself: the validity check compares the edges of one wire, not those of two;
* the rebuilt face is not valid, or its area differs.

A chart seam also passes a vertex twice, but at different surface parameters, so it separates nothing. The shell is sewn
again and has to pass the unchanged checks; otherwise the first refusal is reported.

``closed_wires`` does the same for the wires of a cylinder or cone band that has no chart seam yet
(``_analytic_seams.periodic_seam_face``): there the rim itself is a full turn, and a cutout touches it. The parts are
wires of their own from the start, so the seamed face has to pass ``wires_cross_nowhere``.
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
            found = separated_face(converter, shape)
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


def separated_face(converter, shape):
    """``(face, number of wires, contact points)``, or ``None`` for a face that stays as it is."""
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopAbs import TopAbs_WIRE
    from OCP.TopoDS import TopoDS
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
        if not _crosses_nowhere(wire, face):
            return None
        for part in parts:
            builder.Add(result, _wire_of(chain[k][0] for k in part))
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


def _wire_of(edges):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Wire
    builder, wire = BRep_Builder(), TopoDS_Wire()
    builder.MakeWire(wire)
    for edge in edges:
        builder.Add(wire, edge)
    wire.Closed(True)
    return wire


def _crosses_nowhere(wire, face):
    from OCP.BRepCheck import BRepCheck_NoError, BRepCheck_Wire
    from OCP.TopoDS import TopoDS, TopoDS_Edge
    return BRepCheck_Wire(TopoDS.Wire_s(wire)).SelfIntersect(
        TopoDS.Face_s(face), TopoDS_Edge(), TopoDS_Edge(), False) == BRepCheck_NoError


def wires_cross_nowhere(face):
    """Whether no two edges of ``face`` meet outside a common vertex: the check of one wire, over the edges of all."""
    return _crosses_nowhere(_wire_of(edge for wire in _children(face) for edge in _children(wire)), face)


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


def closed_wires(wires):
    """``(wires, contact points)`` with a wire of its own for each closed part of a boundary without a chart seam.

    Told by the shared vertices alone, whatever the order in which a wire lists its edges: a rim that winds once around
    the axis and a cutout that touches it in a vertex come out as two wires. ``None`` when no wire passes a vertex
    twice, or when one falls apart in more than one way or not at all.
    """
    from OCP.BRep import BRep_Tool
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    found, points = [], []
    for wire in wires:
        edges, vertices, ends = [TopoDS.Edge_s(child) for child in _children(wire)], TopTools_IndexedMapOfShape(), []
        for edge in edges:
            first, last = TopExp.FirstVertex_s(edge, True), TopExp.LastVertex_s(edge, True)
            if first.IsNull() or last.IsNull():
                return None
            ends.append((vertices.Add(first), vertices.Add(last)))
        parts = _simple_rings(ends)
        # Rings that share no edge are the only ones there are when their number is that of the independent rings.
        if parts is None or len(parts) != len(edges) - vertices.Extent() + 1:
            return None
        if len(parts) == 1:
            found.append(wire)
            continue
        found.extend(_wire_of(edges[k] for k in part) for part in parts)
        starts = [start for start, _ in ends]
        for k in sorted(set(starts)):
            if starts.count(k) > 1:
                point = BRep_Tool.Pnt_s(TopoDS.Vertex_s(vertices.FindKey(k)))
                points.append((point.X(), point.Y(), point.Z()))
    return (found, points) if points else None


def _simple_rings(ends):
    """The edges, given by ``(start, end)``, as rings that pass no vertex twice; ``None`` when a walk does not close."""
    left, rings, path = set(range(len(ends))), [], []
    while left:
        at = ends[path[-1]][1] if path else ends[min(left)][0]
        following = min((k for k in left if ends[k][0] == at), default=None)
        if following is None:
            return None
        left.remove(following)
        path.append(following)
        begin = next((i for i, k in enumerate(path) if ends[k][0] == ends[following][1]), None)
        if begin is not None:
            rings.append(path[begin:])
            del path[begin:]
    return rings if not path else None


def _area(face):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, properties, AREA_EPS)
    return properties.Mass()
