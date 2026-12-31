"""Sew a shell again with the right two faces joined on every source edge with four coedges.

A source edge has four coedges where two bodies touch along it, or where one body touches itself. Its four faces give
four coincident free edges, and ``BRepBuilderAPI_Sewing`` joins them two by two by distance alone. It can join two
coedges of the same sense. The shell then closes but has no consistent orientation (``geometry.shell_orientation``), or
sewing turns one of the bodies inside out, and every check of the shell passes on a wrong solid.

Trigger: in the sewn shell, two faces of such a ring share an edge and use it in the same sense, each with the
orientation it was built with. Any other shell stays as it is.

Which faces belong together: a source ring lists its coedges in their order around the edge, with alternating senses.
Between a reversed coedge and its partner the faces bound the same material, between a forward coedge and its partner
the same void. Both pairings describe the same material; they differ in which faces share an edge.

* The pairs around the material are used when the faces still hang together: one body that touches itself.
* Otherwise the material falls apart into bodies that only touch. The source has them in one shell, so the pairs around
  the void are used, which keep one shell.
* When neither leaves one shell, nothing is done.

Each pair is sewn on its own first. Sewing replaces the edges and vertices of both faces, so every replacement is applied
to all faces; otherwise the next pair would undo the shared edge of the last one. An edge that two faces share is not free
and stays as it is when the whole shell is sewn. The result has to join every pair, join no two coedges of the same sense
on a ring, and pass the unchanged checks of the shell as one component. Otherwise the reason is recorded in
``paired_ring_refusals`` and the first shell stands, with its own verdict.
"""

from __future__ import annotations

METHOD = "faces joined in source pairs at four-coedge edges"


class _Refused(Exception):
    """A qualification that does not hold; its text is the recorded reason."""


def components_in_source_pairs(converter, shell, faces, built, rings, result, before):
    """The checked shell of ``built`` sewn in source pairs, or ``None`` when ``result`` stands.

    ``built`` are the converted faces with their source index, ``rings`` the coedge rings of the source shell and
    ``result`` the shell that sewing made of them. ``before`` are the lengths of ``converter._sewn_faces`` and
    ``converter.shell_closure_checks`` before that sewing; after a refusal both are as they were.
    """
    edges = same_sense_joins(built, rings, result)
    if not edges:
        return None
    lists = (converter._sewn_faces, converter.shell_closure_checks)
    first = [entries[start:] for entries, start in zip(lists, before)]
    for entries, start in zip(lists, before):
        del entries[start:]
    restored = len(converter.same_range_edges)
    try:
        pairs, around = source_pairs(converter, faces, rings)
        sewn = converter._sew(_sew_pairs(converter, built, pairs))
        if same_sense_joins(built, rings, sewn):
            raise _Refused("two coedges of the same sense are joined again")
        joined = {frozenset(owners) for owners, _ in _joins(built, sewn)}
        if any(frozenset(pair) not in joined for pair in pairs):
            raise _Refused("a source pair is not joined")
        components = converter._closed_components(shell, faces, sewn)
        if len(components) != 1:
            raise _Refused(f"the pairs give {len(components)} shells")
    except Exception as error:  # _Refused, CadQueryConversionError, OCC Standard_Failure
        for entries, start, kept in zip(lists, before, first):
            entries[start:] = kept
        del converter.same_range_edges[restored:]
        reason = str(error) if isinstance(error, _Refused) else f"{type(error).__name__}: {error}"
        converter.paired_ring_refusals.append({"shell": shell.index, "edges": edges, "reason": reason})
        return None
    converter.paired_ring_shells.append(
        {"shell": shell.index, "edges": edges, "pairs": pairs, "around": around, "method": METHOD})
    return components


def _quads(rings):
    """The rings of four coedges on four faces."""
    return {edge: ring for edge, ring in sorted(rings.items())
            if len(ring) == 4 and len({face for _, face, _ in ring}) == 4}


def same_sense_joins(built, rings, result):
    """The four-coedge source edges where ``result`` joins two faces that use the edge in the same sense."""
    quads = _quads(rings)
    if not quads:
        return []
    wrong = [set(owners) for owners, same in _joins(built, result) if same]
    return [edge for edge, ring in quads.items() if any(owners <= {face for _, face, _ in ring} for owners in wrong)]


def _joins(built, result):
    """[((face, face), whether both use the edge in the same sense), ...] for every edge that two faces of ``result``
    share. The faces are named by their source index and taken with the orientation they were built with: sewing turns
    faces around to orient a shell."""
    from OCP.TopAbs import TopAbs_EDGE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopTools import TopTools_IndexedMapOfShape
    edges, uses = TopTools_IndexedMapOfShape(), {}
    for face, origin in traced_faces(built, result):
        if origin is None:
            continue
        index, orientation = origin
        boundary = TopExp_Explorer(face.Oriented(orientation), TopAbs_EDGE)
        while boundary.More():
            edge = boundary.Current()
            uses.setdefault(edges.Add(edge), []).append((index, edge.Orientation()))
            boundary.Next()
    joins = []
    for owners in uses.values():
        if len(owners) == 2 and owners[0][0] != owners[1][0]:
            (one, sense), (two, other) = owners
            joins.append(((one, two), sense == other))
    return joins


def traced_faces(built, result):
    """[(face, (source index, orientation it was built with)), ...] for the faces of ``result``. A face keeps its surface
    through sewing, which tells where it came from; ``None`` stands for a face without exactly one origin."""
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    surfaces = [(index, BRep_Tool.Surface_s(TopoDS.Face_s(face.wrapped)), face.wrapped.Orientation())
                for index, face in built]
    faces, explorer = [], TopExp_Explorer(result.wrapped, TopAbs_FACE)
    while explorer.More():
        face = TopoDS.Face_s(explorer.Current())
        explorer.Next()
        surface = BRep_Tool.Surface_s(face)
        origins = [(index, orientation) for index, other, orientation in surfaces if other is surface]
        faces.append((face, origins[0] if len(origins) == 1 else None))
    return faces


def source_pairs(converter, faces, rings):
    """``([(face, face), ...], "material" or "void")``: the faces to join on every edge that has more than two coedges."""
    quads = _quads(rings)
    if any(len(ring) > 2 and edge not in quads for edge, ring in rings.items()):
        raise _Refused("an edge has more than two coedges that are not four coedges on four faces")
    partner = _partners(converter, faces)
    pairs = {True: [], False: []}
    for edge, ring in quads.items():
        face = {coedge: owner for coedge, owner, _ in ring}
        sense = {coedge: reversed_ for coedge, _, reversed_ in ring}
        around = [ring[0][0]]
        while len(around) < 4 and partner[around[-1]] in face:
            around.append(partner[around[-1]])
        if len(set(around)) != 4 or partner[around[-1]] != around[0] or any(
                sense[coedge] == sense[partner[coedge]] for coedge in around):
            raise _Refused(f"edge ${edge}: the partners are no ring of alternating senses")
        for coedge in around:
            pairs[sense[coedge]].append((face[coedge], face[partner[coedge]]))
    manifold = [(ring[0][1], ring[1][1]) for ring in rings.values() if len(ring) == 2]
    for reversed_, around in ((True, "material"), (False, "void")):
        if _connected([face.index for face in faces], manifold + pairs[reversed_]):
            return pairs[reversed_], around
    raise _Refused("the source pairs do not leave one shell")


def _partners(converter, faces):
    """{coedge index: partner index} over the faces."""
    from .model import LoopEntity
    return {coedge.index: coedge.partner_coedge.index for face in faces if not face.loop.is_null
            for loop in converter._linked_entities(
                face.loop, LoopEntity, "next_loop", context=f"face ${face.index} loops")
            for coedge in converter._coedges(loop)}


def _connected(faces, joins):
    root = {face: face for face in faces}

    def find(face):
        while root[face] != face:
            face = root[face]
        return face
    for one, two in joins:
        root[find(one)] = find(two)
    return len({find(face) for face in faces}) == 1


def _sew_pairs(converter, built, pairs):
    """``built`` with the two faces of every pair sewn to each other."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing
    from OCP.TopoDS import TopoDS
    current = {index: face.wrapped for index, face in built}
    for one, two in pairs:
        sewing = BRepBuilderAPI_Sewing()
        sewing.Add(current[one])
        sewing.Add(current[two])
        sewing.Perform()
        context = sewing.GetContext()
        current = {index: context.Apply(face) for index, face in current.items()}
    return [(index, converter.cq.Face(TopoDS.Face_s(current[index]))) for index, _ in built]
