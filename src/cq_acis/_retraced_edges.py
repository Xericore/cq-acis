"""Build a face without the edges that its loops walk out and straight back.

Where another part of the boundary touches a face along a line, the source can store that line in the loops of the touched
face: as a loop of its own (one edge, out and back) or as a spur in a loop. A slit that ends inside the face has the same
form. The two coedges use one edge in opposite senses directly after each other, so they enclose nothing: without them the
face is the same region of the same surface. The kernel refuses many wires that run back over themselves. Where it accepts
one, sewing can join a free edge of the line with a coedge of the same sense, and the shell has no consistent orientation.

Fallback only, in two places:

* ``CadQueryConverter._face`` asks for a face that every construction left invalid. The unchanged constructions build it
  from the loops without the line, and every check of a face applies.
* ``CadQueryConverter._shell`` asks after a shell was refused, for its faces with a line on an edge of more than two
  coedges. The kernel accepted these faces before, so the new face has to be the same region of the same surface: the
  same area, and points all over it that lie in the first face and have the same normal there. The faces are sewn once
  more and the shell passes the unchanged checks.

A line is left out only when nothing depends on it:

* it is an open line. A closed edge, or edges that close a ring, part the face in two, and so does a line that ends on the
  boundary at both ends;
* it stays clear of the other loops and overlaps no other edge in part (``_check_boundary_contacts``);
* its edges have exact source curves and its coedges no saved UV curve, so no derived geometry loses its use;
* the chart of the surface is free and the placement does not mirror.

Otherwise, and after any failure, the first refusal stands and the records are as they were; ``retraced_edge_refusals``
says why. The coedge rings of the shell still count the line, so a contact between two bodies stays visible.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from .model import EdgeEntity, LoopEntity, RawEntity

METHOD = "edges walked out and straight back left out of the boundary"
_SAMPLES = 16  # Points per chart direction at which two builds of a face are compared.
# Rows about source entities, not about the face. Most are written once, when the entity is read first, so building the face
# again does not write them again; the check of a supported curve is written at every build and can be there twice.
_READ_ONCE = ("approximations", "resolved_subtypes", "supported_curve_checks", "tolerant_vertex_bounds",
              "tolerant_vertex_envelopes", "unsaved_spline_intervals")


class _Refused(Exception):
    """A qualification that does not hold; its text is the recorded reason."""


@dataclass(frozen=True, slots=True)
class ReducedLoop(LoopEntity):
    """A source loop of which only ``coedges_left`` bound the face."""
    coedges_left: tuple


def cut_loop(coedges):
    """``(coedges left, coedges cut)`` of a closed list: neighbours that use one edge in opposite senses, also nested."""
    left, cut, position = list(coedges), [], 0
    while len(left) >= 2 and position < len(left):
        following = (position + 1) % len(left)
        one, two = left[position], left[following]
        if one.edge.index == two.edge.index and one.reversed != two.reversed:
            cut += [one, two]
            for k in sorted((position, following), reverse=True):
                del left[k]
            position = 0
        else:
            position += 1
    return tuple(left), tuple(cut)


# ------------------------------------------------------------------ a face that every construction left invalid

def face_without_retraced_edges(converter, face, placement, start):
    """The face built from its loops without their retraced edges, or ``None``.

    ``start`` are the record marks from before the face was built first; the rows of that build are dropped.
    """
    reduced = _reduced_loops(converter, face)
    if reduced is None:
        return None
    records = _Records(converter)
    try:
        _check_lines(converter, face, placement, reduced)
        records.drop([(start, converter._record_marks())])
        result = _build(converter, face, placement, reduced)
    except MemoryError:
        raise
    except Exception as error:  # _Refused, _Refusal, CadQueryConversionError, OCP Standard_*
        records.restore()
        converter.retraced_edge_refusals.append({"face": face.index, "reason": _reason(error)})
        return None
    converter.retraced_edge_faces.append(_record(face, reduced))
    return result


# ------------------------------------------------------------------ a shell that was refused

def shell_without_contact_lines(converter, shell, faces, built, placement, spans, before):
    """The checked components of a refused shell, sewn once more without its contact lines, or ``None``.

    ``built`` are the converted faces with their source index, ``spans`` the record marks around the build of each face,
    and ``before`` those from before the shell was sewn.
    """
    from ._nonmanifold_split import coedge_rings
    lines = {edge for edge, ring in coedge_rings(converter, faces).items() if len(ring) > 2}
    done = {record["face"] for record in converter.retraced_edge_faces}
    found = {face.index: _reduced_loops(converter, face, lines) for face in faces if lines and face.index not in done}
    if not any(found.values()):
        return None
    records, refusals, rebuilt, rows = _Records(converter), [], [], []
    try:
        converter._drop_records(before)
        for face, (index, first) in zip(faces, built, strict=True):
            shape = first
            if found.get(index) is not None:
                marks = converter._record_marks()
                try:
                    _check_lines(converter, face, placement, found[index])
                    shape = _build(converter, face, placement, found[index])
                    _check_same_region(converter, first, shape)
                    rows.append(_record(face, found[index]))
                except MemoryError:
                    raise
                except Exception as error:  # The face keeps its line.
                    converter._drop_records(marks)
                    refusals.append({"face": index, "reason": _reason(error)})
                    shape = first
            rebuilt.append((index, shape))
        if not rows:
            raise _Refused("no face could be built without its line")
        components = converter._sewn_shell(shell, faces, rebuilt)
        records.drop([spans[row["face"]] for row in rows])
    except MemoryError:
        raise
    except Exception as error:
        records.restore()
        converter._built_faces[shell.index] = built
        converter.retraced_edge_refusals += [*refusals, {"shell": shell.index, "reason": _reason(error)}]
        return None
    converter.retraced_edge_refusals += refusals
    converter.retraced_edge_faces += rows
    return components


def _check_same_region(converter, first, second):
    """Raise unless ``second`` covers the region of ``first`` and looks to the same side."""
    from OCP.BRepTools import BRepTools
    from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
    from OCP.TopAbs import TopAbs_IN, TopAbs_ON
    from OCP.gp import gp_Pnt2d
    from ._touching_wires import AREA_AGREEMENT, _area
    before, after = _area(first.wrapped), _area(second.wrapped)
    if not (math.isfinite(after) and after > 0 and abs(after - before) <= AREA_AGREEMENT * before):
        raise _Refused(f"the area changes from {before!r} to {after!r}")
    # Not BRepClass_FaceClassifier: its line through a point can meet both walks of the line, and it miscounts them.
    old, new = (BRepTopAdaptor_FClass2d(shape.wrapped, 1e-9) for shape in (first, second))
    u0, u1, v0, v1 = BRepTools.UVBounds_s(second.wrapped)
    compared = 0
    for i in range(_SAMPLES):
        for j in range(_SAMPLES):
            u, v = u0 + (u1 - u0) * (i + .5) / _SAMPLES, v0 + (v1 - v0) * (j + .5) / _SAMPLES
            if new.Perform(gp_Pnt2d(u, v)) != TopAbs_IN:
                continue
            point, normal = _normal(second.wrapped, u, v)
            at = _parameters(converter, first.wrapped, point)
            state = old.Perform(gp_Pnt2d(*at))
            if state == TopAbs_ON:
                continue  # The line itself runs here.
            if state != TopAbs_IN:
                raise _Refused("the face covers another region")
            other = _normal(first.wrapped, *at)[1]
            size = normal.Magnitude() * other.Magnitude()
            if size < 1e-12:
                continue  # A pole or an apex has no normal.
            if not normal.Dot(other) > 0:
                raise _Refused("the face looks to the other side")
            compared += 1
    if not compared:
        raise _Refused("no point of the face could be compared")


def _parameters(converter, face, point):
    from OCP.BRep import BRep_Tool
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
    projection = GeomAPI_ProjectPointOnSurf(point, BRep_Tool.Surface_s(face))
    if not projection.NbPoints() or not projection.LowerDistance() <= converter.tolerance:
        raise _Refused("the face covers another region")
    return projection.LowerDistanceParameters()


def _normal(face, u, v):
    """The point at ``(u, v)`` and the normal there, on the side the face looks to."""
    from OCP.BRepGProp import BRepGProp_Face
    from OCP.gp import gp_Pnt, gp_Vec
    point, normal = gp_Pnt(), gp_Vec()
    BRepGProp_Face(face).Normal(u, v, point, normal)
    return point, normal


# ------------------------------------------------------------------ the loops without the line

@dataclass(frozen=True, slots=True)
class _Reduced:
    loops: tuple    # the loops that still bound the face, of all
    cut: tuple      # the coedges that are left out
    changed: tuple  # the indices of the loops they were in


def _loops(converter, face):
    if face.loop.is_null:
        return ()
    return converter._linked_entities(face.loop, LoopEntity, "next_loop", context=f"face ${face.index} loops")


def _reduced_loops(converter, face, among=None):
    """The loops of ``face`` without retraced edges; ``None`` when they have none. ``among`` limits the edges."""
    loops, cut, changed = [], [], []
    for loop in _loops(converter, face):
        left, gone = cut_loop(converter._coedges(loop))
        if gone and (among is None or all(coedge.edge.index in among for coedge in gone)):
            cut += gone
            changed.append(loop.index)
            if not left:
                continue
            loop = ReducedLoop(loop.raw, loop.pattern, loop.next_loop, loop.coedge, loop.face, left)
        loops.append(loop)
    return _Reduced(tuple(loops), tuple(cut), tuple(changed)) if cut else None


def _check_lines(converter, face, placement, reduced):
    """Raise unless the face is the same without the line and nothing else depends on it (see the module)."""
    from ._analytic_seams import _check_boundary_contacts
    if placement.orientation_sign <= 0:
        raise _Refused("mirrored placement")
    surface = converter._resolve_geometry(face.surface)
    for name in ("profile_range", "u_range", "v_range"):
        bound = getattr(surface, name, None)
        if bound is not None and (bound.lower is not None or bound.upper is not None):
            raise _Refused("saved chart range")
    _check_open(converter, reduced)
    _check_exact(converter, reduced)
    _check_boundary_contacts(converter, converter._trial(
        lambda: tuple(converter._wire(loop, placement) for loop in _loops(converter, face))))


def _edge(converter, coedge):
    return converter._require(coedge.edge, EdgeEntity, context=f"coedge ${coedge.index}")


def _check_open(converter, reduced):
    """The edges cut must be trees that hang on the rest of the boundary in one vertex at most."""
    root = {}

    def find(vertex):
        while root.setdefault(vertex, vertex) != vertex:
            vertex = root[vertex]
        return vertex

    for loop in reduced.loops:
        for coedge in converter._coedges(loop):
            edge = _edge(converter, coedge)
            for vertex in (edge.start_vertex.index, edge.end_vertex.index):
                root[find(vertex)] = find("boundary")
    for index, edge in sorted({coedge.edge.index: _edge(converter, coedge) for coedge in reduced.cut}.items()):
        start, end = find(edge.start_vertex.index), find(edge.end_vertex.index)
        if start == end:
            raise _Refused(f"edge ${index} closes a ring or joins two places of the boundary")
        root[start] = end


def _check_exact(converter, reduced):
    for coedge in reduced.cut:
        if not coedge.pcurve.is_null or converter._inline_curve(coedge):
            raise _Refused(f"coedge ${coedge.index} has a saved UV curve")
        if isinstance(converter.model.resolve(_edge(converter, coedge).curve), RawEntity):
            raise _Refused(f"edge ${coedge.edge.index} has no exact source curve")


def _build(converter, face, placement, reduced):
    result = converter._face_of_loops(face, placement, reduced.loops)
    if result is None:
        raise _Refused("the face is invalid without the line as well")
    return result


# ------------------------------------------------------------------ records

def _record(face, reduced):
    return {"face": face.index, "loops": list(reduced.changed),
            "edges": sorted({coedge.edge.index for coedge in reduced.cut}),
            "coedges": [coedge.index for coedge in reduced.cut], "method": METHOD}


def _reason(error):
    if isinstance(error, _Refused):
        return str(error)
    return f"{getattr(error, 'code', type(error).__name__)}: {error}"


class _Records:
    """The record lists of a converter as they are now, to undo an attempt."""

    def __init__(self, converter):
        self.converter = converter
        self.lists = {name: list(rows) for name, rows in vars(converter).items() if isinstance(rows, list)}
        self.counters = converter.pcurve_count, converter.pcurve_max_deviation

    def restore(self):
        for name, rows in self.lists.items():
            getattr(self.converter, name)[:] = rows
        self.converter.pcurve_count, self.converter.pcurve_max_deviation = self.counters

    def drop(self, spans):
        """Drop the rows of faces that are built again: ``spans`` are the marks around each first build, in that order."""
        converter = self.converter
        for (lists, (count, _)), (ends, (last, _)) in reversed(spans):
            for name, start in lists.items():
                if name not in _READ_ONCE:
                    del getattr(converter, name)[start:ends[name]]
            converter.pcurve_count -= last - count
        converter.pcurve_max_deviation = min(converter.pcurve_max_deviation, max(
            (row["max_deviation_mm"] for row in converter.pcurve_checks), default=0.))
