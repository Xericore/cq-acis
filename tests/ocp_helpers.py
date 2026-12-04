"""Bare-OCP measurements used by the tests, so that no test needs CadQuery.

Each helper reproduces the CadQuery shape method named in its docstring with
the same OCCT calls, so assertions keep their meaning and tolerances.
"""
from __future__ import annotations

from typing import NamedTuple


class Vec(NamedTuple):
    x: float
    y: float
    z: float


def _wrapped(shape):
    return getattr(shape, "wrapped", shape)


def make_box(x: float, y: float, z: float):
    """``Solid.makeBox(x, y, z)`` at the origin, as a ``TopoDS_Shape``."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox

    return BRepPrimAPI_MakeBox(x, y, z).Shape()


def edge_length(edge) -> float:
    """``Edge.Length()``: the arc length of the edge's adaptor curve."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.GCPnts import GCPnts_AbscissaPoint

    return GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(_wrapped(edge)))


def face_normal_at(face, u=None, v=None, *, location=None):
    """``Face.normalAt``: the face-oriented unit normal and the surface point.

    With ``u`` and ``v`` they are the surface parameters; with ``location`` the
    point is projected onto the face's surface; otherwise the centre of the
    face's UV bounds is used. Returns ``(normal, point)``.
    """
    from OCP.BRep import BRep_Tool
    from OCP.BRepGProp import BRepGProp_Face
    from OCP.BRepTools import BRepTools
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
    from OCP.gp import gp_Pnt, gp_Vec

    shape = _wrapped(face)
    if location is not None:
        projector = GeomAPI_ProjectPointOnSurf(gp_Pnt(*location), BRep_Tool.Surface_s(shape))
        u, v = projector.LowerDistanceParameters()
    elif u is None or v is None:
        u0, u1, v0, v1 = BRepTools.UVBounds_s(shape)
        u, v = 0.5 * (u0 + u1), 0.5 * (v0 + v1)
    point, normal = gp_Pnt(), gp_Vec()
    BRepGProp_Face(shape).Normal(u, v, point, normal)
    normal = normal.Normalized()
    return Vec(normal.X(), normal.Y(), normal.Z()), Vec(point.X(), point.Y(), point.Z())


def step_round_trip(shape, path: str) -> list:
    """Write ``shape`` to STEP and read every root back, as exported/imported in millimetres."""
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Interface import Interface_Static
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer

    writer = STEPControl_Writer()
    Interface_Static.SetIVal_s("write.surfacecurve.mode", 1)
    Interface_Static.SetIVal_s("write.precision.mode", 0)
    Interface_Static.SetCVal_s("xstep.cascade.unit", "MM")
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    writer.Transfer(_wrapped(shape), STEPControl_AsIs)
    if writer.Write(path) != IFSelect_RetDone:
        raise ValueError("STEP file could not be written")
    reader = STEPControl_Reader()
    if reader.ReadFile(path) != IFSelect_RetDone:
        raise ValueError("STEP file could not be loaded")
    for i in range(reader.NbRootsForTransfer()):
        reader.TransferRoot(i + 1)
    return [reader.Shape(i + 1) for i in range(reader.NbShapes())]
