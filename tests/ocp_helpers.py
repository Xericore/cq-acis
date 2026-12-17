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


def box_solid(x: float, y: float, z: float):
    """``Solid.makeBox(x, y, z)`` at the origin, as a backend ``Solid``."""
    from cq_acis import _occt_shapes as occt

    return occt.Shape.cast(make_box(x, y, z))


def centred_box(x: float, y: float, z: float):
    """``Workplane("XY").box(x, y, z)``: a box centred on the origin, as a backend ``Solid``."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.gp import gp_Pnt
    from cq_acis import _occt_shapes as occt

    return occt.Shape.cast(BRepPrimAPI_MakeBox(gp_Pnt(-x / 2, -y / 2, -z / 2), x, y, z).Shape())


def centred_cylinder(height: float, radius: float):
    """``Workplane("XY").cylinder(height, radius)``: a Z cylinder centred on the origin."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
    from cq_acis import _occt_shapes as occt

    axis = gp_Ax2(gp_Pnt(0, 0, -height / 2), gp_Dir(0, 0, 1))
    return occt.Shape.cast(BRepPrimAPI_MakeCylinder(axis, radius, height).Shape())


def plate_with_hole(x: float, y: float, z: float, diameter: float):
    """``Workplane("XY").box(x, y, z).faces(">Z").workplane().hole(diameter)``: a centred
    box with a through hole of ``diameter`` on the Z axis."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    from cq_acis import _occt_shapes as occt

    tool = centred_cylinder(2 * z, diameter / 2)
    cut = BRepAlgoAPI_Cut(centred_box(x, y, z).wrapped, tool.wrapped)
    cut.Build()
    explorer = TopExp_Explorer(cut.Shape(), TopAbs_SOLID)
    solid = explorer.Current()
    explorer.Next()
    if explorer.More():
        raise ValueError("the cut made more than one solid")
    return occt.Shape.cast(solid)


def author(shape):
    """``from_cadquery(shape).model.to_model()`` for a bare-OCP solid.

    The authoring path reads the solid through the CadQuery shape methods; the
    backend's shape wrappers provide the same methods, so they stand in for
    CadQuery while the model is authored.
    """
    import sys
    import types
    from unittest import mock

    import cq_acis as a
    from cq_acis import _occt_shapes as occt

    if not isinstance(shape, occt.Shape):
        shape = occt.Shape.cast(_wrapped(shape))
    stand_in = types.ModuleType("cadquery")
    stand_in.Workplane = type("Workplane", (), {})
    stand_in.Solid, stand_in.Face = occt.Solid, occt.Face
    with mock.patch.dict(sys.modules, {"cadquery": stand_in}):
        return a.from_cadquery(shape).model.to_model()
