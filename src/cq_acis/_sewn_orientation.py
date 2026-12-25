"""Make the solid of a shell without turning a right shell inside out.

``ShapeFix_Solid`` asks whether the point at infinity lies inside the shell and turns the shell around if it does. It
decides with one line through a point of the first face. When the parameter box of that face is too small, for example
because its edge uses a periodic spline over the start of its knots, the line misses the face and the answer is wrong.

The source stores for every face on which side the material is. A closed and consistently oriented shell that kept every
face as it was built therefore needs no such answer. The shell is used as it was sewn when

* the kernel turned it. Any other solid is returned as the kernel made it, without further work;
* every face still has the orientation it was built with, traced by its surface. When sewing turned a face, or a face
  cannot be traced, the source no longer says which side is right;
* it encloses a positive volume as sewn, so the turned solid has the negative of it. A source shell that is stored inside
  out encloses a negative volume, and there the kernel is right to turn it.

The volume uses the same parameter box and can be off by some percent. Only its sign counts, and only next to the second
condition. Any doubt or error leaves the solid of the kernel.
"""

from __future__ import annotations

import math

from ._nonmanifold_split import _volume
from ._paired_rings import traced_faces


def solid_of_shell(cq, shell, built):
    """``(solid, whether the shell was used as sewn although the kernel turned it)``.

    ``built`` are the converted faces of the source shell with their source index; ``shell`` can hold a part of them.
    """
    solid = cq.Solid.makeSolid(shell)
    try:
        if _turned(shell, solid) and _as_built(built, shell) and 0 < _volume(shell.wrapped) < math.inf:
            return _solid_as_sewn(cq, shell), True
    except Exception:  # OCP raises unrelated Standard_* classes.
        pass
    return solid, False


def _turned(shell, solid) -> bool:
    """Whether ``solid`` holds exactly ``shell``, the other way round."""
    made, = solid.Shells()
    return made.wrapped.IsEqual(shell.wrapped.Reversed())


def _as_built(built, shell) -> bool:
    return all(origin is not None and origin[1] == face.Orientation() for face, origin in traced_faces(built, shell))


def _solid_as_sewn(cq, shell):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Solid
    builder, solid = BRep_Builder(), TopoDS_Solid()
    builder.MakeSolid(solid)
    builder.Add(solid, shell.wrapped)
    return cq.Solid(solid)
