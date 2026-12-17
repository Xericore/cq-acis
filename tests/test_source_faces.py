"""Faces of a converted shape name the ACIS face entities they were built from."""
import dataclasses
import unittest

import cq_acis as a
from cq_acis import _occt_shapes as occt
from ocp_helpers import author, centred_box, centred_cylinder, make_box, plate_with_hole
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder, GeomAbs_Plane
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp
from OCP.TopoDS import TopoDS
from OCP.TopTools import TopTools_IndexedMapOfShape

BACKENDS = ('occt',)


def plate():
    return plate_with_hole(40, 30, 12, 7)


def shifted(value, offset):
    """``value`` with every entity reference and record index moved by ``offset``."""
    if isinstance(value, a.EntityRef):
        return value if value.is_null else a.EntityRef(value.index + offset)
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        changes = {f.name: shifted(getattr(value, f.name), offset)
                   for f in dataclasses.fields(value)}
        if isinstance(value, a.RawEntity):
            changes['index'] = value.index + offset
        return dataclasses.replace(value, **changes)
    if isinstance(value, tuple):
        return tuple(shifted(item, offset) for item in value)
    return value


def hollow(outer, void):
    """The model of ``outer`` with the shell of ``void`` as a second shell of its lump."""
    model = author(outer)
    inner = author(void)
    offset = len(model.entities)
    entities = list(model.entities) + [shifted(e, offset) for e in inner.entities]
    lump = next(e for e in model.entities if isinstance(e, a.LumpEntity))
    shell = next(e for e in model.entities if isinstance(e, a.ShellEntity))
    added = next(e for e in entities[offset:] if isinstance(e, a.ShellEntity))
    entities[shell.index] = dataclasses.replace(shell, next_shell=a.EntityRef(added.index))
    entities[added.index] = dataclasses.replace(added, lump=a.EntityRef(lump.index))
    return dataclasses.replace(model, entities=tuple(entities)), offset


def faces_of(shape):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(getattr(shape, 'wrapped', shape), TopAbs_FACE, found)
    return [TopoDS.Face_s(found.FindKey(i)) for i in range(1, found.Extent() + 1)]


class SourceFaceTests(unittest.TestCase):
    def test_every_face_names_its_source(self):
        model = author(plate())
        body = next(e for e in model.entities if isinstance(e, a.BodyEntity))
        sources = {e.index: e for e in model.entities if isinstance(e, a.FaceEntity)}
        for backend in BACKENDS:
            converter = a.CadQueryConverter(model, backend=backend)
            solid = converter.convert_body(body)
            found = converter.source_faces(solid)
            faces = faces_of(solid)
            # one source face per converted face, each used once
            self.assertEqual(sorted(found), list(range(1, len(faces) + 1)))
            self.assertEqual(sorted(found.values()), sorted(sources))
            for position, face in enumerate(faces, start=1):
                surface = model.entities[sources[found[position]].surface.index]
                kind = BRepAdaptor_Surface(face).GetType()
                if isinstance(surface, a.PlaneSurfaceEntity):
                    self.assertEqual(kind, GeomAbs_Plane)
                    # the plane of the source face holds the centre of the converted one
                    centre = occt.Face(face).Center()
                    offset = (centre.x / 10 - surface.origin.x) * surface.normal.x \
                        + (centre.y / 10 - surface.origin.y) * surface.normal.y \
                        + (centre.z / 10 - surface.origin.z) * surface.normal.z
                    self.assertAlmostEqual(offset, 0., delta=1e-9)
                else:
                    self.assertIsInstance(surface, a.ConeSurfaceEntity)
                    self.assertEqual(kind, GeomAbs_Cylinder)

    def test_faces_of_a_void_shell_keep_their_source(self):
        # Adding a void shell fixes orientations, which rebuilds the round
        # face of the void; the face still names its source.
        box = centred_box(40, 30, 20)
        void = centred_cylinder(8, 5)
        model, offset = hollow(box, void)
        body = next(e for e in model.entities if isinstance(e, a.BodyEntity))
        for backend in BACKENDS:
            converter = a.CadQueryConverter(model, backend=backend)
            solid = converter.convert_body(body)
            self.assertEqual(len(solid.Shells()), 2)
            self.assertAlmostEqual(solid.Volume(), box.Volume() - void.Volume(), delta=1e-6)
            faces = faces_of(solid)
            found = converter.source_faces(solid)
            self.assertEqual(sorted(found), list(range(1, len(faces) + 1)))
            self.assertEqual(len(set(found.values())), len(faces))
            round_faces = [position for position, face in enumerate(faces, start=1)
                           if BRepAdaptor_Surface(face).GetType() == GeomAbs_Cylinder]
            self.assertEqual(len(round_faces), 1)
            source = model.entities[found[round_faces[0]]]
            self.assertGreaterEqual(source.index, offset)
            self.assertIsInstance(model.entities[source.surface.index], a.ConeSurfaceEntity)

    def test_the_wrapped_shape_and_another_converter(self):
        model = author(plate())
        body = next(e for e in model.entities if isinstance(e, a.BodyEntity))
        converter = a.CadQueryConverter(model, backend='occt')
        solid = converter.convert_body(body)
        self.assertEqual(converter.source_faces(solid.wrapped), converter.source_faces(solid))
        # a shape that this converter did not build has no source faces
        other = a.CadQueryConverter(model, backend='occt')
        self.assertEqual(other.source_faces(solid), {})
        self.assertEqual(converter.source_faces(make_box(1, 2, 3)), {})


if __name__ == '__main__':
    unittest.main()
