"""A shell that the default sewing leaves open is sewn again.

Once at the model resolution, and once at the tolerance that the source saved
with the tolerant edges that are still free.
"""
import unittest
from dataclasses import replace

import cq_acis as a
from cq_acis.cadquery import CadQueryConverter
from test_spindle_tori import button, button_volume


def coarse(model, resolution=1e-5):
    """The model with millimetres as its unit and the given resolution."""
    return replace(model, metadata=replace(model.metadata, units_mm=1., resabs=resolution))


class Sewing:
    """Stands in for ``_sew`` and records the tolerances it is asked for.

    With ``lose_face`` the default pass sews one face less, as when a split
    edge keeps a face from joining; ``closes`` says whether a later pass gets
    every face, and ``closes_from`` the smallest tolerance at which it does.
    ``free_edge_tolerance`` stands in for the tolerance of the edges that the
    default pass leaves free.
    """

    def __init__(self, converter, *, lose_face=True, closes=True, closes_from=0.,
                 free_edge_tolerance=None):
        self.lose_face = lose_face
        self.closes = closes
        self.closes_from = closes_from
        self.tolerances = []
        self.sew = converter._sew
        converter._sew = self
        if free_edge_tolerance is not None:
            converter._free_edge_tolerance = lambda result: free_edge_tolerance

    def __call__(self, built, tolerance=None):
        self.tolerances.append(tolerance)
        whole = not self.lose_face or (
            tolerance is not None and self.closes and tolerance >= self.closes_from)
        return self.sew(built if whole else built[:-1], tolerance=tolerance)


class ResewingTests(unittest.TestCase):
    def convert(self, model, **options):
        converter = CadQueryConverter(model, backend='occt')
        return converter, Sewing(converter, **options)

    def test_default_sewing_is_all_a_closed_shell_gets(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model, lose_face=False)
        shape = converter.convert_body(model.bodies()[0])
        self.assertTrue(shape.isValid())
        self.assertEqual(sewing.tolerances, [None])
        self.assertEqual(converter.resewn_shells, [])

    def test_open_result_of_a_closed_source_is_sewn_at_the_resolution(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model)
        shape = converter.convert_body(model.bodies()[0])
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), button_volume(4., 1.), places=8)
        self.assertEqual(sewing.tolerances, [None, 1e-5])
        record, = converter.resewn_shells
        self.assertEqual((record['faces'], record['tolerance_mm']), (3, 1e-5))
        # Only the faces of the pass that closed name their source faces.
        self.assertEqual(len(converter._sewn_faces), 3)
        self.assertEqual(len(converter.source_faces(shape)), 3)

    def test_first_failure_stands_when_the_second_pass_stays_open(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model, closes=False)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter.convert_body(model.bodies()[0])
        self.assertEqual(caught.exception.code, 'geometry.shell_open')
        self.assertEqual(sewing.tolerances, [None, 1e-5])
        self.assertEqual(converter.resewn_shells, [])

    def test_tolerant_edges_left_free_are_sewn_at_their_saved_tolerance(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model, closes_from=1e-3, free_edge_tolerance=4e-3)
        shape = converter.convert_body(model.bodies()[0])
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Volume(), button_volume(4., 1.), places=8)
        self.assertEqual(sewing.tolerances, [None, 1e-5, 4e-3])
        record, = converter.resewn_shells
        self.assertEqual((record['faces'], record['tolerance_mm'], record['basis']),
                         (3, 4e-3, 'tolerant_edges'))
        self.assertEqual(len(converter._sewn_faces), 3)
        self.assertEqual(len(converter.source_faces(shape)), 3)

    def test_a_pass_at_the_resolution_that_closes_is_all_that_is_tried(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model, free_edge_tolerance=4e-3)
        converter.convert_body(model.bodies()[0])
        self.assertEqual(sewing.tolerances, [None, 1e-5])
        record, = converter.resewn_shells
        self.assertNotIn('basis', record)

    def test_tolerant_pass_has_to_keep_every_face(self):
        model = coarse(button(4., 1.))
        converter, sewing = self.convert(model, closes=False, free_edge_tolerance=4e-3)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter.convert_body(model.bodies()[0])
        self.assertEqual(caught.exception.code, 'geometry.shell_open')
        self.assertEqual(sewing.tolerances, [None, 1e-5, 4e-3])
        self.assertEqual(converter.resewn_shells, [])

    def test_free_edges_without_a_larger_or_with_too_large_a_tolerance_are_not_sewn_wider(self):
        for bound in (None, 1e-7, 1e-5, 2e-2):
            with self.subTest(bound=bound):
                model = coarse(button(4., 1.))
                converter, sewing = self.convert(model, closes=False, free_edge_tolerance=bound)
                if bound is None:
                    converter._free_edge_tolerance = lambda result: None
                with self.assertRaises(a.CadQueryConversionError) as caught:
                    converter.convert_body(model.bodies()[0])
                self.assertEqual(caught.exception.code, 'geometry.shell_open')
                self.assertEqual(sewing.tolerances, [None, 1e-5])

    def test_the_tolerance_of_free_edges_is_read_from_the_sewn_result(self):
        from OCP.BRep import BRep_Builder
        from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
        from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
        from OCP.TopExp import TopExp_Explorer
        from OCP.TopoDS import TopoDS

        def sewn(faces):
            sewing = BRepBuilderAPI_Sewing()
            for face in faces:
                sewing.Add(face)
            sewing.Perform()
            return type('Sewn', (), {'wrapped': sewing.SewedShape()})()

        faces = []
        explorer = TopExp_Explorer(BRepPrimAPI_MakeBox(4., 3., 2.).Shape(), TopAbs_FACE)
        while explorer.More():
            faces.append(explorer.Current())
            explorer.Next()
        bound = CadQueryConverter._free_edge_tolerance
        self.assertIsNone(bound(sewn(faces)))            # A closed box has no free edge.
        self.assertAlmostEqual(bound(sewn(faces[:-1])), 1e-7)
        # A tolerance on an edge of the missing face's rim is the bound.
        lid = faces[-1]
        rim = TopoDS.Edge_s(TopExp_Explorer(lid, TopAbs_EDGE).Current())
        marked = []
        for face in faces[:-1]:
            edges = TopExp_Explorer(face, TopAbs_EDGE)
            while edges.More():
                edge = TopoDS.Edge_s(edges.Current())
                if edge.IsSame(rim):
                    BRep_Builder().UpdateEdge(edge, 3e-3)
                    marked.append(edge)
                edges.Next()
        self.assertTrue(marked)
        self.assertAlmostEqual(bound(sewn(faces[:-1])), 3e-3)
        # Shared by two faces again, it no longer counts.
        self.assertIsNone(bound(sewn(faces)))

    def test_resolution_at_the_default_tolerance_is_not_tried_again(self):
        model = coarse(button(4., 1.), resolution=1e-6)
        converter, sewing = self.convert(model)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter.convert_body(model.bodies()[0])
        self.assertEqual(caught.exception.code, 'geometry.shell_open')
        self.assertEqual(sewing.tolerances, [None])

    def test_source_with_a_free_edge_is_not_tried_again(self):
        model = coarse(button(4., 1.))
        # Leave the cap out of the shell: the upper rim of the band is then
        # used once, by a coedge without a partner.
        bottom, band, cap = (e for e in model.entities if isinstance(e, a.FaceEntity))
        rim = model.resolve(model.resolve(model.resolve(cap.loop).coedge).partner_coedge)
        entities = list(model.entities)
        entities[band.index] = replace(band, next_face=a.NULL_REF)
        entities[rim.index] = replace(rim, partner_coedge=a.NULL_REF)
        model = replace(model, entities=tuple(entities))
        converter, sewing = self.convert(model, lose_face=False)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            converter.convert_body(model.bodies()[0])
        self.assertEqual(caught.exception.code, 'geometry.shell_open')
        self.assertEqual(sewing.tolerances, [None])


if __name__ == '__main__':
    unittest.main()
