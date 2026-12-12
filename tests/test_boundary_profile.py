"""Tolerant topology outside the qualified ASM 22700 view: layout and checked bounds."""
from dataclasses import replace
import math
import unittest

import cq_acis as a
from cq_acis.cadquery import _Placement
from cq_acis.extensions import TolerantCoedge, TolerantEdge, TolerantVertex
from test_m4_topology import model, raw
from test_tolerant_trims import polygon_face

N = a.NULL_REF
R = a.EntityRef
T, F = b"\x0b", b"\x0a"
PLACE = _Placement(None, 1.)

VERTEX = (N, N, 1, N, -1., .01, .02, 0)
EDGE = (N, N, 0., N, 1., N, N, T, 'tangent', .01, 22800, 0)
COEDGE = (N, N, N, N, N, T, N, 0, N, 0., 1., N, 0, 'null_curve', 0)


def view(kind, values, version):
    return model([raw(0, kind, values)], version).to_native().tolerant_boundary(0)


class LayoutTests(unittest.TestCase):
    def test_layout_follows_the_save_version(self):
        # From 22500 on, and in later versions of the band, each record ends
        # with one more integer.
        for version in (22500, 22600, 22700, 22800, 22900, 23000, 23100, 23200, 23300):
            with self.subTest(version=version):
                self.assertIsInstance(view('tvertex-vertex', VERTEX, version), TolerantVertex)
                self.assertIsInstance(view('tedge-edge', replace_at(EDGE, 10, min(version, 22800)), version), TolerantEdge)
                self.assertIsInstance(view('tcoedge-coedge', COEDGE, version), TolerantCoedge)
        # 21800 to 22400 have no such field.
        for version in (21800, 22300, 22400):
            with self.subTest(version=version):
                self.assertIsInstance(view('tvertex-vertex', VERTEX[:-1], version), TolerantVertex)
                with self.assertRaises(a.AcisModelError):
                    view('tvertex-vertex', VERTEX, version)
        # Before 21800 a vertex stores one tolerance, returned as the last
        # saved scalar; 20800 has no vertex flag either.
        self.assertEqual(view('tvertex-vertex', (N, N, 1, N, .02), 21500).saved_scalars, (-1., -1., .02))
        older = view('tvertex-vertex', (N, N, N, .02), 20800)
        self.assertEqual((older.source_flag, older.saved_scalars), (0, (-1., -1., .02)))
        with self.assertRaises(a.AcisModelError):
            view('tvertex-vertex', VERTEX, 20800)
        # A save format without a tolerant layout, or outside every band.
        for version in (400, 1100, 20700):
            self.assertIsNone(view('tvertex-vertex', VERTEX, version))
        self.assertIsNone(view('vertex', (N, N, N), 22800))
        # The qualified view still reads its own version only.
        native = model([raw(0, 'tvertex-vertex', VERTEX)], 22800).to_native()
        self.assertIsNone(native.tolerant_topology(0))

    def test_plain_layout_has_no_trailing_field(self):
        self.assertEqual(view('tvertex-vertex', VERTEX[:-1], 22400).saved_scalars, (-1., .01, .02))
        self.assertEqual(view('tedge-edge', replace_at(EDGE, 10, 22400)[:-1], 22400).embedded_version, 22400)
        for tail in ((), ('null_curve',)):
            self.assertEqual(view('tcoedge-coedge', (*COEDGE[:-1], *tail), 22400).extension, 0)
        for kind, values in (('tvertex-vertex', VERTEX), ('tedge-edge', replace_at(EDGE, 10, 22400)),
                             ('tcoedge-coedge', (*COEDGE[:-1], 'curve'))):
            with self.subTest(kind=kind), self.assertRaises(a.AcisModelError):
                view(kind, values, 22400)

    def test_vertex_flags_and_scalars(self):
        for flag in (0, 1, 2):
            self.assertEqual(view('tvertex-vertex', replace_at(VERTEX, 2, flag), 23100).source_flag, flag)
        self.assertEqual(view('tvertex-vertex', (N, N, 0, N, -1., -1., .5, 0), 23100).saved_scalars, (-1., -1., .5))
        for position, value in ((2, 3), (2, -1), (4, -2.), (5, -.5), (6, math.nan), (7, -1)):
            with self.subTest(position=position, value=value), self.assertRaises(a.AcisModelError):
                view('tvertex-vertex', replace_at(VERTEX, position, value), 23100)
        # The record ends with a change counter: any non-negative integer.
        for count in (1, 5):
            self.assertIsInstance(view('tvertex-vertex', replace_at(VERTEX, 7, count), 23100), TolerantVertex)
            self.assertIsInstance(view('tedge-edge', replace_at(EDGE, 11, count), 23100), TolerantEdge)

    def test_edge_embedded_version_never_exceeds_its_container(self):
        for save, embedded in ((22800, 22800), (23200, 22100), (23100, 23100), (22700, 22601)):
            self.assertEqual(view('tedge-edge', replace_at(EDGE, 10, embedded), save).embedded_version, embedded)
        for save, embedded in ((22800, 22900), (23200, 19999), (23200, 0)):
            with self.subTest(save=save, embedded=embedded), self.assertRaises(a.AcisModelError):
                view('tedge-edge', replace_at(EDGE, 10, embedded), save)
        with self.assertRaises(a.AcisModelError):
            view('tedge-edge', replace_at(EDGE, 9, -1.), 22800)

    def test_coedge_keeps_an_attachment_and_its_extension(self):
        attached = view('tcoedge-coedge', replace_at(COEDGE, 11, R(0)), 23000)
        self.assertEqual(attached.attachment, R(0))
        self.assertIsNone(attached.inline_curve)
        self.assertIsNone(attached.inline_unqualified)
        for extension in (0, 1, 2, 3, 40):
            self.assertEqual(view('tcoedge-coedge', replace_at(COEDGE, 14, extension), 23000).extension, extension)
        for position, value in ((14, -1), (12, 2), (13, 'intcurve'), (9, 2.)):
            with self.subTest(position=position, value=value), self.assertRaises(a.AcisModelError):
                view('tcoedge-coedge', replace_at(COEDGE, position, value), 23000)

    def test_inline_curve_without_a_view_is_stepped_over_and_named(self):
        # One balanced scope and two interval bounds; its profile is not one the
        # qualified inline reader knows.
        inline = (1, 'intcurve', T, b"\x0f", 'some_int_cur', 7, b"\x0f", 1., b"\x10", 'tail', b"\x10", F, 0., F, 1.)
        values = (*COEDGE[:12], *inline, 2)
        found = view('tcoedge-coedge', values, 23100)
        self.assertIsNone(found.inline_curve)
        self.assertIsInstance(found.inline_unqualified, str)
        self.assertEqual(found.extension, 2)
        self.assertEqual(found.coedge.raw.values, values)
        for broken in ((*COEDGE[:12], *inline[:-4], 2), (*COEDGE[:12], *inline[:8], *inline[9:], 2),
                       (*COEDGE[:12], *inline), (*COEDGE[:12], *inline, 2, 0)):
            with self.assertRaises(a.AcisModelError):
                view('tcoedge-coedge', broken, 23100)

    def test_truncated_and_extended_records_are_refused(self):
        for kind, values in (('tvertex-vertex', VERTEX), ('tedge-edge', EDGE), ('tcoedge-coedge', COEDGE)):
            for length in range(len(values)):
                with self.subTest(kind=kind, length=length), self.assertRaises(a.AcisModelError):
                    view(kind, values[:length], 22800)
            with self.assertRaises(a.AcisModelError):
                view(kind, (*values, 0), 22800)


def replace_at(values, position, value):
    changed = list(values)
    changed[position] = value
    return tuple(changed)


def square(scalars, *, flag=0, version=23100, offset=.0004):
    """A four-sided face whose first corner is a tolerant vertex on ordinary edges.

    The saved point sits ``offset`` away from the corner where its two straight
    edges end.
    """
    source = polygon_face()
    entries = list(source.entities)
    entries[5] = raw(5, 'tvertex-vertex', (N, R(4), flag, R(6), *scalars, 0))
    entries[6] = replace(entries[6], location=entries[6].location + a.Vec3(0, offset, 0))
    return model(entries, version)


def with_tolerant_edge(source, saved, *, embedded=22800):
    """Turn the first edge of ``square`` and its use into tolerant records."""
    entries = list(source.entities)
    edge, coedge = entries[4], entries[3]
    entries[4] = raw(4, 'tedge-edge', (N, edge.start_vertex, edge.start_parameter, edge.end_vertex,
                                       edge.end_parameter, edge.coedge, edge.curve, T, 'tangent', saved, embedded, 0))
    entries[3] = raw(3, 'tcoedge-coedge', (N, coedge.next_coedge, coedge.previous_coedge, N, R(4), T, coedge.loop,
                                           0, N, 0., 1., N, 0, 'null_curve', 0))
    return replace(source, entities=tuple(entries))


class VertexOnOrdinaryEdgesTests(unittest.TestCase):
    def test_tight_pair_encloses_the_measured_ends_for_every_flag(self):
        from OCP.BRep import BRep_Tool
        for flag in (0, 1, 2):
            with self.subTest(flag=flag):
                source = square((-1., .0004, .000401), flag=flag)
                converter = a.CadQueryConverter(source)
                shape = converter._edge(source.entities[3], PLACE)
                record, = converter.tolerant_vertex_bounds
                self.assertEqual({item['edge'] for item in record['incident_edges']}, {4, 19})
                self.assertAlmostEqual(record['max_endpoint_deviation_mm'], .0004, places=12)
                self.assertEqual(record['tolerance_mm'], .000401)
                self.assertEqual(record['source_flag'], flag)
                # The saved point is kept; only the vertex carries the bound.
                positions = [tuple(v.Center().toTuple()) for v in shape.Vertices()]
                self.assertTrue(any(math.dist(p, (.4, .6004, 0.)) < 1e-13 for p in positions))
                self.assertLessEqual(BRep_Tool.Tolerance_s(shape.wrapped), converter.tolerance)
                self.assertEqual(source.to_native().to_model(), source)

    def test_unset_inner_scalar_leaves_the_outer_one_to_enclose_them(self):
        source = square((-1., -1., .000401))
        converter = a.CadQueryConverter(source)
        converter._edge(source.entities[3], PLACE)
        self.assertEqual(converter.tolerant_vertex_bounds[0]['tolerance_mm'], .000401)

    def test_whole_face_closes_through_the_tolerant_vertex(self):
        source = square((-1., .0004, .000401))
        converter = a.CadQueryConverter(source)
        shape = converter._face(source.entities[0], PLACE)
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Area(), 2.16, places=6)

    def test_loose_underreported_or_legacy_scalars_relax_nothing(self):
        for scalars in ((-1., .1, .100001),              # loose
                        (-1., .0001, .000101),           # an end lies beyond the inner scalar
                        (-1., .0004, .0005),             # outer scalar more than a resolution away
                        (-1., -1., .01),                 # unset inner, loose outer
                        (.0004, .0004, .000401)):        # legacy scalar set
            source = square(scalars)
            with self.subTest(scalars=scalars), self.assertRaises(a.CadQueryConversionError) as caught:
                a.CadQueryConverter(source)._edge(source.entities[3], PLACE)
            self.assertEqual(caught.exception.code, 'geometry.tolerant_endpoint_mismatch')

    def test_qualified_view_keeps_its_own_rule(self):
        # ASM 22700 is read by the qualified view; this profile does not apply to it.
        source = square((-1., .0004, .000401), flag=0, version=22700)
        with self.assertRaises(a.CadQueryConversionError) as caught:
            a.CadQueryConverter(source)._edge(source.entities[3], PLACE)
        self.assertEqual(caught.exception.code, 'geometry.tolerant_endpoint_mismatch')

    def test_bound_may_not_reach_along_an_incident_edge(self):
        # The edges are 1.2 and 1.8 long; a saved ball of radius .7 would swallow the shorter one's far end.
        source = square((-1., .7, .700001), offset=.7)
        with self.assertRaises(a.CadQueryConversionError):
            a.CadQueryConverter(source)._edge(source.entities[3], PLACE)


class VertexOnTolerantEdgesTests(unittest.TestCase):
    def test_bound_explained_by_its_tolerant_edge_is_used(self):
        for version, embedded in ((23100, 22800), (22700, 22601)):
            with self.subTest(version=version):
                source = with_tolerant_edge(square((-1., .0006, .0006), version=version, offset=.0005), .0004,
                                            embedded=embedded)
                converter = a.CadQueryConverter(source)
                shape = converter._edge(converter._require(3, a.CoedgeEntity, context='test'), PLACE)
                self.assertTrue(shape.isValid())
                record, = converter.tolerant_vertex_bounds
                self.assertEqual([item['tolerant_edge_bound_mm'] for item in record['incident_edges']
                                  if item['tolerant_edge_bound_mm'] is not None], [.0004])
                self.assertAlmostEqual(record['tolerance_mm'], .0006 + 1e-6, places=12)

    def test_factor_of_one_and_a_half_is_the_limit(self):
        # Explained: the exact end of the ordinary edge, .0005 away.
        for saved, accepted in ((.00075, True), (.000752, False), (.0004, False)):
            source = with_tolerant_edge(square((-1., saved, saved), offset=.0005), .0002)
            converter = a.CadQueryConverter(source)
            coedge = converter._require(3, a.CoedgeEntity, context='test')
            with self.subTest(saved=saved):
                if accepted:
                    converter._edge(coedge, PLACE)
                    self.assertEqual(len(converter.tolerant_vertex_bounds), 1)
                else:
                    with self.assertRaises(a.CadQueryConversionError) as caught:
                        converter._edge(coedge, PLACE)
                    self.assertEqual(caught.exception.code, 'geometry.tolerant_endpoint_mismatch')


class UnresolvedSavedPcurveTests(unittest.TestCase):
    def test_saved_uv_with_an_unresolved_support_is_left_unused(self):
        from test_tolerant_trims import SavedPcurveTests
        source = SavedPcurveTests().face_with_saved_pcurves()
        entries = list(source.entities)
        first = next(e for e in entries if isinstance(e, a.CoedgeEntity)).pcurve.index
        values = list(entries[first].values)
        # The support reference names a subtype that the record table does not hold.
        position = len(values) - 1 - values[::-1].index('ref') + 1
        values[position] = 7
        entries[first] = replace(entries[first], values=tuple(values))
        changed = replace(source, entities=tuple(entries))
        with self.assertRaisesRegex(a.AcisModelError, 'unresolved'):
            changed.to_native().spline_surface_pcurve(first, 1)
        converter = a.CadQueryConverter(changed)
        shape = converter._face(changed.entities[0], PLACE)
        self.assertTrue(shape.isValid())
        self.assertAlmostEqual(shape.Area(), 2.16, places=9)
        # The other three saved trims are still used; this one was projected.
        self.assertEqual(len(converter.saved_pcurves), 3)
        record, = converter.unresolved_saved_pcurves
        self.assertEqual(record['pcurve'], first)
        self.assertLessEqual(converter.pcurve_max_deviation, converter.tolerance)

    def test_other_saved_uv_errors_still_stop_the_face(self):
        from test_tolerant_trims import SavedPcurveTests
        source = SavedPcurveTests().face_with_saved_pcurves()
        entries = list(source.entities)
        first = next(e for e in entries if isinstance(e, a.CoedgeEntity)).pcurve.index
        values = list(entries[first].values)
        values[values.index('spline')] = 'plane'
        entries[first] = replace(entries[first], values=tuple(values))
        changed = replace(source, entities=tuple(entries))
        with self.assertRaises(a.CadQueryConversionError) as caught:
            a.CadQueryConverter(changed)._face(changed.entities[0], PLACE)
        self.assertEqual(caught.exception.code, 'geometry.saved_pcurve_unsupported')


if __name__ == '__main__':
    unittest.main()
