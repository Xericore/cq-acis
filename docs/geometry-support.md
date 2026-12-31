# Geometry support and limitations

Parsing and conversion have different scopes. A record can be retained or
decoded without being convertible to a CadQuery shape. Unsupported referenced
geometry raises `CadQueryConversionError`; it is not silently replaced with a
sampled surface or returned as a partially successful solid. The one derived
representation is the B-spline fit that ASM itself saved beside a procedural
curve or surface; see [stored approximations](#stored-b-spline-approximations).

## Supported geometry

| Geometry | Conversion scope |
| --- | --- |
| Lines, circles, ellipses, and planes | Supported analytic boundaries and planar faces |
| Cylinders | Circular and elliptical cylinders |
| Circular cones | Supported trims, including a complete circular rim with a verifiable apex |
| Elliptical cones | Two complete coaxial elliptic sections on the positive nappe, with aligned axes and the same minor/major ratio in `(0, 1)` |
| Spheres | Closed loopless spheres, qualified periodic bands, complete circular boundaries, trims that meet at a pole, and one loop around the source pole as described [below](#a-sphere-face-around-the-source-pole-unreleased); intersecting holes and non-circular cuts are unsupported |
| Tori | Regular ring tori, including closed loopless faces and qualified periodic bands; the outer branch of horn and spindle tori as described [below](#singular-points-of-analytic-supports-unreleased) |
| Explicit NURBS | Experimental clamped, nonperiodic curves and surfaces in the profiles below; the splines of text records as described in [SAT/SMT text support](sat-support.md#splines) |
| Procedural curves and surfaces | The saved B-spline fit, as derived geometry within its saved fit tolerance |
| Tolerant topology and finite UV trims | Selected profiles described in [tolerant trims](tolerant-trims.md) |

Placements must be similarity transforms; general nonuniform scale and shear
are unsupported. Loopless sphere/torus faces with finite saved ranges are
rejected. General null-curve edges and multi-edge null loops are unsupported.

## The side of a face on a sphere or a torus

The normal of a sphere points away from its centre, and the normal of a torus
away from its spine, for a positive (minor) radius; a negative radius turns it
round. A face is reversed against that normal by its own sense. The chart flag
of the record (`reverse_v`, kept as `reversed` on the entity) turns the
direction of a parameter of the saved chart and nothing else.

Up to 0.4.7 the converter read that flag as a third reversal. This did not
matter for a face bounded by ordinary trims, but a band between two complete
circles and a cap inside one complete circle were chosen from the wrong side:
the rest of the tube or of the ball was built instead, which closed into a
solid with a wrong volume, or was refused (`periodic band has an empty or
ambiguous domain`) on the outer branch of a spindle torus. Since 0.4.8 the flag
has no part in the side of a face. A model without such a flag converts to the
same shape as before.

## A sphere face around the source pole (unreleased)

A face that holds a pole of its sphere, but whose loop has no trim through it, is
usually invalid on the source chart. Only then is it built again on another chart
of the same sphere, with unchanged boundary curves. (Not covered: a face larger
than a hemisphere can pass on the source chart with a negative area.) `sphere_chart_faces` records the
chart and its `kind`, `sphere_chart_refusals` the reasons against it. *m* is the
mean direction of the boundary.

- The boundary stays within 80 degrees of *m*: the face that holds *m* (`cap`) has
  both poles and the seam outside, at least 10 degrees off the boundary. The face
  on the other side (`cap_complement`) carries one pole and a seam.
- The boundary reaches farther, as that of a quarter sphere between two half
  circles does (`patch`): the chart is chosen by its measured distance, which must
  be at least the same 10 degrees along the whole curves (`clearance_deg`). The
  boundary must run once around *m*. The new face must have the area that the 3D
  source loop encloses (`loop_area_mm2`) and lie to the left of every source edge,
  seen from the source normal.

A wide boundary stays refused when no chart keeps both poles and the seam outside
the face and 10 degrees off: there must be room for half a great circle beside the
face. Between two half circles there is none from an opening of about 160 degrees
on.

## Singular points of analytic supports (unreleased)

A sphere maps a whole iso-segment of its chart to each pole. Two trims that end
at the same source vertex on a pole therefore keep distinct UV ends although
they meet in 3D at the model resolution. That join is closed with a degenerated
edge instead of being treated as a tolerant gap; it is recorded in
`degenerate_edges` with the method `singular_point_of_source_support`. The two
trims must name the same source vertex, and the UV segment between their ends
must collapse to a point while its neighbouring iso-segments do not. A face
whose interior contains a pole without a trim through it is not built this way.

A torus whose tube radius is at least its positive major radius meets its own
axis ("apple"; "horn" when the radii are equal). The source surface is the outer
branch only. It is built as a chart of its own: periodic around the axis and
bounded by the two latitudes where the tube meets the axis, so a boundary can
never be closed the other way round the tube. Such a face is trimmed by its 3D
curves; a saved UV curve on this surface is not qualified. The finished face
must stay between those latitudes and cannot be larger than the complete band
between its own extreme latitudes, otherwise conversion fails with
`geometry.singular_torus_unsupported`. Accepted faces are listed in
`spindle_torus_faces`. A negative tube radius only reverses the surface sense.
A negative major radius (the inner branch, "lemon") stays unsupported, as does
a face whose interior contains an axis point.

OCCT represents the surface as a toroidal surface with a tube wider than its
ring, restricted in latitude. Other kernels and exchange formats can require a
different representation of such a surface.

## Qualified cylinder seams and shell closure (unreleased)

A circular cylinder with two oppositely winding boundaries may need an explicit
OCCT chart seam. The additional profile accepts ordinary circular/linear edges
with generated linear UV curves and no finite saved chart bounds. It verifies
the unchanged cylinder, every source 3D curve, oriented trim coverage (including
periodic splits), retained source vertices, both seam uses, and curve-on-surface
deviation at the original model precision. It does not apply general face healing
or reinterpret saved/tolerant pcurves. A kernel repair that reverses source
traversal is rejected. Under a mirroring placement a band that looks away from
the axis qualifies only between two complete ordinary sections: the mirror turns
both rims against the surface normal, and they are turned back together before
the seam is added.
`periodic_seam_faces` records the source face, loops, edges and validation bounds.

The UV curve of a generator or of a circular section is a straight line of the
chart, and OCCT stores it as one only when the edge lies exactly as the cylinder
has it. A cylinder saved with its axis a part in a billion off its generators,
or with oblique sections far from the origin, gets fitted UV curves instead.
Since 0.4.9 such a curve is taken as the line when none of its points leaves the
chord between its ends, at the same fraction of its interval, by more than the
roundoff of the chart (the model resolution as an angle at the radius of the
cylinder, and as a length along it), and a boundary is taken to wind once when
the turn summed from the ends of its UV curves is a full turn within that
roundoff. Earlier releases compared the turn at 1e-10 rad and wanted a stored
line, and reported the face as `geometry.face_invalid`. The checks of the seam
are unchanged. A face only these allowances admit is recorded with
`fitted_uv_curves: true`; when its seam does not verify, the face is left to the
other constructions, as before, instead of raising.

Sewn shells are checked for actual edge incidence, closure and orientation before
the OCCT `Closed` flag is set. An unset flag alone no longer rejects a closed
shell; a genuinely open shell is rejected even if its flag is already true.
`shell_closure_checks` records the original flag and the checked component.
Open auxiliary bodies are not omitted or promoted to solids. A valid primary
body therefore does not by itself make complete-file conversion successful.

Sewing one face returns the face, not a shell. A sphere or torus without a loop
is kept in a shell of its own, and since 0.4.9 so is a single face whose loops
use every edge twice: a ring bounded by its own two seams, as a revolved closed
profile on a spline surface is saved. The same incidence, closure and
orientation checks apply. A single face with a free edge stays
`geometry.sewing_no_shell`.

A cylinder or cone band between two full circles is cut from its surface at the
heights of the two circles, so an isocircle replaces each source circle.
`pcurve_checks` holds one row per rim with the largest distance measured between
the unchanged source circle and that isocircle, and the model resolution as its
limit. A rim whose check does not finish has no row.

A rim can be tilted against the axis by so little that its circle still lies on
the cylinder. On a circular cylinder the level cut replaces such a rim only when
it stays within the model resolution of it, measured at nine points. Otherwise
the face keeps both source circles and gets a chart seam, as with larger tilts,
because a plane or a torus bend beside it keeps them too and the shell would stay
open. A cone or a coaxial torus band beside it is cut level itself, so a shell in
which one shares such a rim with the cylinder stays open. On a cone or an elliptic
cylinder
the band is cut level while the height of a rim varies by up to ten times the
model resolution; its row can then report a deviation above the limit. A rim
beyond that is refused.

A circular cylinder or cone band with holes gets its seam on a generator that
keeps clear of every source vertex and every hole. Holes at different heights
can together cover the full turn, so that no such generator exists. Only then
the seam crosses holes: it keeps clear of every source vertex and of both
turning points of every hole, and it must cross a hole exactly twice. Each
crossed hole adds one seam piece and becomes part of the outer wire. The checks
of the seam apply to every piece. In addition the boundary loops must not touch,
and the area of the face must equal the area computed from the 3D source loops.
`periodic_seam_faces` then records `holes_on_the_seam`, the number of
`seam_edges` and `source_loop_area_mm2`. When the widest gap that is left would
cross a hole more than twice, the face is refused.

A cutout can touch a rim of such a band in one vertex, and the source then stores
the cutout in the loop of the rim. Where the two are tangent, the seamed face is
often refused, because the kernel's wire check depends on rounding there. Only
after that refusal the closed parts of the loop are taken as loops of their own,
with the same edges and vertices: the part that winds around the axis is the rim,
the others are holes that the seam has to miss. All conditions and checks above
apply, the loops as stored must not overlap or touch each other, and the area must
be that of the 3D source loops. In the seamed face no two edges may meet outside a
common vertex as far as the kernel's check can tell (it can miss a crossing of about
0.001 mm), also when they belong to two loops. A valid default cut is kept. A loop
that uses an edge twice, falls apart in more than one way or crosses itself is not
built from its closed parts. `periodic_seam_faces` then records the
`contact_points` and `loops_as_stored_refused`, the first refusal.

## Sewing at the model resolution (unreleased)

Faces are sewn at OCCT's default tolerance, 1e-6 mm. The repair of a face on a
stored fit can split one of its edges, and the halves then differ from the whole
edge of the neighbouring face by about that much. When the sewn shell is open
(`geometry.shell_open`), the model resolution is larger than the default
tolerance, and no edge of the source shell is free (every coedge has a partner),
the same faces are sewn once more at the model resolution. The result passes the
same incidence, closure and orientation checks, and `resewn_shells` records the
source shell, its number of faces and the tolerance. If the second pass does not
close the shell either, the first failure is reported. A shell that the default
pass closes is never sewn again.

Since 0.4.10 a third pass follows for tolerant edges. A tolerant edge carries
the tolerance that the source saved with it, and its two faces can differ by
that much along it: one face can use the edge whole where the other uses it in
two parts. When the shell is still open and the edges that are left free carry
a tolerance above the model resolution, the same faces are sewn once more at
the largest tolerance of those free edges, up to 0.01 mm. The pass has to keep
every face, and its result passes the same incidence, closure and orientation
checks. `resewn_shells` then records `basis: "tolerant_edges"` with the
tolerance. A source shell with a free edge is never sewn wider, and a larger
saved tolerance is not used.

## Edges that sewing leaves without their range flag (unreleased)

Sewing merges the edges of two faces and lets the kernel confirm that the curves of
the merged edge share one parameter range and run together. For a B-spline UV curve
that is only C0, such as a line and an arc in one curve, the kernel can raise an
exception when a knot is zero, for example at the end of the range. Sewing goes on
and marks the edge as confirmed, but not its range. The validity check refuses that
pair of flags whatever the geometry is, and with it the whole shell.

Only for a shell that was refused as invalid, the missing flag is set when it is
true for every such edge: each UV curve has exactly the range of the 3D curve, and
stays within 0.000001 mm of it, the default sewing tolerance, or within the edge's own
tolerance if that is smaller. A larger tolerance of the edge does not count, because
sewing raises it to the distance it measured when the curves run at different speeds.
The distance is measured at every knot of the curves and of the surface and at 21
points between two of them, because the kernel's 23 points for the whole edge can miss
a kink. No curve, range or tolerance changes, and the shell has to pass the same
checks as before. Otherwise it is left as it was sewn and stays refused.
`same_range_edges` records the source shell and, for each edge, the largest distance
and the limit.

## Holes that touch the boundary of their face (unreleased)

A hole can touch the outer boundary of its face, or another hole, in one point,
and the source can store both as one loop that passes the shared vertex twice.
Where the curves are tangent there, the kernel's wire check depends on rounding
and on the edge listed first, and it can call a right face or a closed and
oriented shell invalid. Only after such a refusal, each closed part of the loop
gets a wire of its own with the same edges, curves, vertices and tolerances, and
the faces of a shell are sewn once more. The rebuilt face has to be valid with the
same area, and the shell passes the same checks as before. A slit, a loop that
crosses itself, or one that falls apart in more than one way, is left as it is.
`touching_wire_faces` records the source face, the number of wires, the contact
points and, when the shell was refused, the shell. If the second
attempt is refused too, the first refusal is reported, with the second one as
its cause.

## Edges on which four faces meet (unreleased)

Two bodies that touch along an edge, or one body that touches itself there, can
be stored as one shell whose edge has four coedges. Sewing joins the four
coincident edges two by two by distance alone. It can join two coedges of the
same sense: the shell is then refused for its orientation, or one of the bodies
is turned inside out and the volume is wrong. Only when a sewn shell has such a
pair, the faces are sewn once more with the pairs that the source ring gives.
The two faces around the same material are joined if that leaves one shell;
otherwise the bodies only touch, and the two faces around the same void are
joined. The checks of the shell are the same as before. `paired_ring_shells`
records the source shell, its edges and the joined faces. If the second shell
is refused, `paired_ring_refusals` records the reason, and the first shell
stands with its own verdict. An edge that one face uses twice, or that has more
than four coedges, is left as it is.

## Edges that a boundary walks out and straight back (unreleased)

Where another part of the body touches a face along a line, the source can store
that line in the loops of the touched face: as a loop of its own, or as a spur in
a loop. A slit that ends inside a face has the same form. The two coedges use one
edge in opposite senses directly after each other and enclose nothing. The kernel
refuses many such wires. Where it accepts one, sewing can join a free edge of the
line with the wrong coedge.

Only for a face that every other construction leaves invalid, and for a shell that
was refused although all its faces were built, the face is built again without the
line, by the same constructions and checks. In a refused shell this is done for
lines on an edge with more than two coedges, and the new face has to have the area,
the points and the normals of the first one. The line is left out only when

- it is open: no closed edge, no ring of edges, and not tied to the boundary at
  both ends;
- it stays clear of every other loop of the face and overlaps no other edge in
  part;
- its edges have exact source curves and its coedges no saved UV curve;
- the surface has no saved chart range and the placement does not mirror.

A plane, cylinder or cone without another loop has no region and stays refused; a
sphere or torus without another loop is the whole surface. If the second attempt is
refused too, the first refusal is reported. `retraced_edge_faces` records the
source face, loops, edges and coedges that were left out, `retraced_edge_refusals`
the reasons against it. The coedge rings of the source still count the line.

A mesh of such a face has no nodes on the line. Where another body of the shell
touches the face there, its own mesh has them, and a consumer that joins the
meshes of both bodies finds no common edge. `contact_edges` in the record names
these lines: edges whose other two coedges belong to one other body of the shell.
With `CadQueryConverter(keep_contact_lines=True)` the face keeps them as internal
edges, and `internal_edges` names them. Each lies in a wire of its own with its
exact source curve. A line that hangs on the boundary ends in the vertex there.
The face has to be valid with its lines and keep its area; the boundary wires and
the side stay as they are. The chart seam of a cylinder or cone is placed clear of
every line. When one line of a face cannot be kept, for example because no place
is left for the seam, the face is built without all of them and
`retraced_edge_refusals` says why. `faces_with_contact_lines` names the faces of
the converted shape that hold such a line.

The option is off by default, because it has a drawback: an exchange format can
drop internal edges, STEP among them. A mesher can also report the wire of an
internal edge as open, which it is.

## Shells that the kernel turns inside out (unreleased)

The kernel decides with one line through the first face of a shell on which side
its material is, and turns the shell when it finds the inside to be outside. The
line can miss that face when the kernel computes its parameter box too small, as
for a plane face whose edge uses a periodic spline over the start of its knots.
A right shell is then turned inside out and the solid has a negative volume. The
source stores the material side of every face. The shell is therefore used as it
was sewn when the kernel turned it, every face still has the orientation it was
built with, and it encloses a positive volume. A shell that the source stores
inside out encloses a negative volume and is turned as before. When sewing turned
a face, or a face cannot be traced to its source, the kernel decides as before,
and so it does for a lump with cavities. `shells_as_sewn` records the source
shell and its number of faces.

## Oblique cylinder sections and paired generator loops (unreleased)

Two disjoint, complete elliptic plane sections of a circular cylinder can bound
an oblique band. Projected ellipse axes must form the original radius circle;
the difference between the two sinusoidal height functions must be strictly
positive over the full period. Every source trim interval, curve, vertex and
orientation is checked after adding the chart seam. Generated UV curves are
checked at the source model precision. If the kernel reverses every physical
boundary together, the complete face sense is restored before verification;
individual reversals or changed curves are rejected.

A circular cylinder can also end in a mitre formed by partial ellipses on
different planes. Each elliptic arc must lie on the cylinder and meet its
saved endpoints. The two winding rims must stay apart over their trimmed
edges. The converted face retains the cylinder, the elliptic arcs, and any
straight generator segments in the rims.

A second profile accepts two complete coaxial circular rims and ordinary paired
straight-edge loops on one interior cylinder generator. The source edges become
segments of the chart seam, with two opposite uses each. Connecting seam segments
are added between them, and the circular rims are subdivided at their saved
vertices. This keeps all source 3D lines, intervals and vertices in the face and
through STEP roundtrips. The generated chart may rotate, but the physical
cylinder remains unchanged. `cylinder_slit_faces` records the original loop,
edge and coedge mapping, seam segments and measured errors.

Overlapping or touching trims, inconsistent rim senses, different generators,
mismatching saved endpoints/parameter clocks, finite saved charts, saved pcurves
and mirrored paired-loop placements are not admitted by this profile. No source
loop is dropped or converted into a STEP-invisible internal edge. These checks
qualify individual faces; other unsupported curves and surfaces can still stop
complete-part conversion.

## Planar faces within the model resolution (unreleased)

The kernel accepts a set of wires as planar at the tolerance of its own edges,
which is tighter than the resolution of a saved model. A boundary that the
source kernel kept on its plane only within `resabs` was therefore rejected
with "could not build the planar face". Such a face is now built on its stored
plane. The plane and every source 3D curve are unchanged; the edges take the
measured deviation as their tolerance. Every wire must be closed and every
boundary point must lie within the model `resabs` of the stored plane,
otherwise the same error is raised as before. A face that the usual
construction builds is not affected. `plane_resolution_faces` records the
source face and the measured deviation.

Since 0.4.10 an edge of such a face that has no curve on the plane and leaves
the plane by more than its own tolerance takes the model resolution as its
tolerance, with its vertices. Earlier releases left such an edge at the
kernel's default tolerance, and the face failed the validity check.

## Boundaries without a saved UV curve (0.4.10)

A boundary that the model saves without a UV curve gets one from OCCT's
projector, and the curve has to stay within the model resolution of the 3D
boundary at equal parameters. Two cases are now handled before and after the
projector. The limit is the same in both, and the 3D curves do not change.

*A boundary along one parameter of a spline surface.* The ends of the boundary
are inverted on the surface. When they share one parameter, the straight line
of the chart between them, linear in the 3D parameter, is taken as the UV curve
if it passes the deviation check, and the projector is not called. An end on
the closing parameter of a closed surface, an end outside the surface or the
saved chart of the face, and every boundary whose line misses the limit are
left to the projector as before. Faces of spline surfaces bounded by their own
parameter lines convert in a fraction of the time.

*A projected curve that misses the limit.* The projector approximates, and its
curve can be further from a boundary than the boundary is from the surface: a
stored fit of an intersection within 1e-7 mm of a cylinder could be turned
down with `geometry.pcurve_mismatch` at 1e-5 mm. Such a boundary is now
sampled. For a spline boundary the UV curve is a cubic through the surface
parameters of points of each knot span and their derivatives, which follow
from the derivative of the 3D curve and the partials of the surface, so the
knots of low continuity of a stored fit are followed; evenly spaced samples
are the fallback. A sampled curve replaces the projected one only when it
holds the limit, and inside the saved chart where the face has one. A boundary
that is off its surface by more than the limit is turned down as before.

## Edges at a tolerant vertex within the model resolution (0.4.10)

The curve of an edge at a tolerant vertex ends where the source kernel left
it. Earlier releases put that end on the saved vertex only when it was further
away than the model resolution. An end that is closer than that, and further
than the 1e-7 mm at which OCCT takes two points for one, left the edges that
meet at the vertex apart, and their loop failed with "wire is not closed" or
"could not assemble the wire". Such an end is now put on the saved vertex as
well, with the bound of the vertex as its tolerance. The curves and their trim
intervals are unchanged, and an end beyond its checked bound is an error as
before.

## Explicit NURBS profiles

- **SAT 700:** direct `exactsur` surfaces with `nubs` or `nurbs`, open clamped
  U/V directions, and no extra fields are decoded when the file is read. Other
  text spline records stay raw and are resolved at conversion; see
  [SAT/SMT text support](sat-support.md#splines).
- **ASM (every accepted save version):** forward explicit `exact_int_cur`
  curves and `exact_spl_sur` surfaces, including qualified subtype references.
  The profile was observed on ASM 22700 records with embedded subtype version
  22601; since 0.4.0 it is admitted for every accepted save version, provided
  the embedded version does not exceed the container's save version
  (22000, 22220, 22502 and 22601 have been observed). The admitted profile
  requires open clamped splines, no singularities, zero fit tolerance, and the
  supported default record fields; a record that does not match stays raw.
  Curves require saved edge parameters and null support surfaces/pcurves.
  Surface bounds may be unbounded or a supported [finite UV domain](tolerant-trims.md).

Spline weights must be positive. The supported degree range is 1–16, with at
most 4,096 knot entries per direction, 65,536 expanded knots per direction, and
one million surface poles. Reversed or periodic exact spline profiles remain
unsupported. Sweeps, blends and other procedural geometry are never evaluated;
they convert only through their stored fit, described next.

## Stored B-spline approximations

ASM saves a fitted `bs3` curve or surface, with its fit tolerance, beside the
procedural definition of intersection curves (`int_int_cur`, `blend_int_cur`,
`par_int_cur`, `offset_int_cur`, ...) and spline surfaces (`rb_blend_spl_sur`,
`rot_spl_sur`, `sweep_sur`, `cl_loft_spl_sur`, ...). Since 0.4.1 the converter
uses that fit when a boundary curve or a face support is such a record, for
every accepted ASM save version, directly or through a subtype reference.
Since 0.4.8 the same holds for text records of every save format, where the
subtypes have the names of their family (`surfintcur`, `parcur`, `bldcur`,
`sumsur`, `rbblnsur`, ...). A text fit that is saved with a tolerance below the
model `resabs` is held to `resabs`.

- The fit is **derived geometry**. It differs from the source by up to the saved
  fit tolerance, typically 10⁻³ to 10⁻² mm. Exact geometry is never replaced
  by a fit, and the parsed model is unchanged: the record stays a `RawEntity`.
- Every use is listed in `CadQueryConverter.approximations` with the entity,
  subtype, fit tolerance and the code `geometry.approximated_from_stored_spline`.
  A converted body that depends on a fit is not exact; report it as such.
- The fit tolerance widens only the checks of the edges and faces that depend on
  the fit: endpoint agreement with the source vertices, curve-on-surface
  deviation of the projected trims, and UV joins at a shared vertex. Edges on a
  fitted curve are built on the source vertex positions with that tolerance.
- A fit saved as periodic keeps its periodic chart, so trims may cross its seam.
  A fitted face support keeps its whole knot domain; its saved UV subdomain is
  not applied because the boundaries meet it only within the fit tolerance.
- A face on a periodic support whose two boundaries wind around it, at least
  one of them fitted, has no seam edge in the source. `ShapeFix_Face` adds the
  chart seam and splits the fitted boundary there; the result is accepted only
  as one valid face whose boundary pieces lie on the unchanged source curves,
  and is recorded in `approximated_face_repairs`. The seam lies at the origin of
  the chart. When a hole has a vertex there, it hangs on the seam by that one
  vertex: the face is valid, but a tessellation can join the two sides of the
  seam at it. The source indices of such faces are in `pinched_seam_faces`. A
  caller that cannot tessellate the result can convert again with
  `avoid_pinched_seams=True`: these faces then get the seam clear of every hole
  described above, recorded in `periodic_seam_faces`, or keep the repair when
  that seam does not qualify.
- A record without a stored fit (`nullbs`, as helical thread curves and surfaces
  are saved) stays unsupported. A fit whose layout is not understood is recorded
  in `approximation_failures` and the record stays unsupported.

Since 0.4.2:

- A fitted support that collapses to a point (a blend running out to a point)
  gets a degenerated edge where consecutive boundary edges meet at that point
  with a UV gap, and a cone face whose source loop at the apex has no curve,
  next to a fitted rim, gets the degenerated apex edge. Both are recorded in
  `degenerate_edges`.
- Exact boundaries of a fitted support are accepted within twice its saved fit
  tolerance, because that tolerance is the modeller's own estimate of the fit.
  The deviation is still measured against the unchanged 3D curve.
- When OCCT's projector fails on a fitted curve or support, or returns a trim
  that covers only part of a full-turn edge, the trim is interpolated through
  surface parameters sampled along the 3D curve and held to the same check.
- Inner loops of a spline face that is reversed against its support follow the
  direction of the outer loop. This also applies to exact spline faces.

Since 0.4.3, two more faces on a circular cylinder or cone are built. Both run
only for a face that the constructions above could not build, so a face that
converted before converts to the same shape.

- **A boundary that crosses the chart seam, with holes.** The UV curves of a
  loop are continuous along the loop, but every loop starts in the base period
  of the chart. A boundary that crosses the seam therefore runs past the
  period, and a hole inside it is left one period away, outside the boundary.
  Such a loop is moved by whole periods. `S(u + T, v) = S(u, v)`, so no 3D
  curve, vertex, trim interval or tolerance changes. The loop whose UV box
  holds the others is taken as the boundary, whichever loop the face lists
  first, and the other loops keep their direction relative to it. Recorded in
  `periodic_patch_faces`.
- **Two complete rims with holes** (a cross hole, a keyway, a window in the
  wall). The rims are built as the face that has only them, which gives the
  chart its seam. A circular support can be turned about its axis without
  moving a point of it, so the chart is turned until the seam passes between
  the holes; each hole is then placed in the chart by whole periods. The rims
  come from the chart and not from a source loop, so the direction of a hole is
  read from the chart. This construction refuses a face when the holes leave the
  seam no free generator, when a hole reaches past a rim, or when a loop that
  is not a rim winds around the axis. Faces with saved UV curves or saved
  chart bounds are not handled. Recorded in `revolution_hole_faces`.

NURBS and elliptical-cone conversion are experimental. Independent native-file
coverage is limited; synthetic examples do not establish general producer
compatibility or correspondence with a vendor application's current model state.

## Precision and failure behavior

The converter preserves source 3D boundary curves. Projected or sampled 2D
trims may be numerical approximations, but their curve-on-surface deviation
must stay within the original model's `resabs`. Qualified saved UV splines may use the observed
[source edge bound](tolerant-trims.md#local-edge-bound) introduced in the 0.3.4
implementation, with explicit per-edge diagnostics and unchanged geometry.
Failed projection, disconnected trims, invalid faces and open shells remain
errors. Model resolution and finite UV bounds remain fixed. The unreleased
[associated-curve support](tolerant-trims.md#unreleased-inline-and-associated-curves)
adds independently checked local endpoint/fit rules; fit tolerances never
increase a shared TEDGE allowance.

Cone, sphere, and torus `evaluate()` methods use canonical coordinates; saved
ACIS UV ranges are not interchangeable with those coordinates. NURBS evaluation
uses the unchanged supporting geometry. Metadata units and defaults are
documented in the [model API](model-api.md).

For elliptical-cone volume measurements, CadQuery's default integration can be
too coarse. Use OCCT's adaptive
`BRepGProp.VolumeProperties_s(shape, props, 1e-12)` when accurate volume is needed.

Diagnostic counts and individual valid edges or faces do not establish complete
solid conversion. Binary history and current-state limitations also apply; see
[SAB/ASM support](sab-support.md).
