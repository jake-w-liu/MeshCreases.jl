# Manual of MeshCreases.jl

## 1. The question

A **crease** is a physical edge where two walls meet at an angle. A **seam** divides
facets on a smooth wall. MeshCreases estimates which interpretation fits the local
geometry. A fixed turn threshold can miss a shallow crease between flat plates and
create false creases on a coarse mesh of a cylinder.

## 2. Input

Keep gradual underflow enabled on the calling thread, including when
reusing a stored analysis. Flushing subnormal numbers to zero can turn
a thin triangle into a line or erase a positive error allowance.
If `get_zero_subnormals()` returns true, call `set_zero_subnormals(false)`
before preparing the inputs. This cannot restore data lost earlier.

```julia
using MeshCreases
s = select_edges(points, triangles, wavelength)
```

* `points`: a vector of points with three coordinates each, or a 3 x N matrix. Coordinates must be finite after conversion to `Float64`.
* `triangles`: a vector of triples of point numbers, or a 3 x M matrix. The numbers start at 1.
* `wavelength`: positive and finite in the unit of the points after conversion to `Float64`.

The triangles need not share their points, and they need not have the same orientation. If something is wrong with the input, an error
says what it is.

For rational coordinates and wavelengths the package rounds the
exact fraction to the nearest `Float64`, resolving a tie toward the
even significand. The working precision of `BigFloat` does not
affect that conversion. Inputs that require an exact representation,
including the bounds for `bounded_edges`, still reject a fraction
that would change under rounding.

A point that no triangle references keeps its number in the vertex map. Its
coordinates must be finite. The method excludes it from the geometry and from
the estimates of coordinate precision.

## 3. Result

`s.edges` holds the edges as pairs of point numbers. All other vectors below have one entry for each edge.

| Field | Content |
|---|---|
| `label` | `:crease` or `:seam`. The free edge of an open sheet is a crease |
| `proven` | the mark of Section 4, `true` or `false` |
| `reason` | why a mark was withheld, or `:none` |
| `angle` | turn in radians that smooth walls beside the edge do not explain, positive on convex closed shells. The first triangle fixes the sign on open surfaces. Free edges have zero residual |

If several copies of a point were joined, these fields say how.

| Field | Content |
|---|---|
| `vertex` | for each point of the input the copy that stands for it in `edges` |
| `sides` | three edge numbers per triangle, with 0 for a side that has no surviving edge |
| `joined`, `refused`, `gaps` | points that were joined, points that could not be joined without a guess, open edges with another one close beside them |

A triangle with positive area can be too thin to resolve at the scale of
the coordinates. A discarded triangle keeps the numbers of sides it shares
with surviving triangles. If no triangle survives, `select_edges` and
`profile_edges` raise an `ArgumentError`. Use `facet_edges` to examine
the stored geometry even in that case.

## 4. What to do with the marks

A regular prism and a sampled circular cylinder can have identical meshes.
No rule using only the mesh and wavelength can always tell them apart.
The `proven` flag records a local consistency test. A marked label can be wrong,
particularly for meshes with unresolved curvature or bodies in partial contact.

Use `decisions(s)` to get three possible answers, or `s.label` for a binary guess.
This reports where the method is uncertain and which interpretation it prefers.

```julia
open_edges = findall(==(:undecided), decisions(s))
s.edges[open_edges], s.label[open_edges], s.reason[open_edges]
```

| Reason | Interpretation |
|---|---|
| `:facets` | Flat facets may represent separate walls or one smooth surface. |
| `:hidden` | A physical crease may run beside the mesh line. |
| `:wave` | The apparent radius or the wall spacing is small relative to the wavelength. |
| `:weak` | The local bend could explain the turn, or the ray mask omits a fitted crease. |
| `:joint` | Gaps or touching surfaces make continuation uncertain. |
| `:errors` | Uncertainty in the saved positions can obscure the turn. |

## 5. Several wavelengths

The geometric work does not depend on the wavelength, so it is needed only once for each mesh.

```julia
evidence = Evidence(points, triangles)
labels = [decide(evidence, w) for w in (0.05, 0.1, 0.2)]
```

## 6. Loose meshes, gaps and bodies that touch

An STL file can store each vertex several times. The method estimates a tolerance
from the coordinates, joins nearby copies when connectivity permits and accounts
for points on a neighboring side. Check `s.refused` and `s.gaps` when auditing a mesh.

A contact at the midpoint can reveal that outer walls continue across a joint.
A second check looks for an overlapping, oppositely oriented facet at a neighboring
facet centroid. With different polygonal approximations of a common rim this can
withhold a mark even when the binary guess retains a crease. Partial overlaps
can still escape both sample locations.

## 7. Settings

```julia
select_edges(points, triangles, wavelength; settings=Settings(tolerance=1/64))
```

* `tolerance` sets a displacement scale in wavelengths. At the default 1/32,
  a normal displacement of this size changes the phase of a normally reflected
  wave by 22.5°. Interference between rays can still change the field substantially.
* `crease_part` sets the fraction of the turn that a candidate smooth wall must
  leave unexplained to favor a crease. Its default is one half.

The [settings source](../src/settings.jl) describes the remaining controls.

## 8. How it decides

The method fits the neighboring turns in three regions and inspects the first
row behind each side of the edge. Steep turns and turns that smooth walls cannot
explain delimit further fits. The method then revisits nearby edges, fills short
breaks in crease lines and removes loose ends. A wavelength-dependent test
compares vertex uncertainty, estimated displacement and wall curvature with the
chosen tolerance. A mark records additional agreement with the geometric tests
for that label. The tests cannot prove the generating body is unique.

When a bend spans one cell, either adjacent face can sometimes
explain it. If both qualify, the method averages the two residual
turns and covers both error intervals. When the wall ends at the
first row, it compares the fit distances with a tolerance of
$10^{-9}$ times the mean height of the two triangles measured
from the shared edge. This keeps roundoff in a nearly exact fit
from deciding which face to use.
The fit also uses the ratio of its residual turn to a turn
estimated from the neighboring triangles. At a crease between
planes that estimate can be as small as the rounding error.
The ratio uses at least $10^{-9}$ radians in the denominator.
For an exactly flat neighborhood the wall bend remains zero.

## 9. Limits

The points must lie on the body, up to small errors that the package estimates, and creases must follow mesh edges. Marked and unmarked labels can be wrong. Difficult cases include

* long and thin triangles that lean against a round wall like the folds of a paper lantern,
* shallow creases on strongly curved walls with a coarse or irregular mesh,
* two chamfers in a row, each one cell wide,
* a last cell of a round wall that is more than twice as wide as its neighbor, as sometimes at the trailing edge of a wing,
* the middle line of a narrow curved face that is two cells wide, like the narrow side of a fin. A flat roof with a ridge has the same mesh.

A strip of one or two cells between creases can look like part of a bend.
A finely faceted prism can resemble a smooth cylinder even when the physical
edge matters to the field. A contact between differently meshed curved walls
can look like a rim. In these cases compare with design geometry or repeat
the calculation with a finer mesh before relying on marked edges.

## 10. Optional wall profiles

Sometimes two possible bodies pass through the same mesh vertices. A detector
can then withhold a geometric decision even when a ray program needs a complete
edge list. Use the following calls for that situation.

```julia
evidence = ProfileEvidence(points, triangles)
result = decide(evidence, wavelength)
crease_indices = result.edges[result.decision .== :crease]
uncertain_indices = result.edges[result.decision .== :undecided]
ray_indices = result.edges[result.ray]
```

For one wavelength, `profile_edges(points, triangles, wavelength)` performs
both steps. `ProfileEvidence(Evidence(points, triangles))` reuses local evidence.
The input units, settings, vertex map and side map match the local method.
The profile fits require extra computation and storage.

### How to read a result

- `decision` gives `:crease`, `:seam` or `:undecided`. The call
  `decisions(result)` returns a copy.
- `ray` includes a guess at every undecided edge. A decided crease is always
  included and a decided seam is always excluded.
- `ruling` marks a subset of undecided edges along lines connecting parallel
  rims. The mesh may admit both a curved wall and flat panels along such a
  line. Other ambiguous edges can occur elsewhere.
- `reason` explains a withheld decision. The local reasons still apply.
  The symbol `:errors` also flags an uncertain estimate of the bend.

Consider a shallow fold between plane walls. As the wavelength grows, the
path change associated with the fold can fall below the distance tolerance.
Both methods can then omit its ray. If the local fit still contains
a nonzero crease on any resolved part of the edge, both withhold the
seam mark. The local method gained this check in 0.4.27 and the profile
method in 0.2.1. A narrow bend can fit the same samples, so this check
alone cannot establish a crease.

### Which profiles are checked

A local fit compares the normals of two regular quadratic surfaces at both
ends of an edge. A jump needs independent support on both sides. The method
also looks for two parallel supporting planes or two open rims. Coaxial
circular rims can support a profile in axial position and radius. Samples
between the rims test whether the radius or its square follows a low-degree
polynomial on each band. For extruded walls, the method checks straight
segments, circular arcs and complete elliptic sections.

A mesh of straight strips may fit both a polygonal section and a smooth
one. The ray mask favors a single supported ellipse over several shorter
arcs. A physical prism can therefore lose diffraction edges. A missing
rim, surface noise or too few samples can prevent the profile fits. The
local method supplies the remaining guesses. Neither the fitted profiles
nor the distance tolerance guarantee a bound on field error.

### Coincident walls and coordinate precision

An internal wall between two joined solids can appear as two coincident
triangulations. A change in triangle winding can turn opposing facets into
duplicates. The profile method compares the three original side numbers of
each face without regard to winding. It tests whether removing matched pairs
leaves one closed convex exterior. Interior points of the doubled sheet
must lie inside every supporting plane. Its rim must meet a flat continuation
of the exterior. The ray mask then omits these sides, including the rim.
The geometric decision stays `:undecided` with reason `:joint`.

This check assumes a single solid for the ray model. Empty space between
parts, mismatched triangulations or a bent outer wall can require a different
interpretation. The check skips ordinary meshes without four incident faces
on a side. On a matching contact it compares each distinct supporting plane
with the mesh points. This step can take quadratic time on finely faceted
convex bodies.

The local and profile methods infer coordinate precision from the stored
numbers. An exact translation can change which coordinates fit in single
precision. If every difference from the box center is exact and fits in
single precision, the methods estimate uncertainty from the longest side
of the box. They retain the original scale if that estimate would be
smaller than the rounding error of the input. A change of working units
or origin cannot restore detail lost when saving a mesh. Even an axis
that appears constant can have lost the entire height of a fold. Local
turn tests retain the input uncertainty on that axis.

An apparent six- or seven-digit decimal export takes precedence. Even
an exact shift and change of units can turn binary fractions into
six-digit integers that look like rounded decimal coordinates. A rotation
can also erase evidence of rounding. Marks can therefore change even
when the ray choice stays the same. Preserve the original mesh when
comparing results.

On open panels all three methods also check whether single-precision
rounding at the original offset could erase the measured turn or
conceal a jump large enough to matter at this wavelength. The check
uses a separate radius $r$. The relative part uses the greatest
distance of a vertex from the origin. It is independent of the
orientation of the axes. Below the smallest normal Float32 value,
the method also checks whether every coordinate differs from its
axis minimum by an exact multiple of $2^{-149}$. Such a grid can
survive an exact translation of samples widened to Float64.
The check retains the spacing of that grid when estimating the
possible rounding error. Increasing the distance for joining copies
could close real openings. For a triangle of shortest altitude $h$,
the old vertices project onto the new normal within a strip of width
$2r$. The minimum width in the original plane is $h$. The normal can
therefore turn by at most $\arcsin(2r/h)$ when $2r<h$. Linear motion
within these balls cannot flatten the triangle into a line. The
method adds the bounds of the two incident triangles. It withholds
the mark if either altitude is unresolved. This extra test applies
when the inferred export error exceeds both the local uncertainty
and the usual single-precision scale of the panel. Closed shells
retain the separate checks on their walls.

The inference assumes that a constant coordinate in a consistent
decimal drawing with nonbinary transverse values denotes the plane
of the drawing. For example, at an offset of $10^6$ an excursion
of $0.01$ can disappear in six significant digits. A real fold
can then receive a seam mark. Conversely, a rounded quadratic
can give exactly the same rows as a sharp V. An undecided mark
preserves this ambiguity even if the ray mask selects the V.
Use the original surface description or independent [error and
curvature bounds](#physical-edges-under-curvature-and-position-bounds)
when this distinction matters.

### Folds hidden by rounding

Moving a part far from the origin before saving it in single precision
can put neighboring triangles on one plane. Even without rounding,
the cross section `z = a(x^2 - h*abs(x))` has equal heights at `-h`,
`0` and `h`, although its slopes at the center differ by `2a*h`.
`MeshAnalysis` checks the bends on both sides of such a strip.
On the interior of a sampled plate, extrapolating the bends on
opposite sides can suggest a fold along a single diagonal. That
estimate alone adds a ray only if it continues along another candidate
edge or reaches a boundary or a visible bend. The label stays undecided.

On a closed sweep, a cross section can have both straight sides
and rounded corners. The analysis looks for subdivisions of straight
sides in two independent directions. Each vertex must move linearly
with height. The signed area formed by adjacent chords is then a
quadratic in height. At each corner its three Bernstein coefficients
must agree in sign beyond the coordinate uncertainty. At each
straight subdivision all three must be close to zero. This tests
the intervals between the measured sections as well as the sections
themselves. Even when the mesh triangles tilt across a moving
subdivision, the swept chords can share one tangent plane there.

The analysis checks whether one affine map relates the two end
sections within the coordinate uncertainty. It also compares the
ratios of signed distances to each straight side along the adjoining
bend. If both checks rule out affine motion, a persistent corner
can support a ray along its track. The diagonal across a swept chord
lies inside the same smooth patch. Such a patch can explain a weak
ray estimate on the diagonal.

A fillet can move independently of the straight sides. The analysis
fits a quarter ellipse tangent to both sides and checks the order
and positions of the samples at common angles on every section.
This smooth alternative can remove a tentative ray. The fit cannot
determine the design. For example, a single chord across a corner
can represent either a bevel or a rounded transition. Changing the
triangulation can still change a local estimate. Use the drawing
to resolve ambiguous edges before treating a ray mask as physical.

The analysis also withholds seam decisions on small flat patches surrounded by
gentle turns when neither an interior sample nor two independently
subdivided straight borders support the plane. A coordinate grid
can also make a small turn at the border uncertain. This alone
does not disqualify the interior of a strip if the two borders
are straight, have no common vertex and together contain every
vertex of the strip. Two parts of a single line do not suffice.
The test leaves any earlier uncertainty about the interior intact.

For a connected rectangular grid, the analysis can compare whole
surfaces. It counts mesh steps from opposite sides to find each grid
position and verifies the two triangles in every cell. This check
requires 10 to 32 cells along each axis, one boundary loop, no
junctions and a common projection with convex cells. Other inputs
retain the local and profile checks. A crease running through the
interiors of triangles cannot be recovered as a row of mesh sides.

A sheet can also have a vertex at the center of every cell, joined
to its four corners. On a complete grid the analysis tests whether
two quadratic arcs swept along the same straight line account for
the vertices. It needs at least four rows on each branch. A change
in the third differences locates the cell where the branches might
meet. The fit must place the intersection strictly between two rows,
away from the center sample, with a distinct tangent on each side.

The center samples test the fitted arcs independently. They must
also rule out the plane through the four corners of the crossing
cell. When these tests succeed, both rows bordering the cell can
show an apparent fold even if neither carries one. The analysis
drops tentative rays on those rows only for undecided sides with
a weak turn, a competing faceted interpretation or a hidden fold.
A shorter straight segment ending at the center sample can still
explain the same data and put a physical crease on a row. The
physical labels stay unchanged.

If the coordinates share a coarse grid spacing, the fit treats each
stored coordinate as the center of an interval one step wide. This
spacing is a hypothesis about the export. Preserve the source file.
A rotation can hide the spacing along each coordinate axis. A side of
a rotated cubic grid still has squared length equal to an integer times
the square of the step. The first search looks for a power of two
consistent with all the side lengths.

Converting metres to millimetres can make this search return a step
125 times too small. The factor 1,000 contains only three factors of
two. On a rectangular sheet the analysis also looks for a coarser
spacing in the current unit. It uses the edge vectors and the changes
of those vectors between adjacent cells. Let $a$ be the shortest
resolved vector and $h$ the grid step. For any two such vectors $u,v$,

$$
d = \lVert a\rVert^2/h^2 \in \mathbb{Z},\qquad
d\, (u\cdot v)/\lVert a\rVert^2 \in \mathbb{Z}.
$$

The ratio stays the same after rotation and a uniform change of units.
The search checks squared lengths and dot products with three
independent directions. It tests denominators through $2^{23}$ where
the coordinate precision permits. Longer vectors refine the estimate
of $h$. All products are checked again against this spacing.

An irregular mesh can also reveal the spacing. Each scalar product of
side vectors is a multiple of $h^2$. Two long sides can have almost
the same squared length. Subtracting the two lengths squared can give
a much smaller multiple. The search uses at most 80 sides spread
over the range of lengths. The shortest sides of a tube, for example,
can all be parallel to the axis. Three rounds of differencing give
candidate multiples, with an allowance for rounding at each round.
Even the smallest gap may span more than 8,192 squared steps.
Subtracting a whole multiple of this gap from another measurement
can give a much smaller remainder. The calculation also multiplies
the uncertainty in the gap by that same integer. For a remainder
$r$ with error bound $e$, a squared step above $(r+e)/8192$ needs
at most 8,192 multiples. If it also exceeds $2e$, at most one
multiple lies in the interval. The search chooses the reference
that minimizes the larger of these two bounds. On small meshes
it can also try chords between vertices that share no side.

A candidate spacing must fit all vertices with one rigid motion.
A flat grid has no three independent directions, so its scalar
products may supply the only evidence of the spacing after a
change of units. The sheet fit uses the recovered coordinates
in the same way as for a grid detected directly.

On a tapered panel, a thin triangle at the tip can make a real bend
look like a rounding error. When either panel has interior samples,
the analysis also tests the best plane through the two sets of
vertices. Its root mean square residual cannot exceed the allowed
displacement if rounding a single plane could give those vertices.
A larger residual rules out this explanation. A strip with no
interior samples can still be part of a rounded corner. The border
then remains uncertain without extending the ambiguity to both
panels. The other checks on the edge still apply.

Three integer vectors span a parallelepiped of integer volume. Its
squared volume is the determinant of their matrix of dot products.
If this determinant has a prime factor to an odd power, the proposed
squared step needs a divisor containing that factor. Even a length
match on every edge can mislead. A regular tetrahedron of side one
passes the length test for a unit grid, yet two integer unit vectors
cannot enclose a 60 degree angle.

To recover the axes, the method uses a property of three integer
coordinates. Their squares sum to a multiple of four only when all
three coordinates are even. The method groups vectors whose differences
pass this test, halves the differences and repeats the search for two
perpendicular unit vectors. This search can stall if the input samples
skip grid positions. For instance, repeatedly halving even multiples
of three still leaves multiples of three along that axis. In that case
the method also tests frames aligned with the remaining directions.

A row and a column can both run obliquely across the coordinate grid.
In that case the search takes two independent directions and looks
for integer triples with the same squared lengths and dot product.
The first triple can be sorted in decreasing order with nonnegative
entries. For each possible last component of the second triple,
the dot product and the area of the projected parallelogram determine
the other two components up to a reflection. The search considers
both signs of the normal. It skips this calculation if the product
of the two squared lengths exceeds `2^46` in grid units, where
roundoff can obscure integer differences.

Every proposed frame must fit **all** the vertices. The fit uses
the centroid so that errors near a corner of a long patch do not
set the translation. The intervals follow the fitted axes.
A second frame can have the same integer distances but different
rounding boxes. For a sheet spanning three dimensions, the method
checks other frames against three independent displacements. Equality
of the three dot products at each vertex verifies all positions.
Changing the signs or order of the axes preserves each box.

If a smooth fit is available, the sheet fit proposes no interior
rays. If two different fold patterns survive, the sheet fit makes
no choice between them. The local checks remain available. The
original triangle test still detects departures from coplanarity
introduced by rotation.

Sparse samples, a large offset from the origin or further rounding can
prevent reconstruction. Even an exact fit cannot establish which
coordinate grid the author used. Two grids giving identical distances
can give different coordinate intervals for a smooth surface.

Before fitting a surface, the method checks that rounding preserves
the orientation of each cell in a common projection. Let $h$ be the
grid step. Rounding the two endpoints changes their edge vector by a
vector of length at most $r=\sqrt{3}h$. For two edge vectors
$a$ and $b$ meeting at a corner, the projected signed area of their
parallelogram can therefore change by at most
$r(\lVert a\rVert+\lVert b\rVert+r)$. Each corner must keep a positive
margin above that bound. This check covers both possible triangulations.

The fit compares a smooth cubic background with surfaces that change
slope along a row, column or complete diagonal. It also checks for
two parallel folds along rows or columns. A jump in the sampling speed
can look like a fold. The analysis compares tangents and checks
whether one smooth surface can account for the samples. It verifies
that a proposed fit stays inside the coordinate intervals. A failed
numerical search can leave a case unresolved.

For example, samples on one side of a row can be farther apart than
those on the other side. They may also shift along the row. A step
across the row then points in a different direction on each side.
The tangent plane may still be the same. The analysis fits changes
of spacing and shifts along a quadratic row. It checks both the
coordinates and the directions in which the two sides advance.
When a quadratic model fits with a constant slope jump, the analysis
checks whether that degree also supports a change of spacing alone.
These comparisons guide the choice of rays. They cannot rule out
a weak fold hidden by rounding.

A second weak fold can leave every stored number unchanged, even
when a single fold explains the entire grid. The analysis leaves
interior decisions on such coarse grids open when it uses a fitted
surface. A forced ray choice still carries that uncertainty. Use
`s.decision` to inspect it.

Even exact vertices can hide the difference. Suppose the mesh samples
the profile `abs(d)` at multiples of the spacing `h`. Within one step
of the fold, replace the profile by

    h * (15t^2 - 10t^4 + 3t^6) / 8,    t = d/h.

The new profile has zero slope at the center. It joins the original
profile with matching height, slope and curvature at both ends.
All sampled heights and all triangle turns stay the same. A change
of wavelength cannot distinguish these walls from the mesh alone.
If the drawing specifies the edges, use
[`confirmed_segments`](#from-design-labels-to-segments) with those
labels. If the triangles define the manufactured part, use the
exact panel routines below.

### Bends along a curved row

A fillet and a fold can run along the same row of vertices.
For a warped grid on which the straight grid tests fail,
`MeshAnalysis` compares three height models. A smooth surface
may carry a fold, a rounded transition or both. Each model uses
the same polynomial background of degree six and allows the
amplitude to vary along the row. All heights enter the fit,
including those on the proposed fold.

The fit uses the projected coordinates and repeats the comparison
with transverse distances measured from the curved row. The two
comparisons must select the same row and type of transition. If
rounding hides the improvement, or a shift on just one row can
explain the bend as well as a narrow transition, the fit can
leave the earlier choice in place. A resolved fit guides the
ray estimate. If a smooth bend could hide a fold on the same row,
the row can retain the local ray estimate while its neighbors
use the fitted bend. The samples cannot establish whether a bend
lies between them. Check `s.decision` separately.

The grid and projection requirements above also apply here.
This comparison needs at least four rows on either side of the
proposed trace. Short creases, overlapping bends and features
close to the rim may escape the comparison.

## 11. Panel geometry and physical edges on an assembly

A mesh can be the final specification of a faceted part, or it can sample a
smooth design. These uses call for different outputs. For a manufactured
polygonal shell, start with the panels themselves.

```julia
p = facet_edges(points, triangles)
folds = p.edges[p.kind .== :crease]
rim = p.edges[p.kind .== :boundary]
inspect = p.edges[in.(p.kind, Ref((:overlap, :junction, :degenerate)))]
```

`facet_edges` identifies equal stored positions after conversion to Float64.
It counts incidences of whole, nonzero sides. A vertex somewhere along a
long side does not split that side. Sides with just one face are boundaries.
For two regular incident faces the sign of the scalar triple product
distinguishes a fold from a coplanar pair. For a coplanar pair the side
is a seam when the two interiors lie on opposite sides of the line and
an overlap otherwise. Close calls use exact integer arithmetic on the
binary coordinates. Three or more faces give a junction. An incident
zero-area face flags a degenerate side. Only `kind` has this exact local
meaning. The estimated turn can round to zero on a very shallow fold.

The input side from triangle corner 1 to 2 has index `p.sides[f][1]`.
The next two entries identify 2 to 3 and 3 to 1. Zero means the two
endpoints coincide. Other indices refer to `p.edges`. A face with three
coincident points has three zero entries. This map retains repeated faces
so the caller can find the input that needs attention.

### Partial joins between exact panel sides

If the panels specify the part and two patches use different subdivisions
of the same straight side, call `facet_segments`. A single side can include
a free edge, a seam and a fold. For example, the lower face in this mesh
covers only the middle third of the upper face's base.

```julia
x = [(0,0,0), (6,0,0), (1,2,0), (2,0,0), (4,0,0), (3,-2,0)]
t = [(1,2,3), (5,4,6)]
h = facet_segments(x,t)
pieces = h.pieces[h.panels.sides[1][1]]
h.kind[pieces]                     # [:boundary, :seam, :boundary]
h.sources[pieces[2]]               # [1, 4]
h.incidence[pieces[2]]             # [(1, 1), (2, 1)]
rims = h.edges[h.kind .== :boundary]
folds = h.edges[h.kind .== :crease]

# The drawing confirms a smooth join only from vertex 4 to vertex 5.
drawing = [e => (e==(4,5) ? :seam : :crease) for e in h.edges]
confirmed = confirmed_intervals(MeshAnalysis(x,t),drawing)
@assert Set(confirmed.edges) == Set(rims)
```

`h.panels` gives the original `facet_edges` result. For each whole side
`i`, `h.pieces[i]` lists the segment numbers in order from the first vertex
in `h.panels.edges[i]` to the second. Each `h.edges[j]` is an unordered
pair of representative input indices. `h.sources[j]` gives every covering
whole side. `h.incidence[j]` gives every covering triangle and local side,
including repeated occurrences. No vertex or face is added to the mesh.

The same classification and turn conventions apply on the interior of each
piece. Inspect `:overlap`, `:junction` and `:degenerate` pieces separately.
A zero-length side contributes no piece. Only endpoints of nonzero sides
on the same line can subdivide an interval. Point contacts and crossings
do not subdivide it. Check face interiors with `mesh_issues`. A gap of one
representable step can change the incidence. There is no tolerance or
stitching, and the result makes no prediction about a sampled curved wall.

The calculation groups sides by exact supporting line after conversion to
Float64, then sorts their endpoints. Integer arithmetic keeps the direction
and the moment of each line in a common scale. Sorting costs at most
`O(E log E)` comparisons for `E` distinct sides. With ordinary hash table
costs, the remaining work is linear in the input and the returned incidences.
Listing every covering side can require quadratic space for nested intervals.

Use `confirmed_intervals` when a drawing specifies each piece. It
requires one consistent physical label per stored interval. It
returns the original coordinates through the vertex numbers, even
if the assembly estimate joins nearby points. Each selected piece
lists all its parent sides in `sources`. Using these parent numbers
as a whole-side mask would put the seam back into the ray list.
In the example, the two ends of side `(1,2)` remain free. The
drawing omits the middle third. A label for `(1,2)` itself is
invalid here because it covers three pieces.

### Checking panel contacts

For an unfamiliar mesh, `h = mesh_issues(points, triangles)` also checks
pairs of triangles, including those with no vertices in common.
`h.intersections` gives input triangle pairs whose intersection extends
beyond a shared point or side. A point in the interior of a longer
side counts as contact. Use `h.interior_intersections` to isolate the
pairs with a point strictly inside both faces. A duplicated triangle
passes this test. A point or a side of one face resting on another
does not. Even a small overlap from rounding counts.
`h.disconnected_vertices` identifies points
where two or more fans of triangles meet without a connecting side.
`h.degenerate_faces` includes every zero-area triangle, even when all
three corners coincide. The pair and fan checks exclude those faces.
`h.panels.kind` retains the original side classifications, including
open boundaries and junctions.

This optional check uses exact tests on the stored binary coordinates.
It can be expensive for overlapping panels. A contact may be intentional
in an assembly. Interpret the list before meshing two parts together.
The check does not establish consistent winding, inside and outside,
or the clearance between disjoint parts.

For a sampled wall use the assembly analysis. It retains the same input map.

```julia
a = MeshAnalysis(points, triangles)
s = decide(a, wavelength)
creases = s.edges[s.decision .== :crease]
undecided = s.edges[s.decision .== :undecided]
ray_edges = s.edges[s.ray]
```

`analyze_edges(points, triangles, wavelength)` performs both steps.
Nearby open patches can share a working coordinate system. Closed parts
with a gap remain separate when the separating geometry is resolved.
A spatial tree tests triangle pairs for contacts, including crossings
away from edge midpoints. The assembly test allows a distance
proportional to the spans of the two panels, with an allowance for
rounding their projections. When the floating-point test cannot
establish a gap beyond this allowance, the test forms the axes
again from integer coordinates and compares squared distances
exactly. This recovers separating directions lost when two edges
are nearly parallel. A near contact can therefore leave a
decision open even when the exact intersection test reports a gap.
The method checks whole sides for incidence and uses the stitched
geometry to evaluate the surrounding wall. Several reported sides
can map to one stitched side. Count a physical ray only once.

Separately exported patches can form a closed surface while their
edges disagree slightly. A change of units can then cause two
corners to coincide or make two triangles intersect very close
to a border. For coordinates with a large common offset, subtract
a nearby origin before changing units. Keep the original coordinates
for exact incidence checks.

To distinguish a border discrepancy from a crossing into the wall,
the selector checks for a complete closed surface after joining
the patches. Each original triangle must correspond to one face,
each side must have two incident faces and every join must be
unambiguous. Each corner may move by at most the square root of
machine epsilon times its triangle’s smallest altitude. The check
retains contacts on the joined surface and tests the original
triangles outside a narrow strip along each matching side or
corner. The strip spans the same fraction of the distance to the
opposite vertices. A possible opening can still leave the edges
along it undecided. If more than two open sides end at the same
stored vertex, the selector also withholds marks touching that
junction.

A triangle repeated with the same three stored positions counts once
when grouping parts, finding open borders and counting the walls at a
crossing. The input map retains every copy, including reversed faces.
The flat contact test uses both copies of a shared internal wall when
the other two faces continue in one plane. An accidental duplicate at
a fin can give that same arrangement. Check the design before removing
a fin from the ray mask.

When two parts are exported several times, their copy counts
can differ. Suppose a contact has three distinct triangles
along one side. If the multiplicity of one is the sum of the
other two, the selector treats that triangle as the two sides
of a shared wall. It carries this interpretation across sides
with two distinct triangles of equal multiplicity. On an
interior grid line, two opposite pairs of coplanar arms give
no turn. The selector omits this line from the default ray mask.
A drawing or an explicit mask can resolve an accidental match.

For exterior rays on opaque parts, the assembly method also looks
for sides enclosed by a closed surface. Consider two blocks with a
shared rectangular wall. One block can use the opposite diagonal
in each cell. Both diagonals then lie inside the assembly. Keeping
all shared grid lines can add spurious rays even if the method
correctly omits the rim of the wall.

At a side with four incident triangles the method checks which
triangles extend in the same direction from the side. One such
pair leaves two outer faces. Their continuation can have a bend.
The method follows these outer faces across regular sides and other
such rims. It requires exactly two outer triangles at every side
of the resulting surface. Two coincident pairs can indicate an
internal grid line or a duplicated fold. A side with only two
incident faces can be an interior diagonal. The method considers
these diagonals only at unresolved contacts.

The method omits an interval when its open interior misses every
triangle of that closed surface and a ray from its midpoint crosses
the surface an odd number of times. Along the interval the parity
cannot change without a contact. A point that can reach the
exterior without crossing the surface has even parity. Integer
arithmetic on the stored coordinates checks both conditions.
The ray points along the positive first axis with infinitesimal
offsets of first and second order along the other axes. The first
nonzero coefficient of each determinant settles a tie. Even a
single contact along the open interval prevents this omission.

The choice of outer faces is an estimate. The method treats
directions within a billionth of a radian as coincident. A
missing panel, an unmatched rim or an internal source can
invalidate the interpretation. Inspect `a.enclosed_joints` in a
`MeshAnalysis` for the side numbers caught by this test. Their
physical labels stay undecided. An explicit mask can request
those sides when the interior matters. The search can take
quadratic time when many panel boxes overlap.

This geometric check concerns the original intervals. It gives no
visibility guarantee for paths displaced by stitching, waves inside
the parts or transmission through a wall.

An aperture can give access to the inside corner even when
the outside is flat. The selector follows each connected chain
of contact edges. If it has no free ends and the surrounding
surface is open, it keeps rays on the rim. It also keeps
these rays at crossed fans on an open surface. Inspect
`a.open_joints` for the side numbers. These are possible ray
sources. The test does not determine which rays reach a
particular receiver.

When three or more triangles meet along a side, the order of
their corners after coordinate sorting cannot tell us which
sectors contain material. A rotation can change that order.
`MeshAnalysis` leaves those sides as junctions for the wall
fit. Ordinary two-face neighbors remain together. The separate
ray tests at contacts still examine the incident panels.

A sheet such as a Möbius strip has no globally consistent choice
of normals. An orientation traversal can introduce a cut on an
ordinary interior side. The cut can move after rotation. On
components bounded only by free edges, `MeshAnalysis` keeps the
interior physical labels undecided and estimates rays as follows.

* On a strip with one boundary circuit, try joining pairs of
  samples half a circuit apart. Require each chain to advance
  monotonically across the width, with the same connections
  in both directions. Every triangle must join consecutive
  chains. Each chain must fit a straight or gently quadratic
  section. The samples may be uniform in the parameter or
  spaced according to their projections on the chord.
* Given at least nine sections, fit tangents from one through
  four neighbors on each side. Evaluate the fitted sections
  and their transverse tangents at the center and quarter
  points. Also check the straight chords at those positions.
  A bend in the interior can leave the rims smooth. Conversely,
  a changing interior can mask a bend shared by the rims.
  Compare each normal jump with its variation across fits and
  the estimated coordinate error.
* A change in twist rate can leave the center smooth. Given
  twelve or more sections, first look for an affine function
  of their centers that traces a unit circle, stays normal
  to each section chord and makes one circuit. If that fails,
  try fitting an axis from the chords. Each chord direction
  must lie in the plane of the axis and a rotating radius.
  The angle may depart from uniform steps by a Fourier series
  of degree at most four. Require a full rank fit, agreement
  at every chord and one monotone revolution.
* Estimate the twist rates on both sides against the angle of
  rotation. At a stable jump, estimate the velocity of the
  center with a trigonometric interpolant through seven
  neighboring sections. Add the velocity from rotation
  and twist to compare the limiting normals at each end.
  The largest jump controls the whole section. A short part
  near the center can be weak on its own. Sampling error in
  the estimated angle can change a choice near the threshold.
* An opening can expose part of a section without destroying it.
  Look for an outer circuit longer than all other circuits combined.
  Require every section to follow an unbroken chain of observed
  sides, including sides exposed on an inner circuit. A gap on the
  outer circuit rules this fit out. Keep each opening and use the
  two-sided test below. A jump inferred from the sections can raise
  the estimated turn only on an existing interior side of a section.
* For a perforated strip or when the fit fails, the orientation double
  cover gives each triangle both senses. Each directed side
  has an oppositely directed mate across an interior edge.
  Estimate the turn that the first rows cannot explain in
  both senses and require agreement for a ray.

The cover is internal. Each reported side and source number
still refers to the input. The strip model assumes the wall is
smooth between consecutive sections. Sparse samples can also
describe a folded surface. Use supplied design labels when
that distinction matters. A gap or a hole from a discarded
triangle stops a neighborhood on the cover. Multiple junctions
and partial contacts can still leave orientation conflicts.

The assembly method allows for rounding at a joint. When checking
whether two triangles cross, it moves each side inward by one
thousandth of the corresponding altitude. If the interiors still
intersect, the outer walls can be ambiguous. On an open component
the method uses the panel boundaries, folds and junctions for the ray
guess at nearby joints incident to these vertices. Their labels stay
undecided. Each closed shell retains its exterior orientation. This
distinction matters when two solids share a wall with different
triangulations. At a shared vertex the assembly test also allows
a small change of plane from rounding. If the sine of the angle
between the normals is at most `2^-42`, it tests strict overlap
of the reduced triangles in projection. Two copies of a panel can
differ slightly at any corner. For the crossing estimate, match all
three corners within `2^-42` times the shorter of the two minimum
altitudes. A pair that passes this test cannot by itself switch
a neighboring fan to the crossing rule. A separate crossing still
counts. This test can also group genuinely distinct triangles within
that tolerance. The selector treats turns within `2^-42` radians of zero or a half-turn
as straight continuations or overlaps. A fold within that
allowance may be missed. The exact incidence in `facet_edges`
and the intersection test in `mesh_issues` use the stored geometry.
A triangle tip resting on the midpoint of a side contributes a wall
there only if the side's line also reaches the opposite edge of the
triangle within the position tolerance. A transverse panel that
meets the line at just one point supplies no wall along it. For two
gaps of equal width the method prefers the side closer to parallel,
then the more nearly opposed pair of inward directions.
Two open patches can have opposite choices of outward normal. At
a gap the selector measures the turn between directions into the two
walls.

On a subdivided rim the closest opposite triangle may differ from the
one that meets the midpoint of the side. The assembly method follows
consecutive straight gap edges through the flat triangles they share.
It uses the turn across the slit if all the opposite triangles there
belong to that same run. At the tip of a notch, two gap edges on
separate panels can supply the same turn if they meet end to end,
face the same side and point into the same half-plane. The panels
remain separate. If the two rims at the tip supply distinct inward
directions, the selector counts at least three walls and retains a
ray. The physical mark remains undecided. Other contacts still call
for the test of how many walls meet.

Two opposite sides of a hole can look like the lips of a narrow
gap. The assembly method checks the complete boundary. It
separates circuits that share only a vertex. For a simple
circuit it averages the side midpoints with weights proportional
to length. Subdividing a straight side leaves that center in
place. The center must lie across each side from the triangle
beside it. This test applies only to two lips of the same
circuit. The end of a cone may also face its center, even
where two separately meshed bands join without a gap.
Compare the smallest clearance in the triangle planes with
the distance tolerance for the wave.

On a plate, a second check works even when the hole bends
around a corner. Direct the sides with material on the left.
They must form a closed walk. A clockwise circuit bounds a
hole. The oriented area of a circuit gives a plane through its
center. The triangles along that rim must lie in this plane to
the coordinate tolerance. An insert can lie in a different plane.

For each pair of facing sides at the hole, measure the signed
distance in the plane of each plate, perpendicular to its side.
The distance varies linearly along the opposing edge. The
smaller value at its endpoints therefore bounds the distance
along the whole edge. Take the least of the four values, then
subtract the coordinate error allowance before comparing with
twice the distance tolerance. Oblique or partly covered openings
can still give ambiguous choices. These tests can restore rays
on undecided sides. They supply no physical marks.

A long straight rim may face a shorter rim across a narrow gap.
A small turn between their panels can explain the overlap but leaves
a free end. For two disjoint patches, each with one nearly straight
run of gap edges, the selector checks whether both runs could come
from one straight joint. It allows each vertex one part per million
of the shorter span. If the samples lie that close to a common line,
any three fit a strip in their plane twice that wide. Even the
shortest altitude of their triangle must fit within that width.

The test uses each end chord and each terminal edge as a base with
every other gap vertex. It also tests bases from each end to an
interior point farthest from the chord. If several points tie within
roundoff, it tries both ends of the tied set when it can order them.
The selector compares the squared areas and lengths exactly on
the original samples, before changing the coordinate origin.
It adds 16 times the Float64 machine epsilon to the relative width.
One violation rules out a common line within the allowance.
If none is found, the original turn test still applies. Passing this test does not prove
that a joint exists. A gap smaller than the rounding error of the
input coordinates can disappear before analysis.

When a triangle violates the bound and an end projects beyond the
opposite patch by more than the coordinate and CAD allowances, the
selector also checks for separation across the gap.
A tail or a transverse separation greater than twice
the wavelength distance tolerance can restore a ray on an undecided
border. This choice includes the entire side. A free tail alone
does not establish that the two patches remain separate everywhere.
Welded vertices, split sides, fitted bands and matching spans keep
their existing estimates. Specify the intended openings with a mask
when the design is known.

Two close border sides can be copies of one edge or opposite lips of a
slot. Without evidence of a single stitched shell, the method withholds
both marks if the endpoints match within the larger of the coordinate
resolution and two parts per million of the group diameter. This allows
each wall one part per million for CAD export. Each mismatch must also
be at most 1/128 of the shorter side. This check leaves the points and
ray choices alone. If the design shows only one edge, check the sources
of both rays and use the mask to avoid counting that edge twice.

When an inferred crease has two equally straight continuations, the
method leaves the branch unresolved. These rules do not repair a
self-intersecting model. Check the exact pairs from `mesh_issues`
before tracing a field.

```julia
segments = ray_segments(a, wavelength)
for k in eachindex(segments.edges)
    i, j = segments.edges[k]
    source_sides = segments.sources[k]
    requires_review = any(h -> s.decision[h] === :undecided, source_sides)
end
```

At a joined vertex the segment list uses the input sample closest to
the mean of the group’s input points. Close comparisons use the exact
stored coordinates. In an exact tie, the point whose coordinates come
first in lexicographic order wins. Rotating a symmetric pair of copies
can therefore change the representative. A segment uses one
representative throughout. It splits at recognized hanging nodes.

Two nearby runs can have different subdivisions. Ordinarily a
split within the export tolerance needs an endpoint shared by
both original sides. Otherwise the points must lie on one line
to arithmetic precision. A fit at a join leaves the physical mark
undecided. The estimated turn can still select a ray.

**A free edge above another panel.** When a small sheet floats
just above a larger panel, the search for joints can find faces
beneath its edges. A nearby face can mimic a continuation of the
sheet. If the incident triangles are separated and the midpoint
lies well inside the other panel, the selector can keep the
free-edge ray and leave the label undecided. This check does
not extend to paired gaps or possible triangle contacts.

**Two borders with common tips.** A narrow opening can taper to
zero at both ends. The method follows each nearly straight border
through vertices with two incident boundary sides. Two paths with
the same ends can reveal a slit if the interiors run parallel to
the common chord, remain apart beyond roundoff and overlap along
that chord. Each needs at least two interior samples. The selector
keeps the two paths separate. On each side, if either endpoint is
farther from the opposite path than twice the wavelength distance
tolerance after allowing for roundoff, it can retain the entire ray.
An explicit mask can select the two paths independently. A bend
or an extra branch inside a path can defeat this test.

**A rounded straight joint on a closed shell.** A second check
covers two differently subdivided paths on a single straight edge.
The proposed divisions must pair every interval, share both original
ends and give a closed orientable triangulation with a single fan at
each vertex. The method checks the resulting triangles before it uses
the new divisions. It checks closure within each connected component.
A shared vertex or a proposed subdivision connects the participating
faces for this check. A discarded face, a cluster of possible copies,
a weld or an unresolved opening can prevent recovery in that component.
A separate open panel in the same search region need not close.

For each such path pair the original positions must admit one straight
line through all the rounding intervals of a single-precision export.
The selector first tries constant spacing on each path. For uneven
spacing it seeks a common station along the line. Each varying
coordinate is affine in that station, so after reversing decreasing
coordinates the station can be written as a positive scale times the
coordinate plus an offset. The intervals in station must overlap
at each vertex. Pairwise overlap gives linear inequalities in the
scales and offsets. The test uses integer arithmetic and excludes
rounding ties.

This check establishes compatibility with a straight edge. Different
physical borders can still produce the same stored samples. Changing
the frame after export can also erase the evidence of single
precision. Supply the original positions to preserve that evidence.
A failure to join two paths can leave duplicate rays near one another.
Check both the endpoints and `sources` when counting rays.

If the design confirms an open slit and the two paths are distinct
on the input panels, use the literal boundaries from
`h = facet_segments(points, triangles)`. The expression
`h.edges[h.kind .== :boundary]` returns their intervals along with
any other free edges. A Boolean mask passed to `ray_segments` selects
sources on the inferred assembly. When that assembly closes the slit,
selecting both paths still yields one set of shared intervals.
If rounding has erased the opening, use the design coordinates.

At a stitched junction all arms of a ray share endpoint numbers.
The panel geometry used to decide physical labels keeps its own
vertices. If moving a ray endpoint would break a resolved overlap,
the ray follows the original subdivision through the new endpoint
numbers. The route uses all supported sides in the group, even if
the mask selects just the long side. An overlap on any full copy
can divide the common path. A shorter side shares these cuts only
through intervals it covered on the original line.

Two copies of one assembled edge can have subdivisions at the same
fraction of their lengths. For example, a short panel ends halfway
along one copy and another starts halfway along the second. The
method compares fractions exactly in the stored coordinates, with
both copies oriented toward the same end. Joining the two interior
points requires the displacement on each affected triangle to be
less than a quarter of its smallest altitude. The method also checks
the order of the cuts. If either check fails, all dependent moves
are discarded together. Two moves depend on each other if they
share a path or move vertices of the same triangle. A separate
junction can still use its own cuts. Matching fractions alone
cannot establish that the two original walls touch.

A transferred path requires the largest displacement to be less
than a quarter of the smallest projected step, with all pieces
still advancing in order. If a transfer fails, the method tests
overlap at the final positions. Distinct paths can remain close in
this case. For literal drawing coordinates use `confirmed_segments`
or `confirmed_intervals`.

A fin may meet two panels that already share a whole side. When selected
segments overlap on exactly the same line in the representative input coordinates, the
list splits them at their endpoints. It reports each piece once and
records all selected parent sides.

The automatic form treats exact partial joins between regular panel
borders one interval at a time. It keeps free pieces, omits flat seams
and follows each parent's existing ray estimate on a fold. The physical
label of a participating side stays undecided. A true `s.ray[i]`
means at least one piece of side `i` contributes. The interval rule
tests incidence using the original stored vertices. For output
it maps the endpoints to the same representatives as the rest
of the stitched mesh. A piece with coincident representatives
contributes no ray. A join requires a positive length of
contact on exactly the same line. A third incident panel, a pair on
the same side of a plane or an internal edge excludes the connected
overlap from this rule. A panel resolved in isolation still counts
toward that test even if the assembly fit loses it. A triangle
of zero area supplies no wall. When several short rims face one
long side, the estimate for the long side checks which rim meets
its midpoint. Each short rim has its own estimate. An exposed
piece can keep the whole-side flag on even when a fold drops out
at a longer wavelength.

A fold contributes if either covering parent proposes it. A steep
fold at the midpoint can therefore keep a weaker fold farther along
the same side, even when the shorter parent would omit that fold.
Only a side supported by the assembly or by the isolated component
rule below can contribute an automatic ray. Elsewhere the ordinary
assembly estimates apply. Use `facet_segments` to inspect the raw
panel incidence.

For the two triangles in the partial join example above, the automatic
list contains both free thirds of the long base. The central third
contributes no ray. The explicit mask takes whole sides and can put
that third back even when it uses the same flags.

If design information resolves an ambiguity, pass a Boolean vector to
`ray_segments(a, mask)` in place of the wavelength. Use the side numbers
in `a.panels.edges`, including all copies of a partially overlapping side.
To remove a segment, clear every parent that selects it. To include one,
select any parent that spans it. The method reports an error if a chosen
side lacks a supporting segment. The automatic decision and its reasons
remain available for comparison.

A rotation can move a subdivision point slightly off the line. When
selected paths share their ends, the method also accepts a straight
join within a few units of floating-point roundoff. It checks each
set of sides that share cycles over the full span of that set. A
single common point or one bridge between paths cannot justify a join.
The points must have a resolved order on the longest coordinate
of the group and of each subdivided side. Otherwise the method uses
only exact overlaps for the group. If rounding puts a new interval
on top of another ray, the method splits the exact overlap and keeps
both sources. A genuine bend below the tolerance can be lost.
Proximity alone cannot combine parallel rays. No new points are added
at crossings. A collapsed triangle still flags
its sides in the input map. The method uses surviving panels alone to
count the walls that meet at a contact or crossing and to identify open
borders. A thin triangle attached to a resolved component cannot
introduce a new ray if the local fit discards it.

A whole component can be too thin for a wall fit. If it shares no
vertex with a resolved face and each side is either a border or a
regular pair, the selector keeps the exact panel segments. Copies
of a face resolved in isolation count once. Repetitions of a face
that already fails the local resolution test can still indicate
overlap and disable this fallback. The method proposes
rays along borders and folds at least as steep as `steepest_turn`.
Every physical label in that component stays undecided. A degenerate
side, overlap or junction prevents this fallback throughout the component.
The rule checks local incidence. Inspect `mesh_issues` for contacts
away from shared sides. A nonconforming junction may require remeshing.

If a small face passes the local area check but disappears at the
assembly scale, its long enough sides still constrain nearby marks.
The check uses sides longer than 128 times Float64 machine epsilon
times the longest edge of that face, and all sides of the isolated
components retained above. A positive-length overlap on exactly the
same line in the original coordinates leaves a surviving whole side
undecided with reason `:errors` if it had no earlier warning. A
shared point alone does not count. Only a retained side of a
discarded panel can shorten a ray on a neighboring rim. A shorter
side can still obstruct a join between two other walls. An explicit
mask continues to select the full supported side.

Two triangles sharing a side with four free borders provide no
independent estimate of curvature. A plane can fit four points to a
specified distance if the narrowest parallel slab through them has
at most twice that thickness. The selector tests all four face
directions and all three pairs of opposite edges. It adds a ray
when the measured fold exceeds roundoff and no such plane fits.
On an exact rectangular cell the method retains a seam estimate
on the diagonal if the ordinary panel tests support it. Both diagonals
must have the same midpoint and length in the input coordinates.
This is a convention for rectangular tilings. A seam estimate can
still be wrong if the patches bend between vertices. For other
isolated pairs the physical decision stays open even for coplanar
samples. For example, at $y=-1,0,1$ the smooth height $c y^2$ agrees with
$c y^2 + a(|y|-y^2)$ for any $a$. The second height has a jump
$2a$ in slope at the middle row.

A pair inside a curved wall can look flat by accident. If none of the
four surrounding sides supports a flat continuation, the method checks
for bending about two nonparallel sides. When the directions remain
distinct after allowing for position error, it withholds the seam
estimate. This leaves the ray choice unchanged. A smooth bowl can
lose marks under this test. A straight extrusion has only one bending
direction and need not lose its marks.

Physical decisions take account of single-precision export and decimal
rounding. The local estimate allows two units of single-precision roundoff
in each coordinate at the scale of the group, even when the input has
since been rotated in double precision. This convention can hide a fine
feature. Inspect `kind` and `turn` to see the actual folds. Groups far
apart have separate length scales. A small part attached to a much larger
part can still be unresolved.

A smooth wall and the faceted surface through its samples may account
for the same measured bend. The assembly method withholds a seam mark
on a part whose panel turn exceeds its roundoff bound, even when a fit
suggests omitting the ray. This reduces the number of marks on curved
walls. Conversely, a turn small enough to be lost in roundoff does
not establish that a hidden physical crease is absent.

A fold can be measurable in the stored coordinates but small enough
to disappear in an earlier single-precision export. On an interior
panel pair which the export tolerance would treat as flat, the assembly
method makes two more checks before marking a seam. Both use the
stored positions, even for a turn too small to affect a ray.

1. For the four corners in the working mesh, take the larger of
   the binary64 spacings at the source coordinate magnitude and the
   component size, expressed in the same units. A plane must fit
   within 16 such spacings of every corner.
2. Follow the two sides back to the input triangles. For each
   coordinate, take the binary64 spacing at the largest absolute
   value of that coordinate among their corners. Give each corner
   a box whose half-width along each axis is 16 of the corresponding
   spacings. A plane must intersect every box. An accurately stored
   height can resolve a fold even when it is tiny compared with the
   width of the mesh.

Joining two triangles can leave five or six different positions
in the input. The box test includes all of them. A side introduced
inside a triangle by subdivision has no corresponding input hinge.
For a normal `n` and box half-widths `r`, each projection can change
by `dot(abs.(n),r)`. The boxes admit a common plane when the range
of the center projections in some nonzero direction is at most twice
that value. The comparisons use integer coordinates and count equality
as contact.

If either check excludes the plane, a proposed seam becomes
undecided. This leaves ray selection unchanged. Rounding can
still hide a fold, and a crease below the wavelength allowance
can still be absent from the list of rays.

Rounding can make several adjacent triangles lie in one plane
even across a crease. A flat patch surrounded by gentle bends
can support a seam through an interior sample or through two
independently sampled straight borders. Each such border needs
consecutive segments shared with the same neighboring patch.
The two neighbors must be distinct. Without that support the
assembly method leaves the interior sides undecided. The
estimated rays stay available.

The assembly method also checks open tubes meshed in separate bands.
At a suspected gap it looks for two simple circular rims per band,
a common axis, and a radius that varies linearly with axial position.
The triangles must cover a full turn with consistent orientation when
mapped into angle and axial position. The bands must have disjoint axial
interiors. To estimate the axis, the fit uses the centers and normals
of all the rims. It checks the distance from each center to the axis
and the tilt of each rim over its own radius. This avoids extending a
small normal error across a long tube. If the facing planes differ
by less than the fitting uncertainty, a resolved radial step or
change of slope still exposes both rims.

Each band is fitted first to double precision. If that fails, the fit
allows for single precision up to the estimated coordinate resolution.
When both circles and the slopes agree, a shared vertex supports
omitting the rays on the two facing rims. A resolved gap, radial step
or change of slope retains rays. Without a common sample, an unbroken
tube can retain both rims. Either sign of a small axial offset gives
the same conservative choice.

Two exports of the same cross section can store a common vertex
at different precisions. If one band fits to roundoff and the other
lies on the single precision grid, the method checks for a matching
sample after rounding. A change of units by a power of two can
move samples outside the range of single precision. If needed,
try one binary shift that places every nonzero coordinate of the
rounded band in the normal range with both neighbors. The shift
must preserve the stored values exactly. The test then uses an
equally spaced angular and axial grid on the rounded band.
Every grid point must have one sample.
Each coordinate gives an interval of band lengths consistent with
its rounding cell, allowing for roundoff in the fit. The intervals
must share a positive length. For a cone, the radius at each station
follows the slope of the more precise band.

These are guesses. Both rim decisions remain open. An actual opening
can give exactly the same exported points as a continuous tube of a
slightly different length. Use a mask when the design specifies the
gap. Irregular sampling, a slit or a bent axis can defeat the fit.
If the bands cannot be fitted, the local gap test applies.

A candidate swept wall must have connected straight generators or closed
rings, with a consistent sequence of neighboring levels. The section can
be open or closed and can turn back along the axis. Facets meeting at an
additional center sample are allowed. Where both sides of a level have
sufficient support, the two fitted tangents estimate a jump. A separate
local test fits a quadratic height on each side of a mesh edge and checks
the predicted endpoint heights with both endpoints omitted. Poor
conditioning, inconsistent support and unresolved contacts can leave
the decision open. A profile fit can change a ray choice while the
corresponding decision stays undecided. For a weak fold the new method
can retain a ray when independent estimates from the quadrics and the
local turn balance agree on the jump.

A twisted tube may have a different apparent turn on each diagonal.
For an elliptic tube, the method looks for at least six points per
cross section and at least two steps of a single screw motion.
The same rotation and translation must predict every wall vertex
and follow the actual mesh connections. A cut can leave some triangles
missing. The sampled paths between the ends must remain intact. The fit
can suppress rays only between two wall triangles. It cannot remove
an open boundary or a cap rim. A tube deliberately made of twisted
panels can have the very same samples.

The default `steepest_turn` of 60 degrees excludes a full section of
six samples. The largest of the six turns is at least 60 degrees.
If the design specifies an ellipse with very coarse angular sampling,
the limit can be raised with `Settings(steepest_turn=pi)`. This also
allows sharper turns elsewhere on the mesh. Compare the two masks
before using the wider range. The selected model remains an estimate.

For open borders the 10% allowance on the turn stops at 180 degrees.
The gap test checks the full separation at both ends of the overlap.
A small projection onto each facet alone cannot make a wide slot
look like a narrow slit. The test still allows for the height of a
curved border above its chord.

The assembly method also traces a weak ridge across a sequence of
edges. Each edge needs its own slope estimate above noise. Two edges
can continue one another when their signed jumps agree to within a
quarter of the larger magnitude, the deviation from straight travel
is below a third of the steepest allowed smooth turn and there is no
branch. The method requires at least three consecutive edges. It
checks the first row of neighboring facets for a competing bend when
no independent slope fit is available. A raw chord turn must exceed the
combined bend of both rows. A fitted slope must agree with the bound
from fitting a wall across the edge. When the first row could account
for the fitted jump, the jump must also have the measured sign, stay
within the observed turn, exceed the configured uncertainty margin
and match the earlier estimate of its magnitude.

For a traced ridge with a turn up to 1.1 times `steepest_turn`,
the method checks its position against surrounding samples. It excludes
a strip around the edge, including both endpoints, and
fits a cubic background to the remaining samples on the two sides.
The model allows the slope jump to vary along the ridge and the ridge
to curve between the endpoints. The data must predict both endpoint
heights and the signed jump there. The height check includes the
effect of rounding in the normal direction. A poor position estimate
together with a conflicting jump can also defeat a vote based on the
first row alone. Incomplete samples or an ill-conditioned fit give no
corroboration. When the first row alone can explain the bend and
there is no independent slope fit, a trace requires this corroboration.

A ridge can also cross a sequence of smooth fitted sections. If the
local wall fit is unresolved, the residual slope jump must have the
sign of the panel turn and must not exceed its magnitude by more than
the local error estimate. Otherwise this trace alone cannot override
the smooth interpretation.

This check affects ray guesses on undecided sides. A rounded feature
narrower than the sample spacing can still look like a crease, and a
real corner between sampled lines can move the apparent ridge.

### A shallow sheet with two possible interpretations

A narrow smooth bend can give exactly the same stored vertices as a
fold. For example, sample the height `0.005abs(x)` at integer positions.
Replace the corner by a quartic over `|x| < 1/64`. Match height, slope
and curvature at the joins. The new height at zero is 0.000029296875.
Rounding to four decimal places gives the original samples. The
rounded sheet is smooth, although its triangles turn along the center.

**When a mark is withheld.** The local, profile and assembly interfaces
check for another surface through the samples of a single open sheet.
The check uses a one-to-one side map, one simple projected border,
connected vertex fans and a consistent projection of the triangles.
It skips holes, cuts and partial contacts. The narrowest principal
spread must be less than one twentieth of the next spread. Each
triangle normal must lie within 30 degrees of the plane normal. The
construction uses at least 30 vertices incident on triangles.
The local and profile fits leave out unused points and redundant
copies after joining. The reported vertex numbers stay unchanged.

In the fitted frame let `m` be the midpoint of the extreme heights,
`δ` their half range and `r` slightly less than half the shortest
projected mesh edge. At each vertex with height `z`, add the following
height to the plane at `m`, where `d` is distance from its projection.

```math
(z-m)\max(1-d^2/r^2,0)^3 .
```

The test checks all projected vertices for overlap of the disks of
radius `r`. If they are disjoint, the new surface passes through every
sample. Both derivatives through order two vanish at each disk rim.
The maximum slope is at most `96δ/(25√5 r)`. The curvature is at most
`6δ/r²`, from the largest absolute eigenvalue of the height Hessian.
Within each triangle the new height lies between the plane and the
height of at most one sample at each point. Comparing these limits
with the three vertex heights bounds the vertical difference from
the triangle. The full height range is a safe fallback.

The slope must keep any two normals within `steepest_turn`. The
vertical difference must be less than `tolerance * wavelength / 1.1`
and the combined bending less than `1 / (1.1 * wavelength)`.
A cylinder of radius one wavelength bends in one direction. A bump
at its center bends equally in both. The automatic check gives them
the same budget for the root sum of the squared principal curvatures.
This is the Frobenius norm of the derivative of the unit normal.
The bump bound is `6√2 δ/r²`. This comparison is a modeling choice.

**An alternative that follows the bends.** A set of bumps over a
single plane can be too far from a long, gently curved sheet. A second
test allows the slope to vary. In the fitted frame let $p_i$ be the
projection of vertex $i$ and $z_i$ its height. Divide all lengths by
the radius of the sample cloud. At each vertex, sum the oriented
triangle area vectors to get $N_i$. Try the gradient
$g_i=-(N_{ix},N_{iy})/N_{iz}$. It need only describe a possible
surface. The input need not include measured normals.

For any two samples set $h=p_j-p_i$, $b=g_i-g_j$ and
$a=2(z_j-z_i)-(g_i+g_j)\cdot h$. We seek a bound $K>0$ such that

$$
K^2\|h\|^2 > 2K|a|+\|b\|^2.
$$

This is the strict form of the [Le Gruyer interpolation criterion,
Eq. (1.1) and Theorem 3.4](https://arxiv.org/pdf/1706.02235#page=10).
For a finite set, the inequalities still hold at some $K_0<K$.
The result of Azagra, Le Gruyer and Mudarra gives a graph with the prescribed values and gradients
and gradient Lipschitz constant at most $K_0$. To obtain a twice
continuously differentiable graph, convolve with an even smooth
probability kernel of radius $\varepsilon$. The errors in value
and gradient are $O(K_0\varepsilon^2)$ and $O(K_0\varepsilon)$.
Choose disjoint disks of fixed radius $r$ about the samples. Within
each, restore the missing value $u_i$ and gradient $v_i$ by adding

$$
(u_i+v_i\cdot d)\max(1-\|d\|^2/r^2,0)^3,\qquad d=p-p_i.
$$

The Hessians of these corrections tend uniformly to zero. Thus the
Hessian norm can stay below $K$. The strict margin matters here.

The bound must hold even for pairs that share no side. Start with
the largest bound on the sides. With $\eta=10^{-9}$, the code uses

$$
\frac{|a|+\sqrt{a^2+\|h\|^2\|b\|^2}+\eta}{\|h\|^2-\eta}
$$

and skips this construction if the denominator is nonpositive.
For distance $d=\|h\|$, height range $Z$ and greatest sampled
slope $G$, the numerator is at most $4Z+6Gd+\eta$. The resulting
quotient decreases with distance. Its intersection with the current
bound sets the search radius. A grid locates nearby pairs. If more
than $2^{23}+128n$ pairs of $n$ samples are in range, the code
divides the radius by $\sqrt{2}$ and raises the bound to cover
the omitted pairs. This can make the test less conclusive.
These floating-point checks use a margin and do not enclose every
rounding error.

**Error within a triangle.** Append a point with barycentric weights
$\lambda_i$ to the pair inequalities. Let $q$ be its gradient,
$\bar g=\sum_i\lambda_i g_i$ and $e$ its height above the
interpolating triangle. Multiply the three inequalities by the
weights, sum and separate the squared distance from the mean. For
each sign $\sigma=\pm1$ this gives

$$
4K\sigma e+\|q-\bar g\|^2 \le
\sum_{i<j}\lambda_i\lambda_j
(K^2\|h\|^2-\|b\|^2+2\sigma K b\cdot h).
$$

Write $M(c)$ for the largest value of
$\sum_{i<j}c_{ij}\lambda_i\lambda_j$ on this triangle. Sort
the three coefficients as $p\ge y\ge z$ and put $d=z-(p-y)$.
The vertices give zero and the best side gives $p/4$ if $p>0$.
An interior maximum above these values requires $d>0$.
Setting the two independent derivatives to zero then gives

$$
M(c)=\frac{p}{4-(d/y)(d/z)}.
$$

Set $A=K\|h\|^2-\|b\|^2/K$ on each side. Dropping the square
on the left bounds the height error by the larger of
$M(A+2 b\cdot h)/4$ and $M(A-2 b\cdot h)/4$. Averaging the signs
bounds the slope by $G+\sqrt{K M(A)}$. Take the largest bounds
over the triangles. This uses the same error sign and the same
barycentric weights for all three sides of each triangle.
The graph must pass the same slope test as the bumps. Its principal
curvatures have magnitude at most $K$ in normalized units.
Multiply the height bound by the cloud radius and divide the
curvature bound by that radius to recover input units.

**Smoothing a shallow sheet.**
A third construction smooths the triangles themselves. Let $f$
denote the piecewise linear height. Check that $f$ has Lipschitz
constant at most $L=1/16$ in the projection. The facet slopes
control chords inside the disk. A chord across a recess in the
border also needs the bound on the heights of its two endpoints.

It suffices to check each border vertex against each nonincident
border segment. For two segments, move their endpoints along the
segments while keeping the projected difference on a fixed ray.
In the square of the two parameters this gives a line through the
tested pair. Along that line both the distance and the signed
height difference are affine. At an end of the line, one point
is a vertex or the distance vanishes. In the latter case the
heights agree. For parallel segments one can keep the difference
constant. Thus the inequalities at vertices suffice. Against one
segment, the squared projected distance minus the squared height
difference divided by $L^2$ takes the form

$$
A(1-t)^2 + 2Bt(1-t) + Ct^2,\qquad 0\le t\le 1.
$$

Subtract a margin from each endpoint coefficient. In a chart of
unit radius the margin is $10^{-9}$ times the chord length clipped
to $[10^{-9},1]$. Subtract their mean from $B$. The margin then
varies linearly along the segment. This lets a short subdivision
of a straight border pass the same slope test as a longer segment.
The test requires $A,C>0$ and $B>-\sqrt{AC}$ after the subtraction.

For wavelength $\lambda$ put $R=\lambda/2$. First consider samples
whose projected separations exceed $\lambda$. The check includes
pairs without a common edge. A grid search stops if it finds a
separation at most half the length of the shortest projected edge.
The flat patch test below can still handle such pairs.

Extend $f$ to the plane by taking the infimum of $f(q)+L\|p-q\|$
over points $q$ of the sheet. This agrees with $f$ on the sheet
and has the same Lipschitz bound. Smooth with a kernel of radius
$R$. In the unit disk its density is $4(1-r^2)^3/\pi$.
The mean radius is $\mu=128/315$ and the integral of the absolute
directional derivative is $D=256/(35\pi)$. Smoothing moves a
height by at most $\mu LR$, preserves the slope bound and gives a
Hessian norm at most $LD/R$.

Restore the original heights using the disjoint radial bumps above
with radius $R$. The unit bump has slope at most 2 and Hessian
norm at most 6. Counting both the smoothing and the corrections,
the height error in wavelengths is at most $\mu L$ and the slope
is at most $(1+2\mu)L$. The largest principal curvature times
wavelength is at most $2L(D+6\mu)$. Multiply by $\sqrt{2}$ for
the combined bound. These are sufficient bounds. A steeper sheet
or a closer pair can still admit a smooth interpretation.

**Closely spaced samples on a flat patch.** A single triangle can
contain extra samples far from the fold of interest. If the sheet
satisfies the stronger slope limit $L/2$, take every vertex with
another sample within $\lambda$ in projection. Require every
triangle within $3\lambda$ of that vertex to lie on the same plane.
The code compares planes exactly in the working mesh. It measures
the distance to the triangles themselves, including their interiors
and edges. In particular, a narrow gap in the border does not hide
a nearby triangle.

Give the entire disk of radius $R$ about each such vertex the
height of that plane before taking the infimum. The enlarged
domain still satisfies the slope limit $L$. To see this, let two
disk centers be $s$ apart and let their radii be $r,t$. An ordinary
sheet point counts as a disk of radius zero. When $s<3(r+t)$ the
two heights come from one plane. Otherwise their difference is
at most $L(s+r+t)/2\le L(s-r-t)$, and the distance between the
chosen points is at least $s-r-t$. The even kernel preserves
the height at every disk center. Only isolated samples need
bumps, so the preceding error and curvature bounds still hold.

**Isolated close pairs.** Two samples can share a correction
even off a plane. Suppose the slope bound holds with $J=1/48$
and use the same slope $J$ in the extension by cones.
Suppose every projected sample has at most one other sample within
$3\lambda$. Pair vertices at distance $d\le\lambda$. Use a
correction of radius $\lambda$ about each pair midpoint. These
disks are disjoint from each other and from the ordinary bumps
of radius $\lambda/2$ at all unpaired samples. Indeed, a midpoint
lies at most $\lambda/2$ from either member, and every third
sample lies farther than $3\lambda$ from both.

Write $x$ for the projected displacement from a midpoint divided
by $\lambda$, $r=\|x\|$, $g(r)=(1-r^2)_+^3$ and $e$ for the unit
direction of the pair. The correction is

$$
\lambda(a+b\,e\cdot x)g(r).
$$

The two height residuals at $x=\pm te$, with $t=d/(2\lambda)$,
determine $a,b$. Each residual is at most $\mu J\lambda/2$
in magnitude. Their difference is at most $2Jd$, since both
the original and smoothed heights have slope at most $J$. Thus

$$
|a|\le\frac{\mu J}{2g(t)}\le\frac{31J}{64},
\qquad
|b|\le\frac{J}{g(t)}\min\left(2,\frac{\mu}{2t}\right)
\le\frac{21J}{10}.
$$

For $t\le1/10$ use $g(t)\ge g(1/10)$. On $[1/10,1/2]$ the
minimum of $tg(t)$ occurs at one of the endpoints.

The linear part $(e\cdot x)g(r)$ has magnitude below $1/4$.
Its gradient norm is at most the larger of $g(r)$ and
$|g(r)+rg'(r)|$, hence at most one. Differentiating twice along
a unit direction bounds the second derivative in magnitude by
$6r(1-r^2)\max(3(1-r^2),1+3r^2)\le 24r(1-r^2)<19/2$ on the
unit disk. Including the smoothing, the height in wavelengths,
slope and principal curvature times wavelength are bounded by
$\mu J/2+|a|+|b|/4$, $J+2|a|+|b|$ and
$2JD+6|a|+19|b|/2$, respectively. Each fits within the original
convolution bound. The search checks second neighbors, with the
smallest projected triangle diameter as the initial cell width.
It stops if the smallest second-neighbor distance reaches half
that width or less.

**Clusters of any size.** A triangle can have a long side and
several very close neighbors near one corner. A bound based on the
length of the long side can then give a poor estimate of the height
error. Here the test controls the height throughout the projected
plane. It still needs a valid chart, a slope limit and compatible
sample gradients.

Measure distances and heights in wavelengths. Extend the sheet by
cones as before, this time with slope $J=1/32$. Write $f$ for the
extension. Take the area-weighted gradients from the tangent test.
Require their lengths to be at most $J$ and check the same pair
inequalities with $K=1/2$. A pair too close for the numerical
margin can prevent this construction.

At each sample $p$ with gradient $g$ form the two functions

$$
f(p)+g\cdot(x-p)\ \pm\ K\|x-p\|^2/2.
$$

At every point $q$ also form $f(q)\pm(B+K\|x-q\|^2/2)$, with
$B=1/200$. Each lower function lies below each upper function.
For two samples this is the pair test. For a sample and a point
at distance $d$, maximize the difference over displacement from
their midpoint. The result is at most

$$
3Jd/2-B-Kd^2/4+J^2/(4K)\le 5J^2/(2K)-B < 0.
$$

Two functions from the second family need only $2KB\ge J^2$.

Add $K\|x\|^2/2$ to every function. The lower functions are now
affine. The convex envelope of the infimum of the upper functions
lies above them. Its second difference in any direction $h$ lies
between zero and $2K\|h\|^2$. For the upper bound, approximate its
value at $x$ by a convex combination of upper function values with
mean position $x$. Translate all points by $h$ and by $-h$, keeping
the same functions and weights. Sum the two bounds and let the
approximation error tend to zero.

Subtract $K\|x\|^2/2$ again. The resulting height $F$ agrees with
the sample heights and gradients and stays within $B$ of $f$.
Its second differences lie between $\pm K\|h\|^2$. Smooth $F$
with an even probability kernel supported in radius $\rho/10$,
where $\rho$ is the smaller of one and half the closest sample
distance. The smooth height has Hessian norm at most $K$ and
differs from $F$ by at most $K\rho^2/200$. Its slope is at most
$J+\sqrt{2BK}$. Indeed, centered differences of $F$ over distance
$2t$ give the bound $J+B/t$, which also holds after averaging.
The derivative differs from that average slope by at most $Kt/2$.
Minimize the sum over $t>0$.

Restore the sample heights with disjoint radial bumps of radius
$\rho$. The final displacement from $f$ is at most $0.010$, the
slope is below $0.107$ and the Hessian norm is at most $0.515$.
Thus the same public bounds cover the entire cluster.

To inspect each construction, use

```julia
E = Evidence(points, triangles)
sheet_alternative(E, wavelength)                  # radial bumps
sheet_alternative(E, wavelength; model=:tangents) # varying slopes
sheet_alternative(E, wavelength; model=:convolution) # short wavelengths
```

Each call returns `nothing` when the construction is unavailable.
Otherwise `height` is the displacement bound in wavelengths and
`principal` and `combined` scale the two curvature bounds by
wavelength. Both flags require the height test. `directional`
applies the radius test in each principal direction. `automatic`
applies the combined test. One construction may pass only the
directional test while another passes both.

On a regular sheet, any construction passing the combined test
withholds interior crease marks. The assembly method applies this
test to regular sheet groups. It skips groups with tip fans, caps,
fitted domes, ellipsoids, internal joints, pending gap or aperture
tests, cuts, crossings or rims. The local and profile methods
check the input as a whole.

**Which seam marks can change.** The plane and tangent constructions
can dispute seams at a measured turn, including turns above $10^{-9}$
radians on sides treated as flat. They also check sides incident
on two nonparallel turns at one end and complete paths that pass
the geometric tests below. The convolution construction
checks a measured turn even on an isolated diagonal. It also
disputes a seam anywhere on a complete row containing a turn.
A row here runs between two border vertices along at least six
interior edges. At each step, each edge must be the other's unique
continuation within 0.05 radian in projection. The search stops
at a vertex with more than 96 interior neighbors.

Two arms of at least three edges each can also meet at an interior
vertex or at opposite ends of an interior span of at least three
edges. The path must be simple. At a single bend, a diagonal may
extend either arm one step beyond the bend before stopping in the
interior. With an intervening span, at least one arm must stop at
its junction. The other can extend one step, even to the border.
A seam on such a path is disputed even without a smooth fit. A
short groove along a segment can taper to zero at both ends and
leave every vertex in place. Its presence on one arm says nothing
about its presence on the next.

The local and profile interfaces also check rows on a projected
disk outside the shallow spread limit. A gap flag at a reentrant
border permits this check on the existing interior sides. It does
not permit a fit across the gap. A complete row enters the residual
test when at least one measured turn leaves a slope change above
the angular uncertainty and either the relative turn tolerance or
three times the fit error. If half the sides of some such row show
a fitted fold, a row with qualifying residuals on at least half
its sides is disputed when its net change exceeds two thirds of
the sum of the absolute changes, with a numerical margin. The
supporting row can be the same row or a different one.

A second check leaves out a nearly straight row. It fits a quadratic
plus absolute distance from the row axis to all other samples.
At least six points must lie beyond the row band on each side.
The rank test uses all the retained samples together. The row is
disputed if the fitted jump coefficient exceeds four residual
standard errors in magnitude and the mean height on the omitted
row agrees within two standard errors, allowing for error both
in the fit and on the row. These thresholds measure sensitivity.
They give no confidence level for correlated sample errors.
If the number of active rows times the number of vertices exceeds
$2^{20}$, all active rows are disputed without these fits.

These checks withhold a mark with reason `:facets`. A local fit
that already identifies a weak fold can retain `:weak`. The
binary ray choice stays the same.

A complete path can hide a narrow groove even on a flat drawing.
In the transverse and longitudinal coordinates $(x,s)$ of the
path, interpolate the path offsets with a twice continuously
differentiable curve $x=c(s)$. Use monotone interpolation on each
interval with zero first and second derivatives at its ends. The
other samples lie beyond twice the greatest path offset. For a
sufficiently small $r$, the following perturbation therefore
vanishes at every sample, with $d=x-c(s)$.

$$
\alpha |d|\max(1-d^2/r^2,0)^3
$$

Its slopes disagree along the curve. For fixed $r$, the added
height, slope and one-sided second derivatives can be made as small
as needed by reducing $|\alpha|$. The jump need not be large enough
to matter to a ray. The test can withhold real seams and real
creases. It cannot detect every hidden groove, particularly on
short or irregular tracks. The graphs do not preserve the boundary
between samples, certify clearance from other components or bound a
field error. Failure to find a competitor establishes no uniqueness.

**When a ray changes.** For a sheet wider than a wavelength, the
assembly method can change guesses on undecided sides. It tests
nearly straight paths that connect two borders. It fits a slope
jump over a plane or quadratic surface, holds out the entire path
to locate the intersection and checks the jump on both halves
and at different distances. A rounded turn lifts the center samples
relative to the outer slopes. The fit checks for this displacement
with and without transverse curvature.

A path has at least six interior sides and runs from border to
border. Its projected continuation must be unique in each direction.
The samples must advance along the path, stay close to a straight
line and have support on both sides. A single-line fit must be
unique. With several folds the method also fits their slope jumps
together over a quartic background. It rejects fits that lose
rank and removes weak jumps as a group before refitting.

The two axes of a nearly round sheet can turn when the points
are reordered. To keep this choice from deciding the rank of a
joint fit, group the background terms by degree. Multiply each
$x^i y^{k-i}$ by $\sqrt{\binom{k}{i}}$ and scale the group by
the root mean square of its column norms. Before the common
scaling, the inner product of two rows of degree $k$ is
$(x x'+y y')^k$. Both this product and the common scale are
independent of the axes. The same rule applies when omitting the
samples on a path and when testing the higher degrees below.

For $n$ samples and $m$ paths the initial screening threshold is
$\sqrt{2\log(nm)}$ times the larger of the estimated standard error
and the numerical margin. The residual scale is a diagnostic. Correlated data can invalidate
a statistical interpretation.

The joint test holds out each path in turn. It checks both halves
and two transverse ranges. A quadratic change of jump along the
path can reveal an interruption. For a quartic shoulder of half
width $r$ and slope jump $J$, the center lift is $3rJ/16$.
The estimated half width and the displacement of the intersection
must fit together in half the spacing to the nearest off-path
sample. The test allows two estimated standard errors on the lift,
jump and intersection and includes the spread of the path itself.
A hidden short interruption can still escape detection.

A separate check fits the two branches of each fold with all
screened paths omitted at once. It estimates their intersection
and tests at least five samples per path away from crossings.
To favor rounding, each sample must lie beyond both extrapolations
in the direction of the jump by more than the residual and
prediction margins. The latter includes both possible signs of the
transverse displacement. At distance $t$ from the intersection, the
predicted lift above the mean of the branches is

$$
J(3r+6t^2/r-t^4/r^3)/16,\qquad |t|<r.
$$

After division by $J$ this increases with $r$. Bisection matches
the mean measured lift, with the width confined between the row
and its nearest neighbors. The full model must reproduce all
heights used to estimate the widths. At crossings of retained
paths it must predict heights omitted from both fits. The margins measure uncertainty in
extrapolating the branches. They give no confidence level for a width.

**Several rows on a curved sheet.** The height direction of
the design can differ from the normal to the principal plane.
A row with a straight projection and a varying height lies in
a plane parallel to the height direction. The assembly method
fits these planes to the measured rows. A row that is straight
in space cannot determine its plane and casts no vote. If all
fitted planes are parallel, the method projects the principal
normal into their common tangent plane.

After estimating this frame, the method omits the screened rows and fits
a quartic background plus one term $J|d|/2$ for each row,
where $d$ is the signed transverse distance. It requires a
well-conditioned fit with residual norm below $10^{-9}$ in
units of the sample radius. A row can suppress a ray only if its
samples away from crossings have a common signed lift. That
lift must imply a shoulder narrower than the distance to the
nearest sample outside the row. The lifts must also account
for each crossing. A neighboring row with a varying lift
can contribute there within the range of its two neighbors.
Such a row cannot suppress a ray in this test.

Extrapolation into a large gap can magnify small errors.
With the projected positions fixed, write $AD^{-1}=QR$ for
the scaled fit to $N$ points, with $D$ the diagonal matrix of
column scales. If each fitted height can move by $\eta=10^{-9}$,
the predicted height at a row vector $a^\mathsf T$ can change by
at most $\eta\sqrt{N}\|R^{-\mathsf T}D^{-1}a\|_2$. The test
allows this change and the error in the measured height. It
uses the same bound with a coordinate vector to reduce the
available slope jump. Errors in the fitted frame or the
projected coordinates are outside this bound.

The fit also checks the precision of the original coordinates.
For $n$ sheet vertices let $r$ bound the rounding error of one
stored position in double precision. The method skips this fit
if $r\sqrt n$ reaches the residual limit. Moving a small object
far from the origin can therefore rule out the fit.

The choice affects only rays on undecided sides. A sharp
crease plus a smooth bump confined between rows can have
the same samples as the rounded shoulder. The two designs
then receive the same ray choices.


A gap can lift only a short part of a row. Where both branches
can be extrapolated, the joint fit checks for a local lift before
adding a whole track. It sums the excess beyond both branches in
the direction of the jump. It skips crossings and uses all windows
of power-of-two length and the full row. The
comparison allows for each line's departure from straightness.
A transverse displacement $d$ of a hinge of jump $J$ changes the
height by at most $|Jd|/2$. The method adds these allowances over
all fitted hinges. A remaining excess larger than the prediction
margin in any window blocks that addition. This check alone
preserves rays from the single-line and local tests. It cannot
detect a gap where the extrapolation fails. Short gaps and shallow
bends can pass undetected even with good support on both sides.

With too few samples between neighboring paths, the branch fit can
fail. In that case the method tries smaller sets, dropping the
weakest standardized jumps together. Ties can eliminate the
entire set. The fit can now reuse samples on discarded paths.
The method tests the discarded hinges together by restoring
their absolute-distance columns on this training set. With
$q$ restored hinges and $d$ residual degrees of
freedom, the reduced sum of squared errors must be at most
$1+2q\log(nm)/d$ times the enlarged model's sum, up to the numerical
margin. A last remaining path must pass with both quadratic and
quartic backgrounds. When the initial screening returns no
joint fit, each path must pass both tests on its own.

This test can withdraw rays along a complete track, including a
shorter trace, only when every affected side is undecided with
reason `:weak`, `:hidden` or `:facets` and has no fitted section.
A rounded profile mixed with a sharp fold can give the very same
samples as a narrower rounded profile. This ambiguity remains
even with exact coordinates.

All supported segments must already have a ray or be eligible for
one. Uncertainty in a local bend estimate can admit the full-sheet
fit on an undecided side. No fitted path can override a physical
decision or transfer across a cut. With $c$ candidate paths, the
method skips path fitting if $nc>2^{20}$. It skips the joint fit
if $nm^3>2^{20}$.

**When the steeper face switches sides.** A fold can twist until
its two slopes agree and then separate in the opposite order.
A test for a constant jump can miss the middle of that fold.
The assembly method also fits a height term $|d|(a+bt)/2$ along
each candidate path. Here $d$ is the signed transverse offset
from the measured polyline and $t$ runs from $-1$ to $1$ along
the path. The jump $a+bt$ must change sign. Both end values
must exceed the estimated scatter by a factor of
$\sqrt{2\log(2nm)}$ for $n$ vertices and $m$ candidate paths.

The fit starts with a quartic surface and adds paths in order of
their reduction in squared error, taking ties together. The reversal
must survive a sixth-degree background and a term in $d|d|$ for
shear. The method then omits the path vertices and extrapolates
the two faces. They must meet within the estimated uncertainty
where the slopes agree. A cubic jump and a search over intervals
along the path check for gaps. The fit also tests rounded shoulders
and a smooth bend through the path that meets the straight branches
at the larger of the two median spacings to the opposite vertices.
Each segment must have an opposite vertex off the path on each
side. A fan of triangles connecting vertices of the path itself
cannot supply these samples.

A complete twist can restore rays after the local test below.
It cannot displace a rounded track from the joint fit. Every
missing ray must be eligible for addition. A flat facet at the
reversal can initially suggest a seam. The method withdraws
disputed marks before checking which rays it can add.

Even a short path can expose a doubtful seam. On sheets with
at least five vertices and turns of both signs, the method
follows paths with at least two segments. It checks for opposite
turns at the ends. If an end segment is flat, the two adjoining
turns there must agree in sign. The turns along the path must
admit a monotone sequence within their angular uncertainties.
The method then withholds seam marks along that path. It also
withholds them along a fitted twist, where scatter can interrupt
the trend. Neither test establishes a crease.

A sufficiently narrow smooth bend can agree
with the fold at every vertex. Conversely, a rounded shoulder
can hide a small real jump. Neither a good fit nor a small
residual resolves those cases.

The method skips this search if $n\max(16,m)>2^{16}$. It stops
before fitting $k$ selected paths if $nk^2\max(16,m)>2^{20}$.
An ill-conditioned fit gives no support for adding rays.

A fold can taper into a smooth gap. For the physical decision,
the method follows a path across the sheet only when the continuation
within $\pi/8$ in the projected plane is unique in both directions.
Three consecutive fitted fold segments with the same jump sign give
one segment with support on both sides. If two such groups agree
in sign, intervening pieces without a fitted fold can no longer
receive seam marks. This check leaves the ray mask unchanged.

For the ray estimate on a gently curved path, the assembly method
subtracts a quadratic transverse offset and interpolates its residual
on the path. The combined slope must stay below one in magnitude
on each interval. The wall fits still use the original in-plane
coordinates. The fitted jump must retain its sign. With all path
vertices omitted, the height difference of the two extended walls
is quadratic across the path and affine along it. Opposite signs
on the two sides must persist beyond twice the estimated scatter,
within half the distance to the nearest off-path sample. At each
side the signed difference minus this allowance is concave along
the path, so both ends suffice. A cubic jump, gaps and smooth
shoulders provide competing fits as for a twist.

A curved trace can fill an internal gap only with two previously
selected consecutive rays at each end. It cannot extend beyond the
last ray. All additions remain undecided. A smooth gap can still
produce identical samples, even on both sides of the path.

A local test uses two rings of vertices around a ray. It compares
a sharp fold, a rounded fold, a quadratic bend and a mixture of the
two folds in the same thin-plate spline bending norm. The rounded
model must improve the fit beyond the residual scatter. A single
vote cannot erase a segment in a continuing ridge. Another aligned
segment must also favor a rounded turn. These comparisons are
heuristics. Quantization, correlated measurement error and transitions
narrower than one cell can still mislead these tests.

### Reading a fitted section

The local turn, the estimated physical crease and the ray choice answer
different questions. A ray can survive on an undecided side. The following
fits can change the proposed ray without establishing the physical label.

**A convex body with samples inside each flat face.** On a taper,
the triangles near the tip may leave the local direction of a ridge
uncertain. The selector can use the other samples when the whole
shell fits a set of supporting planes. Each plane needs a sample
surrounded by triangles of that plane, with no point outside it
beyond the fit tolerance. Each pair of adjacent planes must meet
along a single connected line. The selector can retain a ray
on a ridge with two or more mesh sides, even if another ridge
has only one. In that case it excludes planes touching an
unsupported tip interval. It can drop a ray inside a face only
when every ridge has two or more sides. Both choices apply to undecided
sides and assume that the body follows the planes. A tip
rounded between the sampled lines can give the same observations.

**A polygonal vault.** Some ridges turn less sharply near a tip
than the seams between successive rows of triangles. The selector
looks for two parallel polygonal sections around the tip. Every
straight side in each section must have an interior sample. Two
adjacent panels must meet along a unique continuation of the
ridge beyond the first section, with a larger turn there than
at the tip. The selector considers the ridges together. Each
continuation must already have a ray at the requested wavelength.
Every ridge in the fan must also exceed the turn threshold and
admit a ray. One fan cannot supply a missing vote for another.
The proposal preserves all physical labels. A smooth cap can
pass through the same tip and first section.

If the panels trace circular arcs, a third parallel section can
resolve the wall radius. The selector follows the triangles of
each strip between the same two ridges. In the plane normal to
a straight section side, let `h` be the depth below the tip and
`r` the distance from the tip axis. A circle tangent at the tip
has radius `(h²+r²)/(2h)`. The selector allows for rounding
and intersects the radius intervals from every sample in the
three rows. All rows must be on the near side of the equator.
To reconsider a ray omitted for wavelength alone, the entire
interval in every panel must lie above 1.1 wavelengths. If only
the next interval supports the spoke, that interval must carry a
crease mark.

Two consecutive intervals can disappear near the tip. The selector
can recover both when the third interval of every ridge already
has a ray. The turns must increase away from the tip, and
the path toward the tip must be straighter at each step than any
other nonflat continuation. A ray added by line growth cannot
support this test. If the local facet test misses a third interval,
quadrics fitted on either side must show a jump at both endpoints.
The jump and the signed excess turn after allowing for fit error
must each clear the wavelength threshold and the rounding allowance.
The selector leaves a definite seam, a ruling and a disputed
junction alone.

A short spoke can appear weaker than a crosswise seam. A line
extended from the corner can then turn onto a section and stop
partway along it. With the circular fit and the ridge supported,
the selector can remove that spur on the first section or, with
three intervals of support, on the second. It checks that the
line grew from the same corner, that each side is weak and
undecided and that the line ends inside the section without
meeting a branch. It preserves complete chords and rays that did
not come from line growth. These tests change ray choices only.
A faceted surface can have the same samples as the circular one.

**Samples near a tip.** A single edge on the far rim can bound a
triangular face of a fan. The selector can use that face to check
for uncertainty even if it lacks enough samples for a ray vote.
It cuts across the ridges of a fan with planes perpendicular to
the sum of the oriented face area vectors. If the far corners
share a plane, the cuts are parallel to it. Otherwise, each ridge
can end at a different depth. The selector checks that every ridge
advances inward and stops at the first far corner or the first
sample off the ridges, whichever comes first.

In this region, a smooth section can pass through the same points
on the ridges. For example, take an origin inside a transverse
polygon. Interpolate the radii of consecutive corners in angle with
zero first and second derivatives at each corner. Scale this smooth
section with distance from the tip. Blend back to straight chords
before the first transverse observation. This construction can lose
convexity. The tip itself can still be singular.

When both endpoints of a ridge segment lie strictly before this
cutoff after allowing for roundoff, the physical label stays
undecided. The estimated ray can still follow the sharp panel
model. This test uses one direction for each fan. Other directions
and other smooth models can give additional ambiguities.

**Extruded walls with interior vertices.** A cell may contain a
sample of the curved wall joined to its four corners. A chain of
such cells can turn sharply along the spokes of each fan. These
turns can occur on a smooth wall. The method checks the four faces
of every cell and the repeated section at each axial position.
On an open strip with at least four cells across and three along
the extrusion, it suppresses transverse rays below the steepest
permitted smooth turn when a section fit supports the extrusion.
The tangent of a quadratic through two rails and the intervening
sample may change from cell to cell, even when the two incident
facets agree. A resolved discrepancy then prevents a seam mark.
A true ridge between repeated samples can still be missed.

**Open extrusions.** A section that advances along a chord can have
a gradual bend and several sharp changes of slope. In a window of 9 to
48 stations, the method fits a quadratic bend and searches jointly
for up to three changes of slope. Where more than three isolated peaks
stand well above the estimated noise, it fits those peaks together and
can search for up to three more if the residual remains large. A smaller
`view_facets` limits the window. On a longer section the method processes
overlapping windows from both ends. Estimates that disagree leave the
local choice in place.

The fit tests whether a group of closely spaced readings can explain
apparent corners. Two quadratic fits to the surrounding samples can
locate a corner within a pair if their intersection is well determined.
A smooth bend can also account for several changes of slope in the
same direction. The algorithm compares their fit with a rounded bend
of the same total change, mean position and variance. These residual
comparisons affect ray choices only. Noise can move a guessed corner to
a neighboring station.

A small change of direction may precede the point of contact with a
curved panel. In this case six samples beyond a straight run can
determine a conic independently of the last point on that run.
In coordinates along and across the incoming line, the method looks
for a line through the last point tangent to the conic before the next
sample. Substituting the candidate line into the quadratic must give
a double root. Only one regular branch with a unique contact and a
resolved angle or a tangent continuation can supply a vote.
If the next sample still lies on the incoming line within the position
tolerance, a corner at that sample could explain the observations.
In that case the extrapolation supplies no vote at the previous sample.
If a tangent can touch the conic in the gap, the two stations are
both left undecided. A flat strip of triangles can hide a real fold.
For example, the line `y = 3x/64` can meet `y = -x²/2` at zero.
The same line can also turn at `x = -1/8` and follow `y = x/16 + 1/512`
to the point of tangency at `x = -1/16`. At multiples of `1/8` the
sampled profiles agree. A drawing can settle this choice.

The conic must also miss the current sample's tolerance disk. The
constant term of its equation must exceed the sum of upper bounds
on the magnitudes of the linear and quadratic terms inside the disk.
If both directions of traversal produce candidates, neither gets a vote.

A regular zigzag illustrates a second ambiguity. With an odd number of
stations, one sign of second difference occurs more often than the other.
The fitted quadratic can then account for all the turns of that sign.
Adding hinges only at the remaining stations reproduces the samples
exactly. If every interior station shows a resolved reversal relative
to its neighbors, the fit lacks independent observations of the
background curvature. The sparse fit then leaves the local choices
in place.

An open corrugated sheet admits a separate test. The large measured
turns must lie along parallel lines. Projecting along those lines must
give a chain whose even and odd stations lie on two distinct parallel
lines, with room for measured drift. The test checks every segment
of every interior fold. It uses those lines as ray hypotheses and
leaves the fold labels undecided. A smooth oscillation through the
same extrema can give exactly the same observations.

Two changes of slope in the same direction at consecutive samples
give exactly the same heights as one corner between them. At integer
positions the functions `max(0, x - 0.25)` and
`0.75max(0, x) + 0.25max(0, x - 1)` agree. The model cannot locate
the corner in that interval. The section fit then leaves the local ray
choice in place. No mesh edge follows the interior corner exactly.

**Swept sections.** When a sequence of parallel rings has a consistent
triangulation, the method compares the paths of corresponding vertices.
On a closed tube, opposite strips can look like two extra caps.
For each proposed pair the rims must have the same number of vertices,
and the triangles between them must form complete bands. The method
checks the cycles and the links between them. It uses this fit only
if one pair passes these tests.

A strip with uniform diagonals may admit two ways to pair the rings.
Short links can switch tracks when the section rotates. The method
therefore tests every sequence of cyclic shifts allowed by the triangles.
It minimizes the sum of squared distances from each interior vertex
to the linear interpolant of its neighbors at that height. Dynamic
programming keeps the two best sequences ending at each shift.
The separation test allows errors in both position and height along
the fitted axis. If the scores overlap, the method falls back to the
shortest links only when each band has a clear minimum in root mean
square length. A different cap normal can change this comparison.

It tests quadratic motion with zero or one common change of slope, and
motion with rotation, scale and drift. The two axes of a turning ellipse
can grow at different rates. The method estimates a rotation from each
pair of registered rings and tests a constant rotation rate over the
whole tube. It fits the paths again in the rotating frame and checks
the tangent jump at both ends of each chord.
Changes in the directions of stretch can bias the rotation estimate.
The method refines it using the whole sequence. Uneven sampling can
also move the average point away from the physical center. In that
case the method looks for one point attached to the section that
follows a quadratic path.

Uneven stations can make a short triple appear to bend more sharply
than the true joint. For three stations with adjacent spacings $a,b$,
a position error of at most $p$ changes a second divided difference by
at most $2p/(ab)$. This is the sum of the absolute coefficients times
$p$. A quadratic path plus a single hinge at a sampled station has
constant second divided difference except on the triple centered at
the hinge. If two consecutive comparisons of neighboring triples
exceed the sums of their error bounds, the two comparisons have just
one triple in common. The method tries its center as the joint and
checks the fit at every vertex. This argument assumes fixed stations,
fixed registration and a common quadratic coefficient on both sides.

A change in just one radius of an ellipse can leave the two faces at
a pole coplanar. For a fitted quadratic path with a slope change,
the method uses all stations to estimate the jump. For fixed station
positions, multiplying the position tolerance by the sum of the
absolute least squares weights gives a bound on the effect of sample
error. The method tests the change against the fitted tangent at
each end of the chord. A resolved change can suggest a ray even if
the chord direction hides it. The sampling model and the stations
are inferred, so this test cannot certify a physical crease.

On a turning tube, two triangles may compare the normals at opposite
ends of a long side. For a resolved polar section the method also
compares normals at equal positions along that side. On the two ruled
patches their dot product and signed cross product are quadratic.
Bounds on all three Bernstein coefficients must support a turn below
the configured limit, with this extra test restricted to acute turns.

The method checks individual sample residuals, fitted chord lengths
and the oriented area between stations.
A positive area can still hide contact between opposite sides. For
these fits the method also checks that each fitted polygon stays
simple. It checks the winding about the center or tests separation
of nonadjacent sides throughout each interval. If the search runs out
of subdivisions or pair tests, the method withholds this fit. The
local ray choice may remain. Use `mesh_issues` to check the input
triangles for intersections. The fits give no guarantee that an
interpolated surface is embedded.

A smooth polar section must wind once, keep a positive radius and have
enough samples to resolve the fitted angular harmonics. A second test
checks for the same polygonal corner repeated around the section.
Identical samples can describe a panel joint or a continuous curved
wall. The method can withhold the label even when it proposes a ray.

**Through holes in a closed part.** A thin triangle on a round bore
can turn sharply relative to its neighbor. The selector looks for two
circular rims on separate flat portions of the part. At each rim the
flat face must extend away from the bore. The intervening triangles
must cover a cylinder once, without folds in angle and height.

Each closed sheet is checked separately after welding. Two parts
that meet only at a vertex have separate face counts and vertex
counts. A loose sheet near the part cannot change those counts.
For a thin plate, small errors in the fitted centers can make the
line between them nearly useless as an estimate of the bore axis.
The selector combines this direction with the two rim normals.
It weights the center direction by the squared center separation
and each normal by the squared radius.

The same rims can bound a polygonal hole. To test that alternative,
project both sets of rim vertices onto a common cross section. A wall
sample strictly between the ends can rule out the prism spanned by
these points if it projects beyond their convex hull. The selector
requires such samples in directions that no semicircle contains. It
compares their radial support with that of the nearest rim angles
and allows for coordinate uncertainty. Samples confined to the rims
or to straight chords do not pass this test.

This fit can remove a guessed ray between two bore triangles. It
preserves the rim choices and supplies no definite physical label.
If the wavelength exceeds the fitted radius including the positional
allowance, the selector can report `:wave` on an undecided wall side
even when the fitted cylinder suggests omitting the ray.
Other faceted walls can pass through the same samples. Use known
edges of a manufactured part when available.

**Changing cross sections.** A tube can change shape as it turns.
If no single polar shape fits all the rings, the method fits both
transverse coordinates by Fourier series in the registered sample
index. The highest order is limited by `passes` and by the need for
three samples beyond the number of coefficients per coordinate.
The test requires a supported motion along the tube. Three consecutive
samples on a straight segment at the same position on neighboring
rings give evidence of a flat strip and block this interpretation.

Between each pair of fitted rings the method interpolates the coefficient
matrices linearly. A common change of coordinates makes the midpoint
first harmonic the identity. The test bounds the variation of this
harmonic plus the sum of the other matrix norms weighted by their
orders. The sum, including an allowance for position error, must stay
below one. For two points on the unit circle, the distance between their
kth powers is at most k times their distance. The bound thus keeps each
interpolated section simple and regular.

A passing fit can remove a guessed ray between stations. It preserves
physical marks, cap rims, resolved local jumps and supported ridges.
The fit gives one smooth interpretation. A faceted tube or a finer
angular oscillation can pass through the same vertices.

The displacement of a ring can turn outward at one end of an edge
and inward at the other. A test at the midpoint can then miss the
fold. The method projects the jump in velocity onto the in-plane
normal to the fitted section at each endpoint. It keeps a ray if
either projection exceeds the error allowance and leaves the physical
mark undecided. This check distinguishes that motion from vertices
sliding around a smooth wall.

Uneven sliding can also give equal signs at both ends. The method
tests the velocity change around the entire ring. It represents the
tangent and the velocity change by trigonometric polynomials of order
at most d. Their signed area has order at most 2d. The Euclidean norm
of its values at 4d + 1 equally spaced angles bounds its magnitude
everywhere. The method uses this bound and the minimum section speed
to check for a purely tangential change within the position allowance.
Where a straight chord suggests a fold and the fitted ring shows only
sliding, the method omits the ray and withholds the mark.

**A weak fold around a whole ring.** At fixed stations with equally
spaced material angles, suppose every section is an ellipse and each
vertex track is quadratic with one common hinge. At the hinge, both
the angular tangent $T$ and the jump $J$ in velocity contain only a
constant and first harmonics. Their signed determinant in the section
plane is a trigonometric polynomial of degree at most two. A single
nonzero value prevents it from vanishing on any open arc. Averages
can miss the fold when expansion on one side balances contraction on
the other.

The code checks the fits at all stations. At each node it compares
the determinant magnitude with
$p\|J\|+e(\|T\|+p)$, where $p$ is the position allowance times
$\sqrt{2}$ and $e$ is the jump error from the full fit. The bound on
the tangent follows by Cauchy–Schwarz on the first harmonic weights.
The local station spacing can understate $e$ when samples cluster
at the two ends. The axis and the stations are held fixed in this
calculation.

Sampling a stationary rippled cylinder at changing angles can give
the same points as a changing ellipse. A supporting tangent at a
smooth convex point leaves both neighbors on one side. For a new
ring-wide ray estimate the fitted jump must leave the two chords on
opposite sides at a resolved node. The same determinant test applies
with the chord in place of the tangent and twice the position allowance
in place of $p$. When all jumps admit local supporting lines, the
method leaves the earlier ray guess in place. The support test can
also withhold a guess on a rotating fit using a spacing estimate.
These checks only affect ray estimates. Geometry between samples,
the section model and the angular registration remain uncertain.

**Scattered samples between elliptical rims.** A swept wall can
retain the end loops and an interior loop while the other samples
fall at different heights on each strip. When no earlier wall
analysis supplies a section, the method looks for a single interior
loop parallel to two opposite end planes. It fits each rim as a conic.
A displaced hub or a nonuniform sampling of the rim need not give
the ellipse center.

The model interpolates the centers along a straight line. It assumes
constant aspect ratio and uses the shortest rotation between the
principal axes at a constant rate. Scaling the two coordinates by
reciprocal factors makes a section circular while preserving area.
The angles and heights of the side triangles must cover one turn
with consistent orientation. No triangle may jump over the interior
loop. The code fits a quadratic radius on each side without using
the loop itself. Both fits must predict every point on the loop,
and the two slopes must differ by more than their estimated errors.
The method withholds the proposal if a pair of cubics meeting with
a continuous derivative fits either the radius or its square within
the residual allowance. A faster twist, a change of aspect or a
smooth transition between measured heights can violate these
assumptions. This test proposes rays and leaves the physical label
undecided.

**Irregular spacing on a surface of revolution.** A short chord
near an end can hide a shallow change of slope. For a monotone
height profile with at least seven stations the method looks for a
single peak in the distance from the endpoint chord. If the radii
fit two straight branches, a linear combination of the radii
measures the slope jump and vanishes on every pair of quadratics
with a common tangent at that site. The sum of the absolute weights
times the estimated radial error sets the threshold at fixed
heights. The local mesh turn must also agree with the fitted angle.

Conversely, a long gap can create apparent corners on a smooth
profile. If the local fits found no interior corner, the method
checks a cubic radius and a pair of quadratics with a common tangent.
It uses a smooth fit only if the radius stays positive and the
two-line tests at all plausible peak locations fail. It can then
suppress rays at unresolved stations. A short transition between
stations can still contain an unseen crease.

**Motion between samples.** The jump in velocity can be tangential
at every vertex and still change the normal between vertices. If
the vertex test and the continuous bound disagree, the method checks
the quarter points and the midpoint of each interval. A resolved
normal jump there supports a ray. An unresolved test leaves the
earlier guess in place. Both outcomes withhold the physical label.

A tangential displacement also admits another fit. The product of
a low-order tangent and a low-order speed can require more harmonics
than either factor. The method fits each ring as the central curve
plus its derivative times a scalar trigonometric polynomial. The
scalar is zero on the central ring. Both neighboring strips can
then meet that ring with the same tangent plane, even if the scalar
changes slope there.

The method checks every sample and bounds the change of each
interpolated curve. It multiplies the maximum tangent magnitude
by the slope bound for the scalar and adds the maximum scalar
magnitude times the slope bound for the tangent. As in the section
test above, the total perturbation of the first harmonic must
satisfy the chord bound. If this interpretation fits, the method
prefers it for ray tracing and leaves the central joint undecided.
The positions alone can hide a small fold, especially if stations
cluster away from the joint. When the tangential fit leaves a residual,
the method can also fit a scalar displacement along the tangent rotated
through a right angle. It bounds this second term in the same coordinates
as the first. This introduces a factor equal to the operator norm of the
quarter turn in the coordinates of the first harmonic. The two bounds
together must still satisfy the chord condition.

The primary endpoint check in both moving frames tests the normal
velocity jump at each end of the edge. For a quadratic path it
uses the larger of the local spacing estimate and the error from
the full fit. In the separate check for a chord that crosses a
zero of the normal jump, the endpoint comparison uses the full
error when it is available.

A weak expansion or contraction can accompany a much larger
tangential motion. In this case the method checks for a tangential
jump above the full error allowance at one or more samples. It also
requires the normal component to have the same sign at every sample
and to exceed the error estimated from the largest fit residual and
a floor for roundoff.

For a central section of angular order $d$, orthogonality gives a
squared norm $2\sum_{k=1}^d k^2/n$ for the weights of the derivative
at a sample. For $n$ positions each displaced by at most $p$, the
tangent can therefore change by at most $p\sqrt{2\sum_{k=1}^d k^2}$
at fixed angles. The normal and tangential tests include this error.
The residual can understate a systematic error in the samples, so
the method uses this comparison to propose rays and leaves the
physical label undecided. The profile and assembly classifiers also
allow for roundoff at the 30° threshold used to explain an uncertain
label.

Two walls with exactly the same sampled tracks can still have
opposite physical labels along the entire joint.

Some triangulators split side panels into four triangles. A vertex
at the mean of the four corners adds no independent measurement of
the wall. A flat trapezoid can also be divided about any point
strictly inside it. For an off-center point, the method checks the
four boundary edges, parallel sides, distance to the plane and clearance
from each side. It uses eight times the position tolerance of the ring
fit for these distance checks. On warped panels it retains the test
against the four-corner mean. The analysis allows a mixture of divided
panels and ordinary diagonals.

It can recover rings in parallel planes from two open
rims or from two caps that each have one central vertex. It checks
successive alignments against one common shape.
A sequence of small distortions can add up to a real fold. If the
common shape fails this test, a joint fit to the paths of the vertices
can detect a change of slope even at constant mean square radius.
It measures the jumps along the ellipse normals at both ends of
the chord.

When the sections have one common shape, the method
can detect several separated slope changes in the root mean square
radius if most stations support the same quadratic bend. Incomplete
rings, large errors in vertex positions and changes in cross-section
shape can defeat this check. A smooth interpretation of the side cells
also requires agreement with an ellipse at each ring and with the
positions of the inserted points. If the quadratic bend fails,
the method can also fit a polynomial radius of degree five or six
and up to three separated slope changes. This test uses 9 to 48 rings.
It checks the changes of secant slope as well as the radii and requires
at least three residual degrees of freedom. This leaves room for zero,
one, two and three changes of slope at 9–10, 11, 12 and 13 or more
rings, respectively, at those polynomial degrees. On 7 to 12 rings
the method also tests a lower degree if this frees enough coefficients
for a change of slope. For each such fit it reserves three residual
degrees of freedom, checks every radial residual against twice the
position tolerance and rejects conflicting sets of joints. A regular
conic or a smooth polynomial with comparable accuracy can veto the
proposed change of slope. If a positive, regular branch of a conic fits at
the coordinate tolerance, it also supplies a smooth interpretation
between the rings. Near a cap or on a short sequence, a smooth bend
can still absorb a real corner.

**Flat panels at a fold.** A jump in radial slope can cancel the
bend of the wall. For instance, the radius `1 + x² - h|x|` has the
same value at `-h`, `0` and `h`, although the one-sided slopes at
zero differ by `2h`. The two panels beside the middle ring then
lie in one plane. Further rings can reveal a change in slope. When
the fitted jump crosses the chord, the assembly can select a ray
even on an exactly flat pair of panels and withholds a physical
label. With too few rings, a fold may remain undetected. The reported
panel turn still refers to the input triangles.

**Changes of panel subdivision.** A trapezoid can be split along
either diagonal or at the mean of its four vertices. This changes
the triangles available for estimating curvature. On a regular ring
the diagonals can also suggest a rotation of one ring relative to the
next. In the fit with a common shape, if several alignments are possible,
the method prefers a unique one with no rotation within the position
tolerance. Otherwise it leaves the alignment unresolved.

**Closed elliptical shells.** A thin ellipsoid can be well sampled
overall even when a few local quadratic fits near its tips are
unreliable. The selector checks a closed mesh for a single ellipsoid
with a regular outward normal at every vertex. If the original fit
lacks support, the method can rescale the coordinates by the measured
spread along each principal axis. It increases the position tolerance
in the fit by the largest amplification and checks the final radii
against both the original measurements and the rescaled fit.
A fit that needed this rescaling must agree with the positions to
within roundoff after the gradient converts radial error to distance.

Mapping the fitted ellipsoid onto a sphere gives an angular sampling
test. Each triangle must fit in a spherical cap of angular radius less
than half the allowed turn. A cap can be supported by the three corners
or by two corners at opposite ends of a diameter. All faces must have
consistent orientation, and the sum of their solid angles must cover
the sphere once. The test also limits the original facet turns to
`steepest_turn`. A passing fit can suppress a tentative ray. The same
points can describe a faceted solid. No physical label follows from
this test. On coarse, thin shells the measured turns can exceed the
default 60 degrees even when the generating wall is smooth. Use a
higher limit only with evidence that smooth turns that large are
possible. A higher limit can also conceal real folds.

A fold can lie along the middle of a closed shell with elliptical
sections. The selector looks for a closed ring in a plane through
the mean vertex position and normal to a principal axis. It requires
samples on both sides and checks that no side crosses the plane
away from that ring. Let $t$ be the absolute axial distance from
the plane, divided by its maximum. For a transverse position $v$,
the method fits $v^\mathsf{T}Hv + P(t) = 1$, with $H$ positive
definite and $P$ a quartic with zero constant term. A nonzero linear
coefficient gives opposite derivatives on the two sides of the plane.
Projecting out the other columns of the fit bounds the effect of its
residual on this coefficient. The sign must survive the addition of
two more powers. A correction at the middle ring alone must not
explain most of the discrepancy above the rounding allowance.

An independent ellipse fit at the middle ring sets a stricter
residual tolerance. At that precision the selector requires a
polynomial profile or a simple angular law. Write $u$ for the
squared transverse radius in the coordinates of this ellipse and
$r^2=u+kt^2$ for the squared radius after an axial rescaling. The
angular law takes $r$ or $r^2$ to be affine in the absolute direction
cosine $c=\sqrt{k}\,t/r$. Its value at the middle ring is one.
A measured pole fixes the other endpoint once the scale is known.
The selector checks every radius after solving for the scale.

A competing smooth law replaces $c$ by
$(\sqrt{c^2+w^2}-w)/(\sqrt{1+w^2}-w)$ with $w>0$.
It can oppose an unresolved ray when the rounding is measurable and
the fit agrees with all samples. On either side of the ring a local
quadratic fit can also support a smooth interpretation. A transition inside an unsampled
interval can still be indistinguishable from a sharp fold. An uneven
distribution of vertices can also move the estimated center or
rotate the estimated axes. The fit only guides the ray choice.

**Noisy end disks.** On a closed mesh with two fan centers the
method follows successive rings out to each rim. It tests a plane
through the sampled disk. The scatter in height and the radial
scatter within rings must be comparable. Correlated changes in
height, inverted triangles and repeated angular folds can rule out
a flat disk. The fit checks angular frequencies up to half the rim
sample count on rims of at most 256 vertices. These checks assume
roughly independent measurement errors. They give no confidence
level. A weak fold can pass as noise. A disk fit can drop an
unresolved ray between rings and leaves the physical label open.

**Irregular samples between circular rings.** A pair of coaxial caps
can locate the axis even when neighboring points have different heights
and the second moments of the mesh suggest a different axis. If the
earlier section tests give no answer, the selector also looks for a
change in tangent at an interior ring. Each side of the ring needs
samples out to the next ring, with at least six distinct heights and
no gap as large as a third of the band. The selector checks that the
rings form closed cycles and that no triangle spans a whole ring.

Write $x$ and $y$ for axial and radial displacement from the joint,
scaled by the axial width of one band. A line or circle through the joint
satisfies $n_x x + n_y y = b(x^2+y^2)$ for a unit normal $n$ and a
constant $b$. The fit allows $b$ to vary as a polynomial in $x$, trying
degrees zero through five in order. Each added coefficient requires
two more distinct heights. Projecting both coordinates away from the
columns $(x^2+y^2)x^k$ leaves two residual vectors. Projecting these
onto the axial residual gives the two components of the tangent up
to a common factor.

The selector checks the residual at every sample and rejects a vertical
tangent or a switch to the other radial branch at a sample. It proposes
a ray when the two tangent estimates differ by more than their estimated
angular uncertainty times `certain`. Closely spaced samples can give a
misleading estimate of the tangent. The test adds the next two powers of
$x$ to each fit and checks whether the angular intervals still separate
in the same order. For these enlarged fits the interval on each side
must contain the angle of every tangent consistent with the allowed
residual on that side. The uncertainty accounts for the
position tolerance in the projection with the fitted basis held fixed.
It cannot bound the effect of changing the axis, the basis or the
underlying shape. The proposal alone cannot establish a physical crease.

If the tangent test finds no jump, one smooth meridian can explain
several apparent folds. With at least nine sampled heights and no gap
as large as one seventh of the span, the selector checks a quadratic
radius with one localized bend or a sinusoid. A sinusoid needs four
samples per period even at the largest spacing. The fitted radius must
stay positive throughout the band. Agreement with all the radii can
remove an unmarked ray guess on the lateral wall. This comparison
preserves both rims and any resolved jumps. A narrow transition
inside a gap can still look like a fold.

**A short oscillating profile.** With ten to twelve rings the method
can also test a quadratic radius plus one sinusoid and up to three
separated changes of slope. The changes can have either sign and must
have the same magnitude. A combination has seven continuous parameters,
including frequency. The method searches over the ring indices and
signs. At each trial frequency it fits the remaining parameters by
least squares. It refines the local minima on the frequency grid and
compares the best fit with the smooth fit and the runner-up.

The fitted oscillation must span more than a quarter of a cycle
and less than one cycle over the strip. No radius can miss by more
than twice the position tolerance. A smooth polynomial, a conic or
a rounded transition can veto the fit. The linearized model must
still resolve the slope change and frequency after removing any
interior ring and its mirror by index. With ten samples, removing
two leaves one more observation than the number of fitted parameters.
With nine samples even a smooth transition as wide as the largest
gap can give the exact samples of an apparent fold. With thirteen
or more rings the polynomial test already has room for three
separate slope changes above a degree-six background.

A rounded profile and one with a fold can also agree on ten rings,
even when the transition spans more than one interval. Their smooth
oscillations can have different frequencies. The method therefore
fits a second family with a freely moving rounded transition. It
tries the logarithm of the hyperbolic cosine, the fourth root of
one plus the fourth power, and the square root of one plus the
square. The argument is the distance in height from the center
divided by the transition width. The width ranges from three
quarters of the largest ring spacing to half the strip length.
The smooth oscillation may cover a quarter cycle to two cycles.
The radius must remain positive between samples. If the search finds
a smooth curve that matches every radius within twice the position
tolerance, the method proposes no interior fold from this fit. The
search minimizes the sum of squared residuals. It can miss a curve
that meets the tolerance at every station.

When the rings support a fold and nearby triangles suggest a seam,
the method keeps the ray and withholds the physical label. These
checks compare a finite set of shapes. Other smooth profiles can
pass through the same samples. Unequal slope changes, noise and
closely spaced folds can still lead to missed or extra rays.

**Shorter ripples.** If these fits give no answer on ten to twelve
rings, the method also tests a single jump on a cubic trend with a
sinusoid. The ripple must span more than one cycle. The largest
spacing must cover less than a third of a period. These eight
continuous parameters leave at least two residual degrees of freedom.
The method tests the sensitivity to the jump and frequency with
each interior ring withheld in turn. It checks that the jump exceeds
the smooth bend over the adjacent intervals, allowing for uncertainty
in all three radii. The other locations and the fit without a jump
must give distinctly larger residuals.

A rounded profile has an extra parameter. The method prefers it
if every error is within twice the position tolerance and also
within twice the norm of the ripple residuals, allowing for the
precision of the frequency search. The search starts at every
interior ring. A less accurate smooth fit can still fall within the
position tolerance. The selected ray cannot establish that a fold
is present.

Repeated grooves can defeat a test for isolated changes of slope.
The method checks for flat runs at two radii separated by more than
100 times the position tolerance of the ring fit. There must be at
least two runs at each radius, each with at least two rings. Every
run lies within four tolerances of an extreme radius. Every sample
between runs must lie within four tolerances of the line joining
their ends in the plane of radius and height. If the runs alternate
and span the strip, the method proposes rays at both ends of each
ramp. Rounded grooves can give the same samples. The test therefore
supplies no physical label.

If the radius laws above give no answer, the method can use a common
estimate for a whole ring. This requires at least seven rings, verified
elliptical sections, consistent rotation and drift, and confirmation
that any inserted points pass the subdivision checks. The method
divides the change in the radial secant slope by the distance between
the two outer stations. A kink at one station contributes to only one
of these second divided differences. A rounded shoulder can affect
several neighbors.

The method compares each magnitude with the Euclidean norm of up to
two neighbors on each side. It allows for errors in the radii and
requires more than the fraction `crease_part` to remain unexplained.
At the first and last interior rings it also extrapolates the bend
of a cubic radius from the next two estimates. A bend larger than
both counts as a reversal if it opposes the nearest estimate and
the extrapolation. The more distant estimate can lie across an
inflection. Before using a local peak on ten to twelve rings the
method checks again for a smooth oscillation. It tries starting the
rounded transition at each interior ring because a smooth shoulder
can produce a peak far from its center.

These tests guide the binary ray choice. Close folds can hide each
other. A sharp but smooth transition can still look like a crease.
On sparse rings, check a weak fold with both ray choices before
relying on the field.

**Weak ridges.** A smooth bend can mask a jump in the tangent plane.
An additional fit uses points on both sides of a strip around a candidate
edge. It predicts the two endpoint heights and the jump in slope using
an implicit polynomial. Both endpoints stay out of the fit. The frame
still uses their positions. For a ray to change, neighboring sides
must identify one another as continuations and give compatible votes.
One short strip between two such continuations can complete the ridge
if the local fit also supports it. This step cannot bridge two adjacent
gaps. An explicit height fit can veto a conflicting prediction. The
two fits use the same data. Their agreement is a consistency check.

A second check can fill a single gap between rays supported by
different local fits. The residual turns of all three sides must
exceed the wavelength threshold. The two outer turns must agree
with the middle turn to within a quarter of its magnitude. An
implicit fit must predict a jump of comparable size at the gap,
and all three local fits must locate the ridge on the observed
sides. Each end must have one closed fan and a single outgoing
ray. The test requires a one-to-one correspondence between the
original sides and those used in the fit. Competing connections
at the same vertex are discarded. A new ray cannot support another
connection. The physical decision stays `:undecided`.

On a rail joining two caps, the transverse profile and a local tangent
fit can resolve the same jump. A wider fit can then reach a second
corner and miss the rail. The method retains the proposed ray in
this case. Closely spaced samples, a narrow rounded shoulder or perturbations near the
coordinate resolution can change the guess.

**An arch between two straight flanks.** Sometimes only one chord
samples each flank. A tangent fit on either side of a rail then lacks
enough points. The assembly method checks for two parallel flanks
joined by a base with a steep turn at each end. At least seven points
must fit one ellipse along the remaining arc. The fitted normals
must rotate in a consistent direction at steps below the turn limit.

A small angle can be an artifact of the fit. The method bounds how
much the normal can move when the arc samples move within the position
allowance. It first uses the fifth singular value of the conic fit,
then uses the fitted gradients to bound the residual at each sample.
It also allows both ends of the flank chord to move. If the normal
still has a component along that chord, the method can add a ray on
an undecided rail. The bound assumes that the arc is elliptic and
the flanks are straight. A different smooth wall can pass through
the same vertices. The physical label stays undecided.

**Nearby folds and rounded shoulders.** On an unresolved chain the method
also fits two patches through the endpoints, with and without a change
of slope. It removes the outermost transverse samples for the second fit.
A stable jump can support a ray. If only one wall loses samples, the
wider fit must also explain the measured heights to the straightness
tolerance. Five equally spaced heights can agree with both a sharp
fold and a quartic. A jump that moves can also indicate a
second fold nearby. The method then tries a second change of slope at
several offsets on either side. Comparable fits must agree on the first
jump. The second line serves only to check the first one.

A smooth shoulder can give a large turn. The method checks whether
a smooth polynomial divided by a positive quadratic fits the samples
more closely than a single fold. A competing pair of folds can prevent
removal of the ray. If the smooth fit fails, a change in the estimated
jump between patches alone cannot eliminate the ray. The wider patch
must also disagree with the measured jump, with evidence of bending
beneath the turn. These extra checks only affect guesses on undecided
edges. A narrow bump can still add rays and a real fold can still be
missed. Changing a cell diagonal can change a guess. Check the drawing
or sample more densely near such edges.

**Cropped height fields.** The four sides of a rectangular sheet can
reveal the sampling directions even on a curved surface. The method
checks the boundary planes and verifies each projected cell, including
its two triangles. It compares a cubic transverse profile with and
without a slope change at a sampled column. Both fits allow a localized
smooth bend of unknown center, height and width. The available shapes
are a Gaussian, a hyperbolic secant and the reciprocals of one plus
the squared or fourth power of the scaled distance. The method also checks for a rounded corner
whose curvature is proportional to a power of the reciprocal of one
plus the squared distance. Both the largest height error and the root
mean square error must be small. A single inverted or nearly collapsed
triangle in the projection disqualifies this model.

The cubic fit needs at least nine transverse samples. On a regular grid
the method pools the rows. If the heights cannot separate into two
profiles and a bilinear term, every row must reproduce the pooled
choice. On a perturbed grid the method uses the measured coordinates
and a cubic surface on grids with up to 33 points in each direction.
For regular profiles with more than 33 samples, the largest fourth
differences propose the search locations. Only columns aligned through
all rows can carry a proposed fold. In either case disagreement with an earlier label
can remove a mark. A line one cell from the boundary has support from
the fitted background across the sheet and very little local support.
Treat it as a ray hypothesis. More than one fold, a different kind
of shoulder or a change between sampled lines can invalidate the fit.

**Unequal steps and crossing folds.** When the vertices fall on a
complete rectangular grid after projection, corresponding rows need
only share their sampling positions. One direction can have a fold
while the other has a different fold. The method fits each direction
separately. It requires at least five samples along both axes and at
least nine along one. It rejects repeated stations, missing cells and
a change of order in the projection.

For a profile of 9 to 33 samples the method compares smooth polynomials
of degrees 3 to 6 with a polynomial of degree at most 5 plus a change
of slope at one measured station. It projects out the polynomial by QR
factorization. The residual of each proposed fold is then a scalar
multiple of the projected absolute value function. Two samples on
each side must support the chosen station. Competing stations or an
unresolved change of slope can prevent a choice. The fit also checks
for smooth bumps, rounded corners and, with at least ten samples,
a sinusoid of unknown phase and frequency on a quartic background.
An exact low-degree fold can fit the same samples as a more flexible
smooth model. The preference for the simpler fit is a ray hypothesis.

The height can include a separate quadratic in each row. After removing
these quadratics, variation between rows must agree with the proposed
profile. A change in fold strength must follow the same projected
absolute value function. A shorter profile can support a quadratic
or, with at least six samples, a single change of slope on a quadratic
background. The arithmetic tests allow for the original coordinate
spacing before translation to the local frame. Scatter between the
rows after the quadratic fit also estimates how precisely a simple
fold can match their mean. This guards against a more flexible
smooth fit interpolating the mean of rounded samples. A grid vote adds no
definite physical label. If the local fit remains unresolved, a grid
vote for a smooth profile withholds the seam label even if the measured
turn could be due entirely to rounding.

A fold may end where a second fold crosses it. On a complete grid with
6 to 33 samples along each axis, the method projects a quadratic out
of every row and column. On each axis, a single measured station must
account for all remaining changes of slope. The jump size must vary
linearly on each arm from the junction to the boundary. The method
omits an arm only if every sample along it supports zero jump. A zero
at the junction alone leaves both arms possible. This test does not
locate a termination between sampled stations.

On a grid with unequal steps, one transverse fit can fail even when
the other direction fits smoothly. The method then checks two further
possibilities on measured rows of 9 to 33 samples. They can change
a ray guess or withdraw a mark. Neither adds a definite label.

When the rows repeat up to a tilt and a height shift, their common
profile may be a single convex or concave bend. The test requires
a continuously differentiable interpolant. The magnitude of its
second derivative may reach twice the mean slope change per unit
distance between the first and last chord midpoints. Each span
restricts the slopes available at the start of the next one. The
method also compares the local change of slope with the bend inferred
from neighboring stations. Near an end it has only one such neighbor.
It can omit a ray when the discrepancy is below the fraction set by
`crease_part`. A small physical fold can still fit the same data.

A fold can also change strength along the sheet. Subtracting the
mean transverse profile cancels any common background. After removing
a quadratic from each row, one measured station must explain all the
remaining changes. The strength of the fold can vary linearly or
quadratically along the station line. On each interval the fitted strength
must vary by more than the uncertainty. The check includes the midpoint
so that a change can be detected even when the end values agree. Other folds shared by all rows can remain hidden.

A narrow rounding can resemble a sharp edge to high precision. The
method withholds the extra ray vote if a correction at the proposed
station explains most of the discrepancy above the arithmetic error.
An even sharper rounding can reproduce all sampled heights exactly.
These models supply ray hypotheses and give no bound on field error.

**Plate rims and junctions.** A single triangle can give a poor normal
for a whole plate. The assembly method fits the plane to the plate
vertices and checks each distance. At a steep rim it looks for more
samples across the adjoining wall. A narrow strip alone can be part of
a rounded wall. At a nonmanifold junction a facet search stops because
the adjoining face is ambiguous.

The physical labels are estimates. Two different walls can have the same
samples, and a crease can run between sample lines. The method cannot
recover that missing geometry. Inspect design information at critical
edges and compare the field with and without disputed rays. Wavelength
controls a geometric tolerance. That tolerance gives no guarantee on
the error in a scattered field.

## Folds sampled along a chain

Use `chain_rays` only with extra information about the design and the
meshing process. Suppose a physical fold must follow at least `minimum_sides`
distinct whole interior sides. After projection onto some plane, each
successive turn along the fold is at most `max_turn`. Each incident panel
normal makes an unsigned angle of at most `max_tilt` with the projection
axis. The directions must have nonzero projections.

For example, the following call assumes at least three sides per fold,
projected turns of at most 0.05 radians and panel tilts of at most 30°.

```julia
a = MeshAnalysis(points, triangles)
r = chain_rays(a, wavelength; minimum_sides=3, max_turn=0.05, max_tilt=pi/6)
r.edges[r.removed]    # guessed rays excluded by the chain test
r.upper               # upper bound on the chain size in sides
r.segments            # retained intervals with their source sides
```

The test treats a seam and a crease of the panels alike. Each candidate
side must have two regular incident triangles. Zero in `upper` means
that a boundary, junction, overlap or collapsed face took the side
outside the test. Exact copies of a vertex share a representative.
To find possible continuations, the walk ignores zero-area faces and
counts identical triangles once, even with opposite windings. Thus a
duplicate cannot hide a continuation. The filter still skips sides
whose original incidence was irregular. Neither a partial side nor a
turn across a gap extends a chain.

The method removes a guessed ray only on an undecided interior side
with reason `:weak`, `:facets`, `:errors` or `:hidden` and a positive
upper bound below the minimum. A measured fold on one diagonal can be
real. So can a short connection between longer folds or a small ring
with sharp turns. The sample coordinates alone do not justify the chain
assumption. Use the ordinary `decide` and `ray_segments` calls when
those features are possible. Definite marks and rim choices survive
the filter. Use `r.segments` for a partial join. Passing `r.ray` as an
explicit mask requests whole sides, including their flat contacts.

### Which turns can continue a chain

At a vertex let $u,v$ be the two unit directions pointing outwards.
Write $b=\cos(\text{max tilt})$ and $c=\cos(\text{max turn})$.
Since a side is perpendicular to each of its incident panel normals,
its projection has length at least $b$. Its component along the axis
has magnitude at most $\sqrt{1-b^2}$. The projected outward directions
must be nearly opposite. Hence

$$
u\cdot v\le 1-(1+c)b^2.
$$

Let $w=u\times v$. Its component along the axis is the oriented area
of the projected parallelogram. Its magnitude is at most
$\sqrt{1-c^2}$. For each of the four unit panel normals $m$, resolution
of the axis along and across $m$ gives a second necessary condition

$$
b\,|m\cdot w| \le
\sqrt{1-b^2}\,\|m\times w\|+\sqrt{1-c^2}.
$$

Both tests can use unnormalized integer directions. Compare signs
before squaring. In the second test write the inequality as
$\sqrt{X}\le\sqrt{Y}+\sqrt{Z}$. Reject only when
$D=X-Y-Z>0$ and $D^2>4YZ$. All coordinate comparisons are exact on
the stored points. Both angular limits are in radians in $[0,\pi/2]$.
Round each positive limit out by one step in Float64. Bound its cosine
from below by the Taylor polynomial through degree 22, rounded down
to a multiple of $2^{-56}$ and clipped at zero.

Each interior side gives two directed states. Join compatible states
at their common endpoint without immediate backtracking. Remove
terminal states in turn and propagate the longest remaining walk to
their predecessors. Any state left over can reach a cycle. Bound the
length of a chain through a side by the sum of the two directed lengths
less one, counting a cycle as unbounded. Cap the result at the number
of distinct sides in its connected group of compatible transitions.

This is an upper bound. Different turns could require different
projection axes, and a walk can revisit a side. The search retains
these possibilities. At vertices with more than 128 regular interior
sides, the search allows every turn except immediate backtracking.
This can retain more rays. The algorithm stores incidence lists and
counts the remaining exits at these vertices. With two or more exits,
every incoming state has a continuation. Only the last two removals
can make a state terminal. The directed states take space proportional
to the number of sides. Including the incidence lists and the check
for duplicate faces, the walk uses space linear in the total number
of input points, triangles and sides.

## Physical edges under curvature and position bounds

A survey or a drawing can constrain the possible normals even on a
nonconvex, irregularly triangulated wall. Before using `bounded_edges`,
establish the following facts independently of the observed mesh turns.

* After merging equal stored coordinates, each regular two-face side
  has the intended incidence. Every true position lies within distance
  `position_error` of the stored Float64 point. Include conversion and
  survey errors.
* At each true corner of a triangle, place two open balls of radius
  `radius` tangent to its patch, one on each side. Neither ball contains
  another true corner of that triangle. A scalar radius applies to all
  triangles. A vector gives a radius per input triangle. A sufficient
  condition on a graph over a convex domain is a Hessian of operator
  norm at most the reciprocal radius. Taylor's remainder bounds the
  normal displacement by the squared chord length divided by twice
  the radius.
* At a vertex use a consistent local orientation for the physical
  normals. Each has nonnegative dot product with the corresponding
  oriented triangle normal. A patch has one normal for the two sides
  that meet at a corner.
* On a seam the normals agree at both ends. On a crease the gap between
  the two unit normals reaches at least `minimum_jump` at one end or
  both. This is **chord length** on the unit sphere. An angle $a$ gives
  $2\sin(a/2)$. Supply a lower bound, allowing for rounding. Leave
  `minimum_jump` at zero if a crease could fade out at both ends.
  In that case the test never infers a new seam.

All three parameters must be finite and exactly representable as
Float64 numbers. Round radii and minimum jumps down and positional
errors up when preparing bounds. A false premise can give a false
answer. Detected contradictions raise `ArgumentError`, but the tests
cannot establish that a compatible surface exists.

```julia
samples = [(0.,0.,0.), (1.,0.,0.), (0.,1.,0.), (0.,0.,.5)]
faces = [(1,2,3), (2,1,4)]
weak = bounded_edges(samples,faces; radius=.75)
strong = bounded_edges(samples,faces; radius=nextfloat(.75))
e12 = only(findall(==((1,2)),weak.edges))
@assert weak.decision[e12] == :undecided
@assert strong.decision[e12] == :crease
@assert strong.excluded[e12][1]
```

The calls differ only in the assumed radius. At the origin, the three
measured chords restrict the absolute components of a common unit
normal to $2/3,2/3,1/3$ for the smaller radius. The farthest corner
of this box is exactly one unit away. For a strictly larger radius
the box contains no unit vector. That excludes a seam.

### Reading a bound

The edge and triangle maps match `facet_edges`. Each entry in
`lower`, `upper` and `excluded` has two values in the endpoint order
of `edges`. The first two enclose the physical gaps. The third flags
an endpoint where the common normal cannot exist, even when the
reported lower bound is zero. A false flag leaves the question to the
other tests. At boundaries, junctions, overlaps and degenerate sides
the bounds are NaN. These sides remain `:undecided` unless you
supply a label. The result has no automatic ray mask.

For measured chords $u,v$ from one corner, let $r$ be the radius,
$d$ the position error and $n$ a physical unit normal there. When
$2d<r$, each of the two measured neighbors must stay at least $r-d$
from the true ball centers. Moving the corner to its measured
position gives a distance of at least $r-2d$. Squaring gives

$$
2r|n\cdot u| \leq \|u\|^2 + 4d(r-d).
$$

A common normal must satisfy the single-chord inequalities for
both faces. Let $u$ be their common side and $v,w$ the other two
chords from the same corner. A single displacement $p$ of that
corner affects all three chords. For example, the measured end of
$v$ stays at least $r-d$ from $p+rn$. Squaring and using
$\|p\|\le d$ gives

$$
n\cdot(v-p)\le d+\frac{\|v\|^2-2v\cdot p}{2r}.
$$

Use the opposite sign on $w$ with radius $s$ and add. The unknown
$n\cdot p$ cancels. Reversing both signs gives the other bound,

$$
2rs|n\cdot(v-w)|\le s\|v\|^2+r\|w\|^2+4rsd+2d\|sv+rw\|.
$$

When $2d<\min(r,s)$, the code also applies this inequality to $u,v$
and $u,w$. For $u$ both radii apply. In the coordinates
$(n\cdot u,n\cdot v,n\cdot w)$ the single-chord bounds form a box.
The difference bounds clip its faces. A simultaneous shift of all
three coordinates leaves every difference unchanged, so every
vertex lies on a box face. For independent chords, the squared length
of the candidate normal is a convex quadratic in these coordinates.

Both measured face normals must have nonnegative dot product with
one choice of sign for the candidate. Keep every vertex that meets
this condition. The orientation constraints can introduce new
vertices on either plane of zero dot product. On such a plane,
either sign is allowed for that face. Choose the sign that agrees
with the other face. The code checks the section of the box and
its cuts by intersecting pairs of slab boundaries in the plane.
It skips a section if the two original in-plane projections
already force the length below one there. This accounts for every
possible maximum, even when both orientation constraints are tight.
A maximum strictly below one excludes a common normal. Equality
permits contact. Integer arithmetic suffices after rounding
$\|v/r+w/s\|$ upward in steps of $2^{-52}$. For dependent chords
this test leaves the question open.

For an individual triangle the same argument gives

$$
2r|n\cdot(u-v)| \leq \|u\|^2+\|v\|^2+4rd+2d\|u+v\|.
$$

The inverse Gram matrix of $u,v$ turns the two dot products into
the squared length of the projection of $n$ onto the triangle.
Maximizing this convex quadratic over the clipped rectangle bounds
the distance between the physical and measured normals. For $2d\ge r$
the face uses only the orientation assumption. Compare directions
by adding or subtracting their angles on the unit sphere. For
chords $a,b$ in $[0,2]$ the chord of the angle sum or difference is

$$
a\sqrt{1-b^2/4}\ \pm\ b\sqrt{1-a^2/4}.
$$

Use the sum only up to a half circle and the difference only
down to zero. Thus the upper bound is 2 if $a^2+b^2\ge4$, and
the lower bound is 0 if $a\le b$. The code squares the expression
and uses integer square roots to round the two bounds outward
in steps of $2^{-52}$.

The same displacement between true endpoints occurs in both
triangles. Write $u$ for the measured edge, $q$ for the true one,
$w$ for the difference of the physical unit normals and $D=\|w\|$.
For radii $r,s$ put $\rho=1/(2r)+1/(2s)$. The tangent balls imply
$|w\cdot q|\le \rho\|q\|^2$. Equivalently, $q$ lies outside the
two open balls centered at $\pm w/(2\rho)$ of radius $D/(2\rho)$.
For $D>4d\rho$, reducing this radius by $2d$ encloses the uncertainty
in the two measured endpoints. Thus
$|w\cdot u|\le \rho(\|u\|^2-4d^2)+2dD$.

Let $K$ bound the component of $w$ perpendicular to $u$. If
$\|u\|>2d$, inserting the last inequality in
$D^2\le K^2+(w\cdot u)^2/\|u\|^2$ and completing the square gives

$$
D\le 2d\rho+\|u\|\sqrt{\rho^2+K^2/(\|u\|^2-4d^2)}.
$$

The right side also exceeds $4d\rho$, so the bound holds for smaller
jumps as well. To compute $K$, write the perpendicular part of each
physical normal as $z_i m_i+y_i l_i$, where $m_i$ is the panel normal
and $l_i$ the in-plane unit vector perpendicular to the edge. The
clipped rectangle gives $z_i\ge Z_i\ge0$ and $|y_i|\le Y_i$. With
$C=\|m_1-m_2\|$ and $Y=Y_1+Y_2$, use

$$
K^2=(1-\min(Z_1,Z_2))^2+(C+Y)^2.
$$

Indeed, the squared distance between the two $z_i m_i$ terms is
$(z_1-z_2)^2+z_1z_2 C^2$. The cross term adds at most $2CY$ because
$|m_1\cdot l_2|$ and $|m_2\cdot l_1|$ are at most $C$. Projection
along $m_1-m_2$ gives the sharper inequality
$D\ge C(Z_1+Z_2)/2-Y\sqrt{1-C^2/4}$, since the transverse
directions project with the cosine of half the turn.

The projected normals give a second bound. Their angular
departures from the measured normals are at most
$\arctan(Y_i/Z_i)$, with a right angle allowed for $Z_i=0$.
If $A_i$ bounds the absolute component along $u$, the projected
length is at least $T_i=\max(Z_i,\sqrt{\max(0,1-A_i^2)})$.
Let $c$ be the chord between the projected directions and let
$x,y$ be the projected lengths. Then

$$
(x-y)^2+xy c^2\ \ge\ (x+y)^2c^2/4.
$$

The left side is the squared distance of the projections. It is
convex in each length separately. Use the angular lower bound on
$c$ and $x+y\ge T_1+T_2$ to bound $D$ from below. For the upper
bound on $K^2$, take the angular upper bound on $c$ and evaluate
the left side at the corners of $[\min(T_1,T_2),1]^2$. At zero
length choose the measured direction. Retain the smaller of the
two estimates of $K^2$.

Around a closed vertex, consecutive patch normals form a closed
polygon. Each gap is at most the sum of the other gaps and at least
any other gap minus the remaining sum. A seam sets both endpoint
gaps to zero. If one end of a known crease cannot reach the prescribed
minimum, the other end must reach it. The code revisits affected
vertices until these deductions stop changing the bounds.

A shared corner also links the displacement constraints. Faces joined
through regular seam sides at that vertex have one physical normal.
The group test collects the single-chord and within-face bounds
for each triangle. The two-face test above handles differences
between chords on distinct faces.
It tests the same restrictions on the two groups joined by a proposed
seam. Excluding all unit normals rules out that seam. A contradiction
within a required group raises an error. These deductions work on open
fans too. Faces that meet only at a point stay separate, and a label on
a boundary or junction does not join the faces across it.

For each slab $|a\cdot n|\le b$ with $b>0$, take the two points
$\pm a/b$. The support of their combined convex hull in direction
$n$ is the largest $|a\cdot n|/b$. Thus every unit normal violates
some constraint exactly when the hull contains the unit ball strictly
inside it. The test compares the squared distance of every supporting
plane with one, using integers. Contact at distance one still allows a
normal. A feasible direction alone does not establish a seam or show
that the full survey is consistent.

### A thin panel next to a known seam

A narrow triangle can give a poor bound on the normal at a hinge.
At either endpoint, follow the other side of this triangle if that
side is a regular seam. The next triangle has the same physical
normal there. Its two chords may constrain that normal more closely.

Write the three measured spokes in traversal order as $u,v,w$, with
$v$ on the seam. Orient the measured normals along $u\times v$ and
$v\times w$. This order follows the shared side in opposite directions
in the two triangles, regardless of the input winding. Each triangle
gives a spherical cap as above. The two outer spokes $u,w$ can give a
third cap. Apply their own radii to their individual projection bounds
and the two different radii to the shared displacement bound.

For nonparallel outer spokes let $a$ be the unit vector along
$u\times w$. Let $p$ bound the squared length of the projection of the
common unit normal $n$ onto the plane of $u,w$. For $p<1$ the possible
normals lie in two caps with axes $\pm a$ and angular radius at most
$\arcsin\sqrt p$. The sign still matters. A measured unit panel normal
$m$ requires $m\cdot n\ge0$. If $|m\cdot a|>\sqrt p$, only the cap
with the sign of $m\cdot a$ can satisfy this condition. Indeed, the
nearest point of the opposite cap is more than a right angle from
$m$. At equality both signs remain possible for that panel. If the
two panels require opposite signs, the side between them cannot be a
seam. This also tests an isolated pair of panels.

For the chosen sign the chord radius is at most
$\sqrt{2-2\sqrt{1-p}}$. Retain the cap only when the orientation is
determined. Compare each available cap on one side of the target
hinge with each on the other, reversing the second traversal to give
consistent orientations. Use the angle between the axes and the two angular
radii to bound the possible separation. Add both radii for the
upper bound and subtract both for the lower bound, clipping the
angles to $[0,\pi]$. Intersect the resulting chord intervals with the
existing bounds. A positive lower bound contradicts a declared seam.
This calculation crosses at most one regular seam on each side at
a time. It also uses seams found during the fan checks.

### Completing a partial drawing

Give matching labels where declared sides overlap along a straight
line for a positive length. For instance, if $B$ lies between $A$ and
$C$, a crease on $AC$ conflicts with a seam on $AB$. Both forms of
`bounded_edges` check this condition in the measured coordinates before
applying the curvature bounds. An endpoint in common is allowed.
Position uncertainty does not merge nearby lines. Use this check
only when the overlapping intervals stand for the same physical
segment. Distinct curved arcs can share a measured chord. Treat those
arcs separately.

Two known seams can determine a missing crease on a measured wall.
Consider the four panels below. On each side of $x=0$ the wall follows
$z=|x|(5-y)/8$. A side confined to either patch is a seam. Along the
fold the gap at $y=1$ is $8/\sqrt{80}<1$, at the center it is
$10/\sqrt{89}>1$ and at $y=-1$ it is $12/10$. Thus each half of the
fold reaches a gap of one at one or both ends. On either patch the
normal displacement across a chord is bounded by $|\Delta x\Delta y|/8$,
at most its squared length divided by 16. This justifies radius 8.

```julia
X = [(0.,0.,0.),(0.,1.,0.),(-1/8,1.,1/16),(1/8,1.,1/16),(0.,-1.,0.)]
F = [(1,2,3),(2,1,4),(1,3,5),(1,5,4)]
a = MeshAnalysis(X,F)
limits = (radius=8, minimum_jump=1)
seams = [(3,1)=>:seam, (1,4)=>:seam]
base = bounded_edges(a; limits...)
b = bounded_edges(a; limits..., design=seams)
e = findfirst(==((1,5)),b.edges)
@assert base.decision[e] == :undecided
@assert b.decision[e] == :crease
rim = [side=>:crease for side in a.panels.edges if 1 ∉ side]
segments = confirmed_segments(a,[rim;seams]; limits...)
@assert length(segments.edges) == 6
```

The bound on edge $(1,2)$ rules out a seam and places the required
gap at vertex 1. The two given seams leave $(1,5)$ as the only edge
that can close the polygon of normals. The last call also declares
the four free edges to be part of the requested outline. A missing
outline label would leave the selection incomplete.

## What exact convex samples determine

Use `convex_chords(points, triangles; exact_boundary=true)` only when the
positions are exact samples of the boundary of one convex solid with
nonempty interior. A crease has at least two supporting planes, a seam
has one and an interior point has none. The test concerns each **open
straight segment** between listed endpoints. A supporting plane through
any point of that segment also contains both endpoints. Thus the
classification is constant along the open segment. A rounded surface,
or even a curved physical crease, can pass through both endpoints and
leave that segment entirely inside.

Only sites used by nonzero triangle sides count. Equal positions merge.
The direct call requires finite, losslessly representable Float64
coordinates. For `convex_chords(a; exact_boundary=true)`, the premise
applies to the coordinates already stored in the `MeshAnalysis` object
`a`. Integer predicates work on those binary values. Even a small
rounding error in the measurements can invalidate the premise. An
interior sample contradicts it and raises an exception. A computation
that finishes cannot establish it.

Let P be the convex hull of the samples. A supporting plane of a
compatible solid at a sample supports P there as well. Suppose first
that P has dimension three. A facet is a whole planar face of P.
A sample strictly inside that face fixes its plane in every compatible
solid because P contains a planar disk around the sample. The result
lists such sample numbers in `witnesses`, with zero for absent entries.
A sample strictly between the ends of a hull edge keeps the entire edge
on the boundary, even if the sample lies outside the segment queried.

| Hull facets common to both endpoints | Possible dispositions |
|---|---|
| None | Interior only |
| One | Seam, also interior if that plane is unfixed |
| Two | Crease, also seam unless both are fixed, also interior if neither is fixed and the hull edge has no sample strictly between its ends |

These alternatives are exact for each side individually. Different
sides can require different solids. To see sufficiency, P itself gives
the seam for one facet and the crease for two. In the following
constructions take the hull with one extra point. Every original sample
must retain at least one supporting plane.

* For one unfixed facet, move a point from its relative interior just
  beyond its plane. Every sample on this facet also lies on another
  facet. The extra point stays strictly below all those other planes.
  The former seam becomes interior.
* For a hull edge with an unfixed facet, move a point from the relative
  interior of the edge along the other facet's plane, just beyond the
  unfixed one. A neighborhood across the edge now lies in one face.
  The former crease becomes a seam.
* To make a hull edge interior, move that point just beyond both
  adjacent planes at once, along the sum of their outward **unit**
  normals. This direction has strictly positive dot product with both.
  Every supporting normal along the edge is a nonzero nonnegative
  combination of these normals. The extra point therefore removes every
  support there. If both planes are unfixed and no sample lies strictly
  on the edge between its ends, every sample has another supporting
  facet. As above, take a short enough step to preserve all other planes.

For planar or collinear samples, add independent apexes to form a
three-dimensional pyramid or iterated pyramid. The original hull is a
face. Incidence among the original sites is independent of the apex
positions. For necessity one can choose these apexes inside any
compatible solid. For sufficiency use the constructions above with no
sample at either added apex. Only original sites can fix a plane.

Read `possible[k]` for the three flags. A single true flag determines
`decision[k]`. Otherwise the decision is `:undecided`. These tests make
no assumption about sampling density or wavelength and give no field
error bound.

### Several known chords on one solid

Use `constraints` for facts about **straight segments**. A straight seam
across a square face fixes its plane. On a cube, seams across two
adjacent faces therefore force a crease along their common edge. Three
requests for seams there would be inconsistent. The routine rejects
contradictory facts and returns the remaining possibilities conditional
on the entire list.

```julia
X = [(i,j,k) for i in 0:1 for j in 0:1 for k in 0:1]
T = [(1,2,4),(1,4,3),(1,5,6),(1,6,2),(1,3,7),(1,7,5),
     (5,7,8),(5,8,6),(3,4,8),(3,8,7),(2,6,8),(2,8,4)]
facts = [(1,4)=>:seam, (1,6)=>:seam]
c = convex_chords(X,T; exact_boundary=true, constraints=facts)
c.decision[findfirst(==((1,2)),c.edges)]  # :crease
```

All subsegments of a maximal hull edge have the same disposition.
The vector `same` identifies each such group by its first side.
Start with the planes forced by interior facet samples. Also require
the plane of every requested seam whose endpoints share exactly one
facet. An interior chord excludes every shared facet plane. It is
impossible on a hull edge with a sample anywhere strictly between its
ends. A seam along a hull edge forbids retaining both adjacent planes.
A crease requires a hull edge. Retaining both planes on that edge is
optional unless other facts force them.

These tests suffice. Keep only the required facet halfspaces. On each
hull edge that needs to be on the boundary, count the retained planes
through it. Add one if the count is zero. Bring the count to at least
two if a crease was requested. For these additions choose distinct
normals strictly between the two outward facet normals, so the new
planes touch the sample hull only along this edge. At each vertex
without a support add a plane touching only that vertex. Intersect
all the halfspaces with a box containing the hull strictly inside.
The resulting solid contains the hull, keeps every sample on its
boundary and realizes all the requests. The same proof works after
adding apexes for lower-dimensional samples.

For each remaining side the routine tests the effect of requiring its
disposition in that construction. A seam on an adjacent edge can
exclude a plane that would otherwise be available. The returned
alternatives apply **one side at a time**. To check compatibility of
several alternatives, give them together in `constraints`.

### Which straight segments need a design check?

A drawing can resolve many straight segments at once. Call
`chord_questions` under the same exact convex boundary premise as
`convex_chords`. Each returned pair names an input side. There are two
lists.

* `facets` gives one side through the relative interior of each hull
  facet whose status remains open. A seam retains the plane of the
  facet. An interior chord excludes it.
* `ridges` gives one side on each unresolved hull edge. Any subdivision
  along that edge has the same disposition.

For the cube above, suppose the drawing confirms a seam along every
diagonal of a square face. These six answers force all twelve ridges.

```julia
pending = chord_questions(X,T; exact_boundary=true)
@assert length(pending.facets)==6 && length(pending.ridges)==12
# Assume the drawing supplies these seam labels.
answers = [edge=>:seam for edge in pending.facets]
remaining = chord_questions(X,T; exact_boundary=true, constraints=answers)
@assert isempty(remaining.facets) && isempty(remaining.ridges)
frame = confirmed_segments(MeshAnalysis(X,T);
                           exact_convex_boundary=true, constraints=answers)
@assert length(frame.edges)==12
```

A single batch of answers to both lists always suffices. If checking
each side is expensive, first answer the facet questions and call
`chord_questions` again with the accumulated facts. Only the remaining
ridges need another check.

**Why the worst case needs both lists.** Suppose each check gives the
true disposition of one listed straight segment. Start with the required
facet planes and drop every optional one. Make every free hull edge a
crease. This is a feasible completion by the construction above. Each
unresolved facet now has interior chords. Retaining just that facet
changes them to seams. A previously requested seam on a neighboring
ridge cannot block this change, since then the other plane was required
and the facet would already have been excluded.

Independently, each unresolved hull edge can change to a seam while the
required planes stay fixed. Keep its one required support if present.
Otherwise give that edge one private support. Either change affects a
single group of sides. Skipping the group leaves two feasible answers,
even for a strategy that chooses each question after seeing all previous
answers. The sum of the two list lengths is therefore the least possible
worst-case number of checks.

This count is for all three dispositions of the straight segments.
The number for a particular solid can be smaller. A binary mask can
also require different information. An interior chord leaves open
whether a curved physical crease joins its endpoints. No question
about a straight segment settles that issue.

### From design labels to segments

`confirmed_segments(a, design)` requires a physical label for every
geometric side. It checks for missing sides, conflicting labels
on shared intervals and a lack of mesh support. With the optional
`exact_convex_boundary=true` premise, forced crease and seam dispositions
fill physical labels. A curved feature can join the ends of an interior
chord. An interior chord alone gives no label for this
physical edge. Labels supplied this way do not force the
corresponding chords to lie on the boundary. Use `constraints` for that.
You can also pass `radius`, `position_error` and `minimum_jump` to
use the physical bounds above. The routine uses all known labels
as constraints on the endpoint gaps. When combining the two methods,
check that the convex chord labels describe the same physical sides
and that the coordinates meet the exact convex boundary premise.
The routine cannot check the accuracy of the drawing, the physical
model or the convexity premise.

The hull uses exact integer coordinates after removing a common scale.
Storage and work depend on the number of hull faces, sample incidences
and the bit lengths of the coordinates. This is a separate, opt-in
calculation. Ordinary calls to `decide` do not build that hull.

## Annular parts and varying sections

A narrow change of slope may supply only one facet on each side.
For an annular part, two concentric boundaries of a flat face identify
a candidate rotation axis even when the samples have unequal angular
spacing. Projecting onto height and radius must give a closed
meridian. The method checks axial and radial runs in both directions,
with isolated bevels or ramps. It checks the samples along the whole
run and asks for at least one direct right-angle junction. A single
oblique chord also fits a rounded transition. The ray choice at its
ends remains a hypothesis.

For a stack of closed sections, a quadratic path at each sampled
vertex can approximate a change of slope to within the coordinate
allowance. A second fit compares that law with the same quadratic
plus a hinge. Both the complete fit and the fit omitting the putative
hinge station must reduce the largest residual by at least a factor
of four. The slope change is a linear functional of the input at fixed
station heights. Multiplying the one-norm of that row of the
pseudoinverse by the residual scale gives a sensitivity check. The
test changes ray choices only. Near the narrow end of an ellipse, a
single smooth section may give a large panel turn. An affine ellipse
fit checks angular spacing on the corresponding circle and requires
the same samples to account for every section.


### Closed ends and elliptic sections

Two end fans can identify the axis of a family of parallel sections.
The fan centers must close the nearest rings, one at either end.
Every intermediate ring must trace a full ellipse with a consistent
sense and adequate angular sampling. In the common transverse plane
write a point as `C(s) + q(s) R(s) u`, where `s` is fractional height,
`q(s) = 2√(s(1−s))`, and `u` is a unit vector. The center C and the
symmetric positive definite radius matrix qR are independent of the
starting angle and the sampling pattern.

The method tests quadratic variation of C and R with an optional
change of slope and curvature at a sampled section. A fit with a change
must improve on a smooth quartic. A change of curvature alone leaves a
continuous tangent. Positive definite Bernstein coefficients check that
the fitted radius stays positive between stations. For a physical crease
estimate, each side must also fit independently after omitting the ring
in question, with at least four other sections per side.

At the proposed shoulder the transverse normal is parallel to
`inv(R) u`. The symmetric part J of `inv(R) ΔR′` determines the normal
component of the velocity jump due to shape. When J is definite, its
magnitude is bounded below by `q σmin(J) σmin(R)` before allowing for
the center motion. The estimate subtracts the norm of the center velocity
jump and allows for the sensitivity of the fitted derivatives. It uses
the smallest derivative of the arctangent over the estimated slope range
to compare the turn with the wavelength criterion. This is conditional
on the section model and accuracy of the fit.

An isolated displaced ring can have exactly the same samples as a
one-cell rib on an otherwise smooth body. When omitting that ring
recovers the quadratic law, the ray estimate uses the smooth body and
withholds the physical labels. For a shell outside the fitted laws,
a one-to-one mesh can still support a length-weighted vote on each
ring. These choices can miss a real narrow feature. Inspect undecided
sides or use a drawing when that ambiguity matters.

## Two known quadratic surfaces

A cylinder can meet a sphere at a shallow angle. With coarse triangles,
turns inside either wall can exceed the turn at the join. A design that
limits the wall to two quadratic surfaces supplies different information.
The vertices away from the join constrain which surface equations can
pass through the sampled positions.

Use `quadric_edges` under these conditions.

* Each triangle samples one of at most two regular implicit surfaces of
  degree at most two. Its three true corners belong to that surface.
  A change of surface across a side is exactly a physical crease. This
  excludes a tangent join and a hidden fold inside a triangle.
* The mesh gives the physical incidence. Identical positions of used
  vertices refer to a common true position. A free side is a genuine
  boundary. A split side, overlapping triangles or disconnected fans at a
  vertex require repair. A gap caused by rounding can look like two
  legitimate free sides, so check the incidence against the design.
* `position_error` bounds the distance from each stored Float64 point
  to its true position. Include the uncertainty in the measurement,
  conversion and rounding. Supply a finite, nonnegative value exactly
  representable in Float64. Round an uncertain bound upward.

```julia
s = quadric_edges(points, triangles; position_error=1e-7)
open_sides = s.edges[s.decision .== :undecided]
if isempty(open_sides)
    design = Dict(s.edges .=> s.decision)
    mask = confirmed_mask(MeshAnalysis(points, triangles), design)
end
```

The error is in the same length unit as the coordinates. Replace the
example bound with one you can justify. Set `planar_patches=1` if at
most one surface can be curved. Use `planar_patches=2` only if both
must be planes. With two planes and exact positions, each triangle
determines a plane. The test compares these planes in integer arithmetic
and rejects a third distinct plane.

The fields `edges`, `sides`, `turn`, `kind` and `vertex` describe the
triangles as in `facet_edges`. The physical labels in `decision` are
conditional on the supplied assumptions. A true entry of `exclusive`
rules out that vertex being on both surfaces. A false entry leaves the
question open. An edge joining two common points can still be a seam.
For example, a triangle with all three vertices on a curved junction can
have the same corner positions under either surface assignment.

**How a label is established.** The product of the two surface equations
vanishes at every true vertex. Its gradient vanishes wherever both
equations are zero, by the product rule. The maximum product degree is
four, three or two for the three choices of `planar_patches`. There are
35, 20 or 10 monomials respectively, including the constant.

For a basis of size `n`, the test chooses `n-1` vertices. Write `H` for
the matrix of their monomials at their unknown true positions. Pick a
coefficient as pivot. Construct a vector `q` whose pivot is one and a
matrix `V` with a zero pivot row and `n-1` columns. If the maximum
absolute row sum of `I - H*V` is bounded by `ρ < 1`, then `H*V` is
invertible. The columns of `V` span the zero-pivot subspace, so a
nonzero solution of `H*c = 0` must have a nonzero pivot. Scale the pivot
to one. Every such solution then satisfies

```text
c = q + V*u
‖u‖∞ ≤ ‖H*q‖∞ / (1 - ρ).
```

For a derivative row `D` at a vertex, a lower bound on `abs(D*q)`
greater than the upper bound on `‖D*V‖₁ ‖u‖∞` rules out a zero
derivative. That vertex is exclusive. The same test with a value row
can expose an inconsistent position bound or model.

The search uses floating point to propose rows, a pivot and approximate
inverses. Integer inequalities check the proposals. Translation and
uniform scaling give bounded coordinates. Each coordinate interval
includes the stated position error and rounding in this change of
coordinates. The linear part of a coordinate change acts on all
monomials together. The test sums those signed contributions before
taking absolute values and bounds higher powers by the binomial
expansion. A poor proposal can leave a side undecided.

All faces sharing an exclusive vertex must be on the same surface.
Merge them and collect their corners. If the union of two neighboring
groups has ten independent quadratic rows, the groups cannot share
one surface. For two planes, four independent linear rows suffice.
A bound below one on the maximum absolute row sum of `I - B*A` proves
independence for the chosen square sample matrix `A` and a proposed
inverse `B`. Along a chain of proven differences the surface alternates.
An odd number of differences implies a crease and an even number
implies a seam. Groups with no proven relation stay undecided.

**When the product leaves a side open.** A second test considers
assignments of whole triangles to the two surfaces. It can determine
that two faces share a surface even when `exclusive` is false at every
vertex. It uses the same position bound.

For four observed corners `a,b,c,p`, put `u=b-a`, `v=c-a`, `w=p-a`,
`i=v×w`, `j=w×u`, `n=u×v` and `D=n⋅w`. On a possible plane with unit
normal `m`, let `z` be the signed distances of the observed corners
to that plane. Each absolute distance is at most the radius `r`.
Then

```text
D m = (z_b-z_a)i + (z_c-z_a)j + (z_p-z_a)n.
```

The maximum norm of the right side over this box occurs at a corner.
Up to a change of sign its values there are twice the radius times a
subset sum of `i,j,n`. If the largest norm is strictly less than
`abs(D)`, no plane meets all four position balls. Equality permits
contact. Two faces that cannot share a plane might still share a
curved surface.

For a possible quadratic patch, ten corners can rule out a common
equation. Let `H` contain the unknown true monomial rows and `B` be a
candidate inverse. The test bounds every entry of `abs.(I-H*B)` by a
nonnegative matrix `E`. The columns of `B` give quadratic polynomials.
Within one ball the change in a polynomial is bounded by `r` times
its gradient norm at the center plus `r²` times the sum of the absolute
quadratic coefficients. This gives the entries of `E` using integer
arithmetic and an upper bound on the square root. If a positive vector
`w` satisfies `E*w < w` in every entry, scaling by the diagonal matrix
of `w` gives an absolute row sum below one. This proves full rank.
Floating point can skip an unpromising test. It cannot exclude a
surface.

The search tries both assignments of each of up to 14 widely spaced
triangles, allowing for a common exchange of equally constrained
surfaces. An exclusion removes every assignment that requires
that common patch. The first probe has the largest area. Each new
probe maximizes the product of its area and its squared distance
to the nearest selected triangle, measured between centroids.

Large triangles can cluster around the rim of a cap. If more than
96 assignments survive a step, the method discards the entire search
and tries again with distance alone after the first probe. It stops
without adding labels if the first probes repeat in the same order
or the new search also exceeds the limit. The next 34 triangles, if
available, test the remaining possibilities. A triangle may belong
to either surface until one is excluded. If neither is possible, the
assignment is inconsistent.

With at most four surviving assignments the search checks the other
triangles in two passes. On large groups it can use a subset of known
corners to witness a contradiction. A rank proof on any such subset suffices to
exclude that surface for the entire group. A new mark requires both triangles to have determined
assignments in every surviving case and the same relation in all
cases. If the search stops early, a remaining possibility need not
represent a realizable surface. Thus `:undecided` can reflect either
geometric ambiguity or a missing proof.

A contradiction can raise `ArgumentError`. A successful call cannot
validate the model. On one smooth quadric, its squared equation vanishes
with zero gradient at every point. Even many precise samples can then
leave every interior side undecided. Never infer the number of surfaces
or a smaller error bound from the number of labels returned.

## Four possible sections of a swept sheet

Suppose the wall bends between two sampled rows. One section can
have a fold there and no fold along either row. A straight bridge
joining the two rows can put a fold on both. A shorter bridge can
put one fold on a row and the other inside the gap. All four walls
can pass through the same sampled positions. The function
`swept_fold_examples(points, triangles; tolerance)` looks for
examples of these four designs.

Use a single triangulated sheet. The search fits a rectangular
strip swept in a constant direction, with at least two steps along
the sweep and four rows on each side of the gap. It expects equally
spaced parameters along each boundary and a quadratic section on
either side of the interior fold. Each of the two rows must be an
unbroken chain of mesh sides. The test checks every used vertex,
including vertices away from the regular grid, and requires
consistently orientable triangles in a common projection.
A position strictly inside the proposed gap can rule out the bridges.

Supply a finite, positive distance in the units of the points.
Boolean flags are invalid. The function converts both the coordinates
and the tolerance to `Float64` before comparing distances. Include
any uncertainty from conversion or alignment.
It declines a tolerance below 64 spacings at the largest absolute
coordinate in use. A return value of `nothing` leaves the question
open. This can happen even on a swept wall, for example if a
chord meets an arc almost tangentially.

For a result `h`, the two lists in `h.rows` index the edge array
returned by `facet_edges`. The order follows the fitted section.
Use the positions to compare rows across files since the section
can reverse. The four examples have the following folds.

| Example | First row | Second row | Between the rows |
|---|---|---|---|
| `h.neither` | No | No | One |
| `h.both` | Yes | Yes | None |
| `h.first_only` | Yes | No | One |
| `h.second_only` | No | Yes | One |

The pairs in `folds` give the rounded endpoints of each straight
fold, including any fold in the gap. The field `probes` gives the
rounded coordinates of the surface at two common stations.
At either station compare heights along `h.normal`. Any two of
these four examples differ by at least `h.separation` at one or
both stations. The separation accounts for rounding of the returned
probe coordinates. The two stations distinguish the four examples
if the uncertainty bands around their predicted heights are disjoint
at the distinguishing station. Other designs remain possible.

### Reconstructing an example

Let `c = h.section`. Each used vertex has parameters `(u,z)` in
`h.parameters` in input order. The sweep parameter `z` runs from
zero to one. The first and second rows are at `u = 0` and `u = 1`.
Unused vertices have two `NaN` values. The section coordinate
ranges over `c.domain`. Set `s = u - c.t` and take `(v,a)` from
`c.first` when `s ≤ 0` and from `c.second` otherwise. The model
point is `c.meeting + s*v + s^2*a + z*c.span`. For each example,
replace the section on the open `interval` by its chord at fixed
`z`. An interval of zero length leaves the two arcs unchanged.

To reconstruct the probes, take the component of `c.transverse`
perpendicular to `c.span`. Projection along this direction increases
strictly with `u`. The two stations are the projections of the
original section at `h.second_only.interval[1]` and
`h.first_only.interval[2]`. At each station, intersect each example
with the plane of constant projection. Each intersection is a
segment parallel to `c.span`. Project those four segments onto
`c.span`, take the midpoint of their common interval and put each
probe there along its segment. The separation bound holds both
before and after rounding the coordinates.

The search uses floating point to find the model. It then treats
the returned coefficients and parameters as exact binary numbers
to check the fit, the change in tangent at each fold and the
separation of the probes. The field `h.error` bounds the largest
Euclidean distance between a used vertex and its model point.
All sampled parameters lie outside the open gap, so the same bound
holds for each example. This bound concerns the sampled points.
It gives no bound on the surface between them or on the resulting
field. The examples leave physical labels and ray choices
unchanged.

## Which changes in slope are necessary on a short radial profile?

Use `bounded_profile(heights, radii; radial_error, jumps, max_jumps=3)` only when
the design supplies the profile family below. A lathe drawing, for
example, can specify a quadratic taper, a sinusoidal deviation and
up to three corners. The calculation identifies corners that every
admissible profile must contain. It works on the supplied measurements
independently of the mesh and wavelength.

Use 9 to 12 strictly increasing axial positions and one positive radius
at each. The stored axial positions are exact. Give an absolute error
bound on **each** measured radius, including any conversion or
registration error. A standard deviation does not bound the error.
If the heights themselves are uncertain, establish a corresponding
radius bound at the supplied heights and verify the correspondence of
corner locations before applying this model.

Write $s$ for height scaled to the interval $[0,1]$. Between the first
and last sample the positive radius must have the form

$$
r(s) = a + bs + cs^2 + u\cos(f(s-1/2)) + v\sin(f(s-1/2))
     + \sum_{i \in J} h_i \max(0,s-s_i).
$$

Here $0\le f^2\le40$. The set $J$ has at most three interior sample
indices, with at least one other sample between successive indices.
Choose `jumps=:free` for independent slope changes or `jumps=:equal`
when all changes have the same absolute magnitude. Their signs can
differ. Equal magnitudes are a strong assumption. Drawing a smooth
shoulder between two stations can replace a corner without changing
any measured radius if the design allows other profiles.

If the drawing gives a smaller upper bound on the number of corners,
set `max_jumps` to 0, 1 or 2. Zero tests a smooth member of this
family. Restricting the count can force a location that a fit with
more corners would avoid. Choose this bound from independent design
information before inspecting the fit.

For example, the following measurements are exact rationals. The
corner is one quarter of the way along the axis.

```julia
profile_z = collect(0:8) .// 8
profile_r = [4//5 - t//2 + t*t//3 + max(0//1, t-profile_z[3])//7 for t in profile_z]
certificate = bounded_profile(profile_z, profile_r; radial_error=0, jumps=:equal)
certificate.status     # :compatible
certificate.required   # [3]
```

The result uses positions in the two supplied vectors, counted from one.

* `:compatible` means that `witness` describes one checked profile.
  It gives `quadratic` as $(a,b,c)$, `cosine` and `sine` as $u,v$,
  `frequency` as $f$, and the changes `jumps` at positions `at`.
  The bounds `residual` and `minimum_radius` give an upper bound on
  the largest absolute error at any sample and a positive lower
  bound on the full interval. The entries of `required` occur in
  every compatible profile. Other positions remain undecided, even
  when the example has a corner there.
* `:incompatible` means that the exclusion tests ruled out every
  arrangement in this model. Check the assumed family, stations and
  error bounds.
* `:unresolved` means that neither a checked example nor a complete
  exclusion was found. The search for a profile is finite. At zero
  error it looks for an example only among piecewise polynomials.
  Both `:unresolved` and `:incompatible` give an empty `required`
  vector and `nothing` for `witness`.

For a body of revolution with positive radius, a slope jump changes
the normal around that circle. Mapping a required station to mesh
sides also requires independent knowledge that the sides follow
that circle. This function does not assign any mesh label.

### How the profile test excludes alternatives

Fix a set of candidate positions and, for equal magnitudes, a sign
pattern. At fixed $f$, the design matrix $A$ has columns for the
quadratic, the allowed hinges and the two trigonometric terms. On
any block of one more row than columns, let $v$ be the vector of
signed maximal minors obtained by deleting one row at a time.
Expansion of a determinant with two equal columns gives $v^T A=0$.
This identity also holds at a rank loss. For the measured radii $y$
and error bound $e$, every fit must obey

$$
|v^T y| \le e\sum_i |v_i|.
$$

The calculation covers the entire frequency band. Expanding a minor
in the two trigonometric columns gives a sum of sines of frequency
times station differences. The first three odd Taylor terms cancel
because the other columns include $1,s,s^2$. Equivalently the cosine
column can start at order four after subtracting its constant and
quadratic terms, and the sine column at order three. Dividing the
minors by $f^7$ gives continuous functions of $f^2$ through zero.
Power series with bounded tails and outward rounding give Bernstein
bounds on each subinterval. A strict violation on any block excludes
that interval. Intervals left undecided remain possible. A position
is required only if every configuration omitting it has been excluded.

If the first fit fails near the error limit, a second search
minimizes the largest absolute residual on a binary grid with 144
fractional bits. At each trial frequency it exchanges constraints
on the measured radii. The weights of the active constraints suggest
which nearby frequencies to try. This search can miss a solution.
It cannot exclude a frequency or force a corner.

The final check uses rational
coefficients and a trigonometric remainder bound. Between consecutive
samples all hinge terms are affine. The deviation from the chord is
at most $[2|c|+f^2(|u|+|v|)](\Delta s)^2/8$. Subtracting this
quantity from a lower bound on the endpoint radii verifies positivity
between samples. A failed example cannot exclude a profile.

## How much can the field change if a ray choice changes?

Use `ray_variation` for one complex signal at a time, for example one
polarization at one receiver. Each entry is the complex contribution
when that choice is on. The contributions must stay fixed when any
other choice changes. A fixed background cancels from the difference.
Give a Boolean vector of current choices. A second Boolean vector
`variable` can restrict which choices may switch.

```julia
gains = [3, 4im, -3]
chosen = falses(3)
variation = ray_variation(gains, chosen)
variation.squared                       # 25
variation.change                        # 3 + 4im or -3 + 4im
fixed = ray_variation(gains, chosen; variable=[true,false,true])
fixed.squared                           # 9
padded = ray_variation(gains, chosen; component_error=1//2)
padded.squared                             # 65//2
```

The two real contributions cancel if both are added. The largest
possible magnitude of the change is five. Adding all three magnitudes
would give ten. `mask` is one maximizing alternative. `change` is its
sum minus the current sum. Both sums use the supplied numbers exactly.
Use one entry for a group that switches together, summing that group's
terms exactly before calling. If additional constraints rule out some
masks, the bound can overestimate the possible variation.

If every alternative's change can also have an error of at most
`e` in **each** of its real and imaginary parts, supply that common
bound as `component_error=e`. It applies to the complete difference,
including uncertainty in the current sum. For a nominal change
`x + y*im` the largest squared magnitude in the box is
`(abs(x)+e)^2 + (abs(y)+e)^2`. The returned `squared` includes this
allowance and `change` stays nominal. The default is zero.

A switch adds or subtracts a complex vector. The convex hull of all
changes is a sum of line segments, one per switch. For a fixed direction
each switch independently maximizes its projection by taking one
endpoint. As that direction rotates, a switch changes endpoint twice,
when its projection vanishes. Sorting the directions where this happens
visits every vertex in one turn. The squared norm and the box score
are convex, so at least one vertex attains the maximum. Every vertex
comes from an actual mask. The calculation takes O(n log n) comparisons
for n variable choices. Integer sizes depend on the denominators of the
inputs.

Recomputing the scene can change visibility, the reflection point, the
coordinate system or other rays' coefficients. In that case the fixed
sum alone cannot bound a new solver result. Check the model separately
and justify any error allowance independently. A residual measured on
a few runs need not cover new choices. This calculation says nothing
about which mask describes the real wall.
