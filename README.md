# MeshCreases.jl

MeshCreases estimates which edges in a triangle mesh represent physical creases. A coarse mesh
of a round cylinder can have larger turns than a shallow ridge. The algorithm estimates the
bending of nearby facets and tests which turns remain unexplained at the chosen wavelength.

**Development release.** The package is unregistered. Check important edges against the
geometry, even when the algorithm marks a decision. A mesh can describe several bodies
with different creases. The package estimates geometry and supplies no field error bound.

The assembly interface checks for ridges on curved sheets, nearby folds
in an extruded wall and changes of slope shared by successive rings.
It can use irregular samples between circular or elliptical rings
and vertices inside repeated panel cells. For a pair of triangles in isolation it can propose
a ray along the fold, but it leaves the physical label undecided. A mesh
component too thin for a wall fit can retain its exact borders and steep
folds when every side has regular incidence.
On [shallow open sheets](docs/manual.md#a-shallow-sheet-with-two-possible-interpretations),
three smooth constructions can dispute a crease. One fits bumps to
a plane. A second fits heights and slopes across a curved sheet.
A third smooths the panels and restores the sampled heights.
It normally needs a wavelength shorter than the spacing. A
cluster of close samples can also qualify on a flat patch.
An isolated pair can share one correction even off the plane.
For a cluster of any size the package tests whether a smooth
surface can fit the sampled heights with the estimated slopes while remaining
close to the mesh between samples.
Any of these can make the local, profile and assembly methods
withhold a mark. A single diagonal can carry a fold.
Even an apparently flat row can hide a narrow groove. The row can bend where the mesh diagonals change.
When several folds cross a sheet, the assembly method also fits
their changes in slope together to estimate the rays.
When rows cross, the method can fit the surface between them
and check whether a smooth bend explains the height on a row.
This check can remove a guessed ray on an undecided side.
On a twisting fold, the steeper face can switch sides. The method
can follow the fold through that reversal without marking a physical
crease. On a curved ridge the method can fill a gap between
supported rays. A narrow smooth bend can produce exactly the same
samples. These choices remain guesses. Use `decisions` to distinguish
an undecided side from a marked one.
Read the [section tests and limitations](docs/manual.md#reading-a-fitted-section)
before interpreting a ray choice on a coarse or noisy mesh.

## Install

The package requires Julia 1.13 or newer. CI tests the latest stable Julia on Linux, macOS and Windows.

```julia
using Pkg
Pkg.add(url="https://github.com/jake-w-liu/MeshCreases.jl")
```

## Quick start

The input is a list of points, a list of triangles and the wavelength in the unit of the points.

```julia
using MeshCreases

# a round cylinder with closed ends: 24 facets around, 6 along the axis
n, m = 24, 6
points = [[cospi(2i / n), sinpi(2i / n), 2j / m] for j in 0:m for i in 0:n-1]
push!(points, [0.0, 0.0, 0.0], [0.0, 0.0, 2.0])
at(i, j) = j * n + mod(i, n) + 1
triangles = NTuple{3,Int}[]
for j in 0:m-1, i in 0:n-1
    push!(triangles, (at(i, j), at(i + 1, j), at(i + 1, j + 1)), (at(i, j), at(i + 1, j + 1), at(i, j + 1)))
end
for i in 0:n-1
    push!(triangles, (n * (m + 1) + 1, at(i + 1, 0), at(i, 0)), (n * (m + 1) + 2, at(i, m), at(i + 1, m)))
end

s = analyze_edges(points, triangles, 0.2)
count(s.ray)                       # 48, the two rims
s.edges[s.ray]                     # pairs of point numbers for ray tracing
s.edges[s.decision .== :undecided] # inspect the uncertain choices
s.edges[s.kind .== :boundary]      # actual unpaired sides of the input
```

## Check an imported mesh

```julia
h = mesh_issues(points, triangles)
h.degenerate_faces                   # zero area, including collapsed triangles
h.disconnected_vertices              # triangle fans meeting only at a point
h.intersections                      # pairs of original face numbers
h.interior_intersections             # pairs sharing a point inside both faces
h.panels.edges[h.panels.kind .== :junction]
```

This optional check uses exact predicates on the stored Float64 points.
It reports contacts beyond a shared corner or whole side. Inspect the
pairs before assigning rays. An intended joint, an unsplit T junction
and a self-intersection require different treatment.

## Interpreting the result

The cylinder and a 24-sided prism can have exactly these vertices and triangles.
The panel folds are real in both files. Only the prism has physical creases along
the long sides. The ray mask assumes a smooth cylinder in this example.

| Field | Meaning |
|---|---|
| `s.edges` | One pair of input point numbers per distinct nonzero side |
| `s.kind` | Local panel geometry after conversion to Float64, with exact incidence and coplanarity tests |
| `s.turn` | Unsigned panel turn in radians, or `NaN` without a regular pair |
| `s.decision` | Estimated physical label, one of `:crease`, `:seam` and `:undecided` |
| `s.ray` | Binary choice for every side, including undecided ones |
| `s.reason` | Reason for an undecided label, or `:none` |
| `s.sides` | Three edge numbers per input triangle, with 0 for a zero-length side |
| `s.vertex` | Representative input number for vertices at the same position |

Use `facet_edges(points, triangles)` for whole panel sides. For exact
[partial joins](docs/manual.md#partial-joins-between-exact-panel-sides), use
`facet_segments(points, triangles)` to classify each interval and find the
input faces and sides covering it.

To reuse the geometric analysis at several wavelengths, construct `a = MeshAnalysis(points, triangles)`
once and call `decide(a, wavelength)` for each wavelength. A ray choice is a
hypothesis. Check the undecided edges and contacts before using them in a field sum.
On a [sheet with rounded coordinates](docs/manual.md#folds-hidden-by-rounding),
even an apparently flat strip can hide a second fold. Use the original
coordinates and preserve any crease information from the design.
For a swept sheet, [four compatible sections](docs/manual.md#four-possible-sections-of-a-swept-sheet)
can show which sampled rows might carry the fold.
When the design limits a wall to [two quadratic surfaces](docs/manual.md#two-known-quadratic-surfaces),
use `quadric_edges(points, triangles; position_error)` with a known
bound on the position error. It can distinguish a shallow join from
larger turns within a wall. Its physical labels depend on that model.
It leaves unresolved sides undecided.
Since version 0.4.7 a measurable panel turn can prevent a seam mark even
when the estimated wall is smooth. For an explicit set of physical labels
see [Requiring confirmed labels](#requiring-confirmed-labels).
On loose meshes, several input sides can correspond to one physical edge.
Use `ray_segments(a, wavelength)` to get distinct stitched segments and the
original side numbers associated with each segment. When two borders
share only part of a straight line, one side can contribute several
exposed pieces separated by a seam. The flag `s.ray[i]` means at least
one piece of side `i` was selected. Passing an explicit mask requests
whole sides, so `ray_segments(a, s.ray)` can add back the seam.

When the same triangles could belong to different bodies, you can supply
the ray choices from a drawing. For example, the cylinder above could be
a prism. Its vertical edges would then belong in the list along with the
two rims.

```julia
a = MeshAnalysis(points, triangles)
mask = copy(s.ray)
for (k, (i, j)) in enumerate(s.edges)
    if points[i][1:2] == points[j][1:2] && points[i][3] != points[j][3]
        mask[k] = true
    end
end
prism = ray_segments(a, mask)
length(prism.edges)                 # 192, including 24 sides in each of 6 rows
```

The supplied mask uses the same order as `s.edges`. A selected side
without support on the stitched mesh raises an error. An override leaves
the original labels and guesses intact.

For a [fold sampled along a chain](docs/manual.md#folds-sampled-along-a-chain),
`chain_rays` can remove uncertain rays that cannot belong to a long
enough chain. Use it only if the design gives the minimum number of
sides and limits on the projected turn and panel tilt. A short fold
or a tight bend can otherwise lose a real ray.

If ray contributions are fixed and add linearly, use
[`ray_variation`](docs/manual.md#how-much-can-the-field-change-if-a-ray-choice-changes)
to find the largest possible change in one complex signal and a mask
that attains it. This check requires a separate calculation of each
contribution. Recomputing visibility or other coefficients can invalidate
the bound.

The [manual](docs/manual.md) describes the assumptions, supported inputs and failure cases.
Commit [0969a1f](https://github.com/jake-w-liu/MeshCreases.jl/tree/0969a1f) preserves
the original experimental classifier for reproducibility. Development changes after that
commit affect the result. Its original evaluation does not validate the current branch.

## Requiring confirmed labels

Use `confirmed_segments` when an estimated ray list is unsafe. Give
every geometric side a design label. An incomplete list, conflicting
assignments or a selected side without mesh support raises an error.
For example, two triangles can represent a single square plate.

```julia
plate = MeshAnalysis([(0,0,0),(1,0,0),(1,1,0),(0,1,0)], [(1,2,3),(1,3,4)])
drawing = [(1,2)=>:crease, (2,3)=>:crease, (3,4)=>:crease,
           (4,1)=>:crease, (3,1)=>:seam]
rim = confirmed_segments(plate, drawing)
length(rim.edges)                      # 4
mask = confirmed_mask(plate, drawing)  # in plate.panels.edges order
```

The returned segments retain the original coordinates and divide
exact collinear overlaps. The ordinary `ray_segments(plate, mask)` uses
assembly stitching, which may change the coordinates of a subdivision.

For a measured wall with **independent curvature and position bounds**,
[`bounded_edges`](docs/manual.md#physical-edges-under-curvature-and-position-bounds)
bounds the change of surface normal at each end of a two-face side.
It tests the two possible orientations and the distances between
unit normals on the sphere. This can exclude a seam on an
irregular, nonconvex mesh. Give a
lower bound on the normal jump of a crease to allow seam decisions too.
The conclusions require the tangent balls, orientation and incidence
assumptions in the manual. Use `analyze_edges` for a wavelength-dependent
ray estimate.

For a partial drawing, use `bounded_edges(a; radius, design=drawing)`
to combine supplied facts with those bounds. A known seam fixes
both endpoint gaps to zero. This can reveal a crease on another
side of the same vertex. The [folded fan](docs/manual.md#completing-a-partial-drawing)
shows how to use these deductions with `confirmed_segments` or
`confirmed_mask`. Either call raises an error if any side remains
unresolved or the checks find a contradiction. Labels must agree
on a shared interval, even if one side subdivides another.

If the drawing supplies a radial profile family, use
[`bounded_profile`](docs/manual.md#which-changes-in-slope-are-necessary-on-a-short-radial-profile)
to find changes of slope that every admissible fit requires. This
test uses 9 to 12 exact station heights and a bound on each radius
error. The manual specifies the taper, frequency band and allowed
jumps. Set `max_jumps` below three only if the drawing independently
limits the number of corners. The same measurements can fit a smooth
profile outside this family. The automatic selector does not assume
this model.

For **exact samples on the boundary of one convex solid**, the
[convex chord test](docs/manual.md#what-exact-convex-samples-determine)
finds the possible dispositions of each straight segment. This premise
is external information. It does not follow from successful execution.

```julia
x = [(0,0,0),(2,0,0),(0,2,0),(0,0,2),(1,0,0)]
tri = [(1,5,3),(5,2,3),(1,4,5),(5,4,2),(2,4,3),(1,3,4)]
chords = convex_chords(x,tri; exact_boundary=true)
side = findfirst(==((1,5)),chords.edges)
chords.possible[side]   # (crease = true, seam = true, interior = false)
chords.decision[side]   # :undecided
```

The midpoint at site 5 forces the segment between sites 1 and 2 onto
the boundary. The samples still allow either a seam or a crease.
`confirmed_segments(a, drawing; exact_convex_boundary=true)` fills in
only forced crease and seam labels for the exact coordinates stored
in `a`. The drawing must settle every other side, including interior
chords that might connect points of a curved crease.

For this convex model, [`chord_questions`](docs/manual.md#which-straight-segments-need-a-design-check)
identifies the input sides to check against a drawing. For example,
on a triangulated cube the six face diagonals can settle all twelve
ridges. Check the diagonals first and ask again with those answers.
The worst case requires all eighteen dispositions.


## Earlier interfaces

`select_edges(points, triangles, wavelength)` returns the original local
turn analysis. Its `label` is a binary guess. The historical `proven`
field records a heuristic mark. `decisions(result)` reports undecided
edges. `Evidence` reuses this calculation at several wavelengths.
At a tie between gap partners this earlier interface keeps the first
partner it finds. `MeshAnalysis` also checks the border directions and
the geometry of complete round bands.

The optional profile method checks for extruded walls, bodies of revolution
and neighboring surfaces that fit different quadrics. It can withdraw a
decision or change the guess used for ray tracing. It leaves the original
`select_edges` API unchanged.

```julia
p = profile_edges(points, triangles, 0.2)
p.edges[p.decision .== :undecided]   # inspect these edges
p.edges[p.ray]                       # complete list for a ray code
```

For the cylinder above, the wall vertices also fit a prism. The method leaves
the longitudinal edges undecided. Its ray mask takes the smooth cylinder as
the working model. If the wall is a physical prism, that choice can omit
real diffraction edges. Use design information when available.

A fitted crease may be too weak for the chosen wavelength. In that case
the profile method can return `:undecided` with reason `:weak` while omitting
the edge from the ray mask. The local `select_edges` interface retains its
wavelength-dependent marks.

## Tests

```julia
using Pkg
Pkg.test("MeshCreases")
```

## License

MIT, see [LICENSE.md](LICENSE.md).
