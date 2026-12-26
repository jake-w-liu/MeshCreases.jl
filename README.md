# MeshCreases.jl

MeshCreases estimates which edges in a triangle mesh represent physical creases. A coarse mesh
of a round cylinder can have larger turns than a shallow ridge. The algorithm estimates the
bending of nearby facets and tests which turns remain unexplained at the chosen wavelength.

**Development release.** The package is unregistered. Check important edges against the
geometry, even when the algorithm marks a decision. A mesh can describe several bodies
with different creases. The package estimates geometry and supplies no field error bound.

## Install

The package needs Julia 1.10 or newer.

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

s = select_edges(points, triangles, 0.2)
count(==(:crease), s.label)      # 48, the two rims
s.edges[s.label .== :crease]     # pairs of point numbers
decisions(s)                     # :crease, :seam, or :undecided
s.edges[decisions(s) .== :undecided]
```

## Interpreting the result

| Field or call | Meaning |
|---|---|
| `s.edges` | Pairs of input point indices |
| `decisions(s)` | Marked labels, with `:undecided` for each unmarked edge |
| `s.label` | Binary guess, including for undecided edges |
| `s.proven` | Historical name for a heuristic mark that can be wrong |
| `s.reason` | Why a mark was withheld, or `:none` |
| `s.angle` | Residual turn in radians |
| `s.sides` | Three edge indices per input triangle |

The binary guess is useful for ray codes that require a complete edge list. Keep the
undecided edges available for inspection. When comparing several wavelengths, use
`evidence = Evidence(points, triangles)` once, then `decide(evidence, wavelength)`.

The [manual](docs/manual.md) describes the assumptions, supported inputs and failure cases.
Commit [0969a1f](https://github.com/jake-w-liu/MeshCreases.jl/tree/0969a1f) preserves
the original experimental classifier for reproducibility. Development changes after that
commit affect the result. Its original evaluation does not validate the current branch.

## A decision and a separate ray mask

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
