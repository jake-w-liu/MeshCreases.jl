"""
MeshCreases tells which edges of a triangle mesh are edges of the body.

A triangle mesh of a body with curved walls has many edges that the body does not have. This matters
for ray methods of wave propagation: a wave is diffracted at an edge of the body, but not at a line
that only divides a smooth wall. [`select_edges`](@ref) labels every edge of a mesh as `:crease` or
`:seam`. The method compares the turn of an edge with the turn that a smooth wall must have there, as
the edges around it show. Where the mesh and the wavelength prove the label, the edge is marked. Every
other edge gets the label of the simplest body that fits the mesh, with the reason why there is no
proof.
"""
module MeshCreases

using LinearAlgebra
using StaticArrays

export select_edges, Evidence, decide, CreaseSelection, Settings

include("settings.jl")
include("mesh.jl")          # the mesh and its lengths and angles
include("joining.jl")       # which facets belong together
include("unfolding.jl")     # turns and curvature, and the search for the turns nearby
include("first_row.jl")     # the bend that the first row behind an edge permits
include("both_sides.jl")    # one wall over both sides of an edge
include("evidence.jl")      # what the mesh shows, for any wavelength
include("simplest_body.jl") # the creases of the simplest body
include("touching.jl")      # walls that touch an edge
include("decision.jl")      # the labels for one wavelength
include("input.jl")         # points and triangles in the usual forms

end
