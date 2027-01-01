"""
MeshCreases estimates which edges of a triangular surface are physical creases.
It compares the turn across each edge with the bending of nearby facets at a given
wavelength. Use `decisions(result)` for crease, seam, or undecided. The binary
guess in `result.label` remains available even on undecided edges. All estimates,
including marked edges, depend on local geometric assumptions. For exact local
panel incidence use facet_edges or facet_segments. For assemblies use
MeshAnalysis or analyze_edges and keep the physical estimates separate
from the ray choices. Use confirmed_segments to require design labels.
For fixed additive contributions, ray_variation measures how much one
complex signal can change with the mask. For exact samples on the
boundary of one convex solid, convex_chords reports the possibilities
for straight segments between those samples.
"""
module MeshCreases

using LinearAlgebra
using StaticArrays

export select_edges, Evidence, decide, decisions, CreaseSelection, Settings
export ConvexChords, convex_chords, chord_questions, confirmed_mask, confirmed_segments, confirmed_intervals
export analyze_edges, MeshAnalysis, EdgeAnalysis, ray_segments, chain_rays
export facet_edges, FacetEdges, facet_segments, mesh_issues, bounded_edges
export bounded_profile, swept_fold_examples, quadric_edges
export ray_variation, sheet_alternative
export profile_edges, ProfileEvidence, ProfileSelection

include("settings.jl")
include("mesh.jl")          # the mesh and its lengths and angles
include("rails.jl")         # roundoff at shared borders and resolved openings
include("joining.jl")       # which facets belong together
include("unfolding.jl")     # turns and curvature, and the search for the turns nearby
include("first_row.jl")     # the bend that the first row behind an edge permits
include("both_sides.jl")    # one wall over both sides of an edge
include("evidence.jl")      # what the mesh shows, for any wavelength
include("simplest_body.jl") # the creases of the simplest body
include("touching.jl")      # walls that touch an edge
include("decision.jl")      # the labels for one wavelength
include("input.jl")         # points and triangles in the usual forms
include("facets.jl")        # local incidence and exact coplanarity
include("facet_segments.jl") # partial collinear panel sides
include("ray_variation.jl")
include("intersections.jl") # component boxes and contact search
include("enclosure.jl")
include("issues.jl")        # exact optional checks across panels
include("profiles.jl")      # optional wall profiles and the separate ray mask
include("tangents.jl")
include("bands.jl")
include("support.jl")
include("sections.jl")
include("sheet_models.jl")
include("lattice.jl")
include("staggered_rows.jl")
include("quantized.jl")
include("warped.jl")
include("implicit.jl")
include("rulings.jl")
include("polar.jl")
include("lofts.jl")
include("simple_loft.jl")
include("oscillation.jl")
include("stations.jl")
include("elliptic_shells.jl")
include("plate_ridges.jl")
include("tip_ridges.jl")
include("circular_caps.jl")
include("orientation.jl")
include("shallow_sheets.jl")
include("walls.jl")
include("partial_borders.jl")
include("analysis.jl")
include("chain_support.jl")
include("bounded_edges.jl")  # physical changes of normal with declared error bounds
include("bounded_profile.jl")
include("convex_hull.jl")
include("convex_chords.jl")
include("swept_folds.jl")
include("quadric_pairs.jl")

end
