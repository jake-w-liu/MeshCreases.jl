using MeshCreases
using LinearAlgebra, Random, StaticArrays, Test

include("bodies.jl")
const MC = MeshCreases

"""
No wrong label and no wrong proof at any wavelength, and at least the part `proven` of all edges is proven. With
`labels=false`, only the proofs have to be right.
"""
function check(body, wavelengths; proven=0.0, labels=true)
    @test steepest_seam(body) < 1.1 * pi / 3            # the mesh is not folded
    evidence = Evidence(body.points, body.triangles)
    for w in wavelengths
        c = compare(body, decide(evidence, w))
        @test c.wrong_proofs == 0
        labels && @test c.missed == 0
        labels && @test c.false_ == 0
        @test c.proven >= proven * c.all
    end
end
labels(result) = Dict(minmax(e...) => (l, p) for (e, l, p) in zip(result.edges, result.label, result.proven))

@testset "MeshCreases" begin
    include("relation.jl")
    include("known_bodies.jl")
    include("reasons.jl")
    include("limits.jl")
    include("simplest_body.jl")
    include("estimates.jl")
    include("loose_meshes.jl")
    include("touching_bodies.jl")
    include("contact_units.jl")
    include("invariance.jl")
    include("input.jl")
    include("unused.jl")
    include("robustness.jl")
    include("profiles.jl")
    include("analysis.jl")
    include("assembly.jl")
    include("swept.jl")
    include("continuations.jl")
    include("local_sheets.jl")
    include("graded_sheets.jl")
    include("rounded_flat.jl")
    include("irregular_spacing.jl")
    include("tangent_planes.jl")
    include("warped_sheets.jl")
    include("tapered_grid.jl")
    include("varying.jl")
    include("measured_hinge.jl")
    include("section_rails.jl")
    include("transported_fillets.jl")
    include("partial_turns.jl")
    include("backed_arc.jl")
    include("aliased.jl")
    include("station_peaks.jl")
    include("oscillation.jl")
    include("ripple.jl")
    include("cancellation.jl")
    include("interior.jl")
    include("grooves.jl")
    include("annuli.jl")
    include("domes.jl")
    include("returns.jl")
    include("duplicate_panels.jl")
    include("enclosure.jl")
    include("orientation.jl")
    include("choices.jl")
    include("ray_junctions.jl")
    include("convex_chords.jl")
    include("chord_questions.jl")
    include("bounded_edges.jl")
    include("bounded_profile.jl")
    include("swept_folds.jl")
    include("quadric_pairs.jl")
    include("design_bounds.jl")
    include("normal_groups.jl")
    include("issues.jl")
    include("facet_segments.jl")
    include("confirmed_intervals.jl")
    include("ray_variation.jl")
    include("cached_geometry.jl")
    include("lost_contacts.jl")
    include("partial_borders.jl")
    include("rails.jl")
    include("detached_rims.jl")
    include("plate_ridges.jl")
    include("circular_caps.jl")
    include("drilled_walls.jl")
    include("panel_support.jl")
    include("fan_cells.jl")
    include("radial_tangent.jl")
    include("shoulders.jl")
    include("elliptic_shells.jl")
    include("loft_caps.jl")
    include("ring_motion.jl")
    include("scattered_loft.jl")
    include("diagonal_support.jl")
    include("staggered_rows.jl")
    include("measured_disks.jl")
    include("geometry_inputs.jl")
    haskey(ENV, "MESHCREASES_REFERENCE") && include("reference.jl")
end
