# Profile fits are optional. They supplement the local turn analysis in
# Evidence, so existing applications can choose which calculation to use.
module SurfaceModels
using LinearAlgebra, StaticArrays
using ..MeshCreases
const MC = MeshCreases
const V = MC.Vec3
const XY = MC.Vec2

include("profiles/contacts.jl")
include("profiles/plates.jl")
include("profiles/quadrics.jl")
include("profiles/axis.jl")
include("profiles/sections.jl")
end

"""
    ProfileEvidence(points, triangles; settings=Settings())
    ProfileEvidence(evidence::Evidence)

Collect local turns and fit additional walls for repeated calls to
[`decide`](@ref) at different wavelengths. The input conventions are those
of [`Evidence`](@ref). The extra fits look for quadrics, extrusions with
parallel ends and bodies of revolution with circular rims.

These models are hypotheses. Agreement at the vertices cannot determine
the surface between vertices or guarantee that a marked edge is correct.
"""
struct ProfileEvidence{Q,A}
    base::Evidence
    quadrics::Q
    axes::A
    internal::Vector{Int}
end

function ProfileEvidence(base::Evidence)
    standard_subnormals()
    q = SurfaceModels.quadric_jumps(base)
    p = SurfaceModels.plates(base)
    return ProfileEvidence(base, q, SurfaceModels.axis_models(base, p),
        SurfaceModels.internal_wall(base))
end
ProfileEvidence(points, triangles; settings=Settings()) =
    ProfileEvidence(Evidence(points, triangles; settings))

"""
One entry per edge is stored in each of the first five fields.

- `edges` contains pairs of input point numbers.
- `decision` contains `:crease`, `:seam` or `:undecided`. Even a decided label is fallible.
- `ray` is a complete Boolean mask for a ray code. It is `true` for a guessed crease.
  The mask includes a guess wherever `decision` is `:undecided`.
- `reason` describes a withheld label. In addition to the reasons in
  [`CreaseSelection`](@ref), `:errors` denotes an uncertain bend estimate.
  A `:weak` decision can also indicate a fitted crease dropped at this wavelength.
- `ruling` indicates a line between parallel rims where an unresolved wall
  profile led to abstention. Other sources of uncertainty can occur elsewhere.
- `sides` and `vertex` give the same input maps as [`CreaseSelection`](@ref).
"""
struct ProfileSelection
    edges::Vector{NTuple{2,Int}}
    decision::Vector{Symbol}
    ray::BitVector
    reason::Vector{Symbol}
    ruling::BitVector
    sides::Vector{NTuple{3,Int}}
    vertex::Vector{Int}
end

decisions(s::ProfileSelection) = copy(s.decision)

function Base.show(io::IO, s::ProfileSelection)
    print(io, "ProfileSelection with ", length(s.edges), " edges, ",
        count(==(:undecided), s.decision), " undecided and ", count(s.ray), " listed for rays")
end

"""
    profile_edges(points, triangles, wavelength; settings=Settings())

Estimate which mesh edges are physical creases. The result
[`ProfileSelection`](@ref) separates geometric decisions from the guesses a
ray code can use when a mesh admits several walls. The wavelength has the
unit of the points. See [`select_edges`](@ref) for the input conventions.
"""
function profile_edges(points, triangles, wavelength; settings=Settings())
    wave = check_wavelength(wavelength)
    return decide(ProfileEvidence(points, triangles; settings), wave)
end

"""
    decide(evidence::ProfileEvidence, wavelength) -> ProfileSelection

For a previously analyzed mesh, compute geometric decisions and a separate
ray mask. A coherent fitted profile can change a ray guess and withdraw a
mark. A fitted profile alone never promotes a guess to a decided label.
If the local model fits a crease but omits it from the rays solely because
of the wavelength, the geometric decision remains `:undecided`.
"""
function decide(evidence::ProfileEvidence, wavelength::Real)
    wave = check_wavelength(wavelength)
    s = profile_decision(evidence,wave,nothing)
    SheetModels.check_sheet(s,evidence.base,wave)
    return check_storage!(s,evidence.base,wave)
end

function profile_decision(evidence::ProfileEvidence,wavelength::Real,restored)
    wave = check_wavelength(wavelength)
    base, q, a = evidence.base, evidence.quadrics, evidence.axes
    local_result = local_decision(base, wave, TIE, restored)
    prior = local_result.label .=== :crease
    n = length(prior)
    wave = working_wave(base, wave)
    threshold = 16 * base.settings.tolerance * wave / (pi * base.size)
    lower, upper = threshold / ALLOWANCE, threshold * ALLOWANCE

    # One input edge can have several pieces after coincident vertices
    # and hanging nodes are joined. Accept a change only with consistent
    # evidence over its pieces. Leave junctions and boundaries alone.
    valid, quadric, radial = trues(n), trues(n), trues(n)
    jump, add, drop = falses(n), trues(n), trues(n)
    turn, smooth = falses(n), falses(n)
    uncertain, ruling, resolved = falses(n), falses(n), falses(n)
    weak = falses(n)  # a fitted crease suppressed in the local ray mask
    for (i, e) in base.parts
        if !is_inner(base.mesh, e) || !isnan(base.joints[e]) || base.partial_contact[e]
            valid[i] = false
            continue
        end
        if base.flat[e]
            radial[i] = false
            quadric[i] &= !q.smooth[e]
        else
            # Dropping a crease for the wavelength does not establish a smooth wall.
            weak[i] |= !prior[i] && fitted_fold(base,e)
            # A crease can be visible in the fitted normals yet weak
            # in the sampled facets. Require both ends of an edge.
            jump[i] |= q.angle[e] > upper
            quadric[i] &= q.angle[e] > upper
            radial[i] &= isfinite(a.radial[e])
            turn[i] |= a.radial[e] > threshold
            smooth[i] |= a.radial[e] <= threshold
            ruling[i] |= a.unsampled[e] || (a.spanning[e] && !prior[i])
            # A residual that already uses half the admissible bend
            # is unsafe if its error alone exceeds the full allowance.
            uncertain[i] |= !prior[i] && base.errors[e] > lower && 2abs(base.excess[e]) > lower
        end
        resolved[i] |= a.radial[e] < lower && a.radius > ALLOWANCE * wave

        # For ray tracing, prefer one full ellipse over a pair of
        # shorter circular arcs through the same samples. The geometric
        # result stays undecided on the unresolved rulings.
        add[i] &= !a.elliptic[e] && (a.profile[e] - a.uncertainty[e] > upper || a.jump[e] > upper)
        drop[i] &= a.profile[e] + a.uncertainty[e] < lower || a.jump[e] < lower ||
                   a.simple[e] || a.elliptic[e] || a.arcs[e]
    end

    ray = copy(prior)
    decision = copy(local_result.label)
    reason = local_result.reason
    for i in eachindex(ray)
        use_radial = valid[i] && radial[i]
        if use_radial && xor(turn[i], smooth[i])
            ray[i] = turn[i]
        elseif valid[i] && !use_radial && quadric[i] && jump[i]
            ray[i] = true
        end
        disputed = ray[i] != prior[i]
        if valid[i] && xor(add[i], drop[i])
            ray[i] = add[i]
            disputed |= ray[i] != prior[i]
        end
        if !local_result.proven[i] || disputed || uncertain[i] || ruling[i]
            decision[i] = :undecided
            if local_result.proven[i]
                reason[i] = uncertain[i] && !ruling[i] && !disputed ? :errors : :facets
            elseif resolved[i] && reason[i] === :wave
                reason[i] = :facets
            end
        elseif weak[i]
            decision[i] = :undecided
            reason[i] = :weak
        end
    end
    for i in evidence.internal
        ray[i] = false
        decision[i] = :undecided
        reason[i] = :joint
    end
    return ProfileSelection(local_result.edges, decision, ray, reason, ruling,
        local_result.sides, local_result.vertex)
end
