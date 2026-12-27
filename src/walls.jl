# A row of triangles bounded by two rails can fit many different
# cross sections. A sampled face interior, on the other hand, supports
# a plane independently of the turn at its perimeter.
function sampled_plates(E, pl)
    m = E.mesh
    internal = trues(length(m.points))
    for e in eachindex(m.edges)
        E.flat[e] && continue
        a,b = m.edges[e]
        internal[a] = internal[b] = false
    end
    sampled = falses(length(pl.vertices))
    for (i,ids) in enumerate(pl.vertices)
        length(ids)>=5 && any(v -> internal[v],ids) || continue
        # Components connected by barely resolvable turns may drift
        # far from their first tangent plane. Check all coordinates.
        sampled[i] = true
    end
    seed=zeros(Int,length(sampled))
    for (f,k) in enumerate(pl.byface)
        if sampled[k] && seed[k] == 0
            seed[k]=f
            normal=normalize(area_vector(m.points,m.facets[f]))
            origin=m.points[m.facets[f][1]]
            tol=max(256eps(E.size),4pl.rounding)
            sampled[k] = all(j -> abs(dot(m.points[j]-origin,normal)) <= tol, pl.vertices[k])
        end
    end
    return sampled
end

# A steep turn beside a plate may come from an unsampled crease
# *inside* a single strip. The other wall must extend transversely
# beyond that strip before a turn on its boundary can be marked.
function across_plate(E,planes,e,f)
    m = E.mesh
    length(planes.vertices[planes.byface[f]]) >= 5 || return false
    a,b = m.edges[e]
    origin = m.points[a]
    delta = m.points[b]-origin
    l = norm(delta)
    tol = max(128eps(E.size),8planes.rounding,1e-9*l)
    return !SurfaceModels.strip(m,planes,f,e,delta/l,origin,l,tol)
end

# Keep the fitted jump independent of wavelength, even when a ray rule
# suppresses a weak feature. A different illumination need not refit it.
struct AnalysisGroup
    profile::ProfileEvidence
    power::Int
    mapping::Vector{Tuple{Int,Int}}
    original::Vector{Int}
    fit::Vector{Symbol}
    angle::Vector{Float64}
    alternative::BitVector
    joint::BitVector
    sections::Vector{Float64}
end

function AnalysisGroup(profile,power,mapping,original,unit)
    E, q, a = profile.base, profile.quadrics, profile.axes
    m = E.mesh
    n = length(m.edges)
    fit = fill(:unresolved,n)
    angle = zeros(n)
    alternative = copy(a.unsampled)
    joint = copy(E.partial_contact)
    planes = SurfaceModels.plates(E)
    normals = [normalize(area_vector(m.points,t)) for t in m.facets]
    sampled = sampled_plates(E,planes)
    buf = SectionBuffer()
    noise = max(64eps(E.size),planes.rounding)
    for e in eachindex(m.edges)
        f,g = m.neighbors[e]
        joint[e] |= !isnan(E.joints[e]) || g<0
        joint[e] && continue
        if iszero(g)
            fit[e] = :boundary
            continue
        end
        t = abs(m.turns[e])
        # Two planes sampled only at their outer rails could be a
        # segment of a round wall. Seek transverse samples on either side.
        if !E.flat[e] && length(planes.vertices[planes.byface[f]])>=4 &&
                         length(planes.vertices[planes.byface[g]])>=4
            alternative[e] |= SurfaceModels.two_strips(E,planes,e)
        end
        left = sampled[planes.byface[f]]
        right = sampled[planes.byface[g]]
        steep = t > ALLOWANCE*E.settings.steepest_turn
        # A regular succession of similar turns also fits a corrugated
        # wall. Interior samples along two rails alone cannot settle it.
        isolated = all(r -> r.behind < t/SIMILAR, E.rows[e])
        if isolated && E.creases[e] && !E.flat[e] && !q.smooth[e] && !a.unsampled[e] &&
            (left && right || steep && ((left && across_plate(E,planes,e,g)) ||
                                        (right && across_plate(E,planes,e,f))))
            fit[e] = :panel
            angle[e] = t
        elseif t <= 1e-10 && E.flat[e] && !E.creases[e]
            fit[e] = :flat
        elseif isfinite(a.radial[e]) && a.radial[e] > 1e-7
            angle[e] = a.radial[e]
            fit[e] = :rim
        elseif q.smooth[e]
            fit[e] = :quadric
        elseif isfinite(q.angle[e]) && q.angle[e] > 1e-7
            angle[e] = q.angle[e]
            section = section_jump(buf,m,normals,e,noise)
            fit[e] = !isnothing(section) && section.offset < angle[e]/40 ? :jump : :possible
        else
            section = section_jump(buf,m,normals,e,noise)
            isnothing(section) && continue
            jump, uncertainty, variation = section
            if jump > 8uncertainty + variation + 1e-7
                fit[e] = section.offset < jump/40 ? :jump : :possible
                angle[e] = jump
            elseif max(jump,variation,uncertainty) < 1e-8
                fit[e] = :continuous
            end
        end
        if fit[e] === :jump
            # A large extrapolated jump on a nearly flat chord can arise
            # from cancellation or two spurious extrapolations. Require
            # agreement with the independent bend and its local scale.
            reach = sum(r -> r.bound,E.rows[e])
            attributable = abs(t-angle[e]) <= E.settings.straight*t
            if !isolated || !attributable || 2reach > E.settings.straight*t
                fit[e] = :possible
            end
        end
    end
    return AnalysisGroup(profile,power,mapping,original,fit,angle,alternative,joint,profile_turns(E,normals,unit))
end

function wall_choices(group::AnalysisGroup,wave)
    profile = group.profile
    E = profile.base
    a = profile.axes
    s = decide(profile,wave)
    n = length(s.edges)
    weak = 16*E.settings.tolerance*wave/(pi*E.size)
    why = fill(:none,n)
    marked, unmarked = falses(n),falses(n)
    # Combine independently along all parts of a subdivided edge. Any
    # disagreement leaves the complete side undecided.
    for (i,e) in E.parts
        joint = group.joint[e]
        if joint
            why[i] = :joint
            continue
        end
        fit = group.fit[e]
        candidate = s.ray[i]
        evidence = s.decision[i] !== :undecided
        reason = s.reason[i]
        if fit === :boundary
            candidate = evidence = true
        elseif fit === :panel
            # A physical edge can fall below the ray resolution. Keep
            # this case separate from a measured zero turn.
            evidence = candidate && group.angle[e] > ALLOWANCE*weak
            reason = :weak
        elseif fit === :flat
            evidence = !candidate
        elseif fit in (:rim,:jump) && !group.alternative[e] && !s.ruling[i]
            candidate = group.angle[e] > weak || fit === :rim
            evidence = candidate && group.angle[e] > ALLOWANCE*weak
            reason = :weak
        elseif fit === :possible
            # With no independent support continue to use the profile
            # for rays. An unresolved discrepancy rules out promotion.
            if !evidence || !candidate
                evidence = false
                reason = :hidden
            end
        elseif fit === :continuous && !group.alternative[e] && !s.ruling[i]
            candidate = false
            evidence = !E.creases[e] || evidence && !s.ray[i]
            reason = :facets
        elseif fit === :quadric
            # A quadric through every vertex can also describe a
            # polyhedron. Do not use it alone to change the ray or
            # to infer a continuous tangent plane.
            if candidate && evidence
                evidence = false
                reason = :facets
            end
        elseif !candidate && E.creases[e] && !iszero(E.excess[e])
            evidence = false
            reason = :weak
        end
        # A small corner can still be resolved in the geometry. When
        # both quadrics and the local turn balance independently detect
        # the same jump, retain the ray even below the wavelength
        # threshold. Keep its physical decision open.
        if !candidate && fit in (:possible,:jump) && !group.alternative[e] && !s.ruling[i] &&
           E.creases[e] && !E.flat[e]
            angle = profile.quadrics.angle[e]
            if 0 < angle <= ALLOWANCE*weak && angle > E.settings.certain*E.errors[e] &&
               abs(angle-abs(E.excess[e])) <= E.settings.straight*angle
                candidate = true
                reason = :weak
                evidence = false
            end
        end
        theta = group.sections[e]
        if isfinite(theta) && !a.elliptic[e] && fit !== :boundary
            suggested = if theta == CROSS_BAND
                candidate && (group.alternative[e] || !(fit in (:quadric,:unresolved)))
            else
                theta > 0
            end
            if suggested != candidate
                candidate = suggested
                reason = 0 < theta < weak ? :weak : :facets
                evidence = false
            end
        end
        # An isolated pair of narrow facets limits what the new
        # section fit can infer. A continuous unsupported ruling
        # across the whole wall also defeats an earlier local mark.
        if a.unsampled[e] || s.ruling[i]
            evidence && (reason = :facets)
            evidence = false
        end
        marked[i] |= candidate
        unmarked[i] |= !candidate
        if !evidence && why[i] === :none
            why[i] = reason === :none ? :hidden : reason
        end
    end
    for i in eachindex(why)
        if why[i] !== :joint
            s.ray[i] = marked[i]
            marked[i] && unmarked[i] && (why[i] = :hidden)
        end
        s.reason[i] = why[i]
        s.decision[i] = why[i] !== :none ? :undecided : s.ray[i] ? :crease : :seam
    end
    for i in profile.internal
        s.decision[i] = :undecided
        s.ray[i] = false
        s.reason[i] = :joint
    end
    return s
end
