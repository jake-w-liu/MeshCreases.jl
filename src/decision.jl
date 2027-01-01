# The labels for one wavelength.

"""
Labels of the edges of a triangle mesh, from [`select_edges`](@ref) or [`decide`](@ref). All vectors
below have one entry for each edge.

- `edges`: the two vertices of the edge, as numbers of the input.
- `label`: `:crease` or `:seam`. At a crease the body has an edge, and a wave is diffracted there. A
  seam only divides a smooth wall.
- `proven`: historical name for the heuristic mark. Even marked labels can be wrong.
  Use `decisions(result)` to replace unmarked guesses with `:undecided`.
- `reason`: why the method withheld a mark, or `:none`.
  - `:errors`: possible rounding of the saved positions obscures the turn.
  - `:facets`: the facets can be plane walls that meet at creases, or cells of a smooth wall.
  - `:hidden`: there is a crease or a narrow bend, but it may run beside the mesh line.
  - `:wave`: the wall bends with a radius below one wavelength.
  - `:weak`: a bend could explain the turn, or the ray mask omits a crease in the local fit.
  - `:joint`: the mesh does not say how the surfaces continue, for example at a gap or where another
    wall touches the edge.
- `angle`: the turn of the edge in radians that smooth walls beside it do not explain, positive where
  a closed shell is convex. On open surfaces the first triangle sets the sign. The angle is
  zero at boundaries without a second facet.

The input may hold several copies of a vertex. The other fields say how they were joined.

- `vertex`: for each vertex of the input the copy that stands for it in `edges`.
- `sides`: for each triangle the numbers of its three edges, from corner 1 to 2, 2 to 3 and 3 to 1.
  The number is 0 if no edge survives at this side. A triangle can have positive area and
  still be too thin to resolve. A side it shares with a surviving triangle keeps its number.
- `joined`: number of vertices that were joined to another copy.
- `refused`: number of points that lie within the rounding error of one another, but could not be
  joined without a guess.
- `gaps`: number of open edges that run along another open edge at a small distance.
"""
struct CreaseSelection
    edges::Vector{NTuple{2,Int}}
    label::Vector{Symbol}
    proven::BitVector
    reason::Vector{Symbol}
    angle::Vector{Float64}
    sides::Vector{NTuple{3,Int}}
    vertex::Vector{Int}
    joined::Int
    refused::Int
    gaps::Int
end

"""
    decisions(result::CreaseSelection) -> Vector{Symbol}

Return `:crease` or `:seam` for marked edges and `:undecided` for the others.
The binary guesses in `result.label` are unchanged.
"""
decisions(s::CreaseSelection) = ifelse.(s.proven, s.label, :undecided)

function Base.show(io::IO, s::CreaseSelection)
    number(l) = count(==(l), s.label)
    print(io, "CreaseSelection: $(length(s.edges)) edges, $(number(:crease)) creases and $(number(:seam)) seams, ",
        "$(count(s.proven)) marked (proven flag)")
end

# Conversion can overflow for extreme ratios even with finite input.
# The limits keep products and divisions by the normalized size finite.
function working_wave(e::Evidence, w::Float64)
    return e.power == 0 ? w : clamp(ldexp(w, e.power), 0x1p-970, 0x1p970)
end

"""
    decide(evidence, wavelength) -> CreaseSelection

Labels for one wavelength from the [`Evidence`](@ref) of a mesh. The wavelength has the unit of the
points.
"""
function decide(evidence::Evidence, wavelength::Real)
    wave = check_wavelength(wavelength)
    result = SheetModels.check_sheet(local_decision(evidence,wave,0.),evidence,wave)
    # The wavelength test can suppress a ray even when the fitted
    # walls meet at a crease. All pieces must support a seam. Keep
    # the explanation if another test already withheld this mark.
    for (i,e) in evidence.parts
        result.proven[i] && result.label[i]===:seam || continue
        is_inner(evidence.mesh,e) && isnan(evidence.joints[e]) &&
            !evidence.partial_contact[e] && fitted_fold(evidence,e) || continue
        result.proven[i] = false
        result.reason[i] = :weak
    end
    return check_storage!(result,evidence,wave)
end

fitted_fold(E,e) = !E.flat[e] && E.creases[e] && !iszero(E.excess[e])

# Until a complete wall fit resolves this residual, do not let a
# shared smooth fit obscure a persistent change along a sampled row.
function residual_jump(E,e)
    return abs(E.excess[e]) > max(E.settings.certain*E.roundoff[e],
        min(SIMILAR*E.errors[e],E.settings.straight*abs(E.mesh.turns[e])))
end

# Over a triangle the minimum width is its shortest altitude h.
# If all three vertices move by at most r, their old projections
# onto the new normal occupy an interval of length at most 2r.
# Thus h*sin(angle)<=2r. When 2r<h, linear motion of the vertices
# cannot cross a degenerate triangle or turn the normal past 90°.
function storage_turn(m,e,r)
    a = 0.0
    for f in m.neighbors[e]
        h = minimum(m.heights[f])
        2r<h || return Inf
        a += asin(2r/h)
    end
    return a
end

# A step at the source can hide a relevant jump or erase one. Keep
# the ray choice. Check all pieces of a subdivided side.
function storage_conflict(E,e,crease,weak)
    E.storage>E.resolution && is_inner(E.mesh,e) || return false
    turn = abs(E.mesh.turns[e])
    # At a candidate crease the displacement must not be able to
    # flatten the measured turn. At a seam, compare the possible
    # *change* of normal with the smallest relevant jump. A smooth
    # wall already has a nonzero turn between sampled panels.
    limit = crease ? turn : weak/ALLOWANCE
    return storage_turn(E.mesh,e,E.storage)>=limit
end

function check_storage!(s,E,wavelength)
    E.storage>E.resolution || return s
    weak = 16*E.settings.tolerance*working_wave(E,wavelength)/(pi*E.size)
    for (i,e) in E.parts
        s.reason[i]===:none || continue
        crease = s isa CreaseSelection ? s.label[i]===:crease : s.decision[i]===:crease
        storage_conflict(E,e,crease,weak) || continue
        if s isa CreaseSelection
            s.proven[i] = false
        else
            s.decision[i] = :undecided
        end
        s.reason[i] = :errors
    end
    return s
end

# Keep the historical exact cutoff in the original classifier. Use an
# angular tolerance for reasons in the fitted profile and assembly.
function local_decision(evidence::Evidence, wavelength::Real, tie, restored=nothing)
    wave = working_wave(evidence, check_wavelength(wavelength))
    mesh, settings = evidence.mesh, evidence.settings
    # Two surfaces that are nearer to each other than this are one body for the wave.
    tolerance = settings.tolerance * wave
    # Spread evenly over half the girth of the body, a weaker crease moves the wall by less than this distance. No wall of
    # a convex body is wider.
    weakest = 16tolerance / (pi * evidence.size)
    harmless = weakest / ALLOWANCE

    n = length(mesh.edges)
    crease = falses(n)
    proven = falses(n)
    reason = fill(:none, n)
    at_joint = falses(length(mesh.points))
    for e in 1:n
        if !isnan(evidence.joints[e])
            crease[e] = is_crease_at_joint(evidence, e, weakest)
            for v in mesh.edges[e]
                at_joint[v] = true
            end
        elseif mesh.neighbors[e][2] == BORDER
            crease[e] = proven[e] = true
        else
            angle = evidence.creases[e] ? abs(evidence.excess[e]) : 0.0      # of the crease on the simplest body
            smooth = is_smooth(evidence, e, tolerance / ALLOWANCE, harmless, wave)
            crease[e] = angle > weakest && !smooth
            proven[e] = crease[e] ? is_proven_crease(evidence, e, tolerance / ALLOWANCE, weakest) : smooth && angle <= harmless
            # A crease of the simplest body that is dropped, because a smooth wall is as good for this wave, or because it is weak.
            angle > 0 && !crease[e] && (reason[e] = angle > weakest ? :facets : :weak)
        end
    end
    for e in findall(evidence.partial_contact)
        proven[e] = false
        for v in mesh.edges[e]
            at_joint[v] = true
        end
    end
    mend_ends!(crease, proven, at_joint, evidence, weakest, restored)

    seam_turns = zeros(length(mesh.points))                         # the largest turn of a seam at each vertex
    for e in 1:n, v in mesh.edges[e]
        crease[e] || !is_inner(mesh, e) || (seam_turns[v] = max(seam_turns[v], abs(mesh.turns[e])))
    end
    for e in 1:n
        if proven[e]
            reason[e] = :none
        elseif any(v -> at_joint[v], mesh.edges[e])
            reason[e] = :joint
        elseif reason[e] === :none
            reason[e] = missing_proof(evidence, e, crease[e], maximum(v -> seam_turns[v], mesh.edges[e]), tolerance / ALLOWANCE, wave, tie)
        end
    end
    return for_input(evidence, crease, proven, reason)
end

"""
Does the mesh prove a crease at `e`? It must be strong enough for the wave, and more than the rounding of the numbers.
The walls on both sides must be straight there. So neither the first rows nor one smooth wall over both sides may explain more
than a twentieth of the turn.

A crease can also run beside the mesh line. Then a part of its turn shows at the first row. Let the bend turn
by `v` at the edge and by `r` at the first row, at the distance `w`. Its wall is at most
`w r v / (r + v) <= w r` away from the facets, and this must not matter for the wave. Irregular meshes show `r` up to
four times too small. The bound is twice what the row shows, and it is doubled here.

Each wall must also go on behind its first row. If a similar crease follows there, the edges could be the
crests of a wave with four cells for each period, because the row between them does not turn.
"""
function is_proven_crease(evidence::Evidence, e, near, weakest)
    turn = abs(evidence.mesh.turns[e])
    turn > weakest && !evidence.flat[e] || return false
    part = evidence.settings.straight / ALLOWANCE * turn
    a, b = evidence.rows[e]
    2(a.bound + b.bound) + 1e-9 <= part && evidence.hidden[e] >= turn - part || return false
    return all(row -> 2row.depth * row.bound <= near && row.behind <= turn / SIMILAR, (a, b))
end

"""
Can one smooth wall stand for the facets at `e`? Two facets in one plane are one facet, and the line between them is no edge of
the surface. Their angle must be known far better than the weakest crease that matters, as in double precision. At all
other edges, a crease that hides there must be too weak to matter for the wave. The wall must also be
near to the facets at both ends of the edge, and it must bend with a radius of at least one wavelength.

If the simplest body has no crease at `e`, it is a proven seam. Otherwise there are two bodies, for example a
chamfer and a round edge, which are the same for the wave. The smooth one is simpler, but there is no proof.
"""
function is_smooth(evidence::Evidence, e, near, harmless, wave)
    roundoff = evidence.roundoff[e]                                 # the turn is known up to this error
    evidence.flat[e] && roundoff <= ONE_PLANE * harmless && return true
    max(evidence.hidden[e], cancelling_crease(evidence, e)) + roundoff <= harmless || return false
    return evidence.flat[e] || evidence.distances[e] <= near && evidence.curvatures[e] * wave <= 1 / ALLOWANCE
end

"""
The angle of a crease that could cancel the bend of the walls at `e`, or zero. Where a flat wall meets a round one, for example, an
edge with such a crease hardly turns, and one smooth wall over both sides fits nearly as well. The first rows still show
the crease: they predict a bend, and the edge lacks more than a good part of it. They count only if this bend is at least an
eighth of the largest one that they permit. On a regular round wall it is a quarter.
"""
function cancelling_crease(evidence::Evidence, e)
    a, b = evidence.rows[e]
    bend = a.mean + b.mean
    abs(bend) >= (a.bound + b.bound) / 8 || return 0.0              # never if a row is missing, because its bound is infinite
    missing_bend = abs(evidence.mesh.turns[e] - bend)
    return missing_bend > evidence.settings.crease_part * (abs(a.mean) + abs(b.mean)) ? missing_bend : 0.0
end

"""
The reason why the label of `e` has no proof. A crease can be weaker than the bend of the walls beside it, which shows in the turn
of `e` and in the largest turn `beside` of a seam at its ends. A strip between two creases that is narrower than a quarter of a
wavelength is too small for the wave, and so is a wall that bends with a radius below one wavelength.
"""
function missing_proof(evidence::Evidence, e, is_crease, beside, near, wave, tie=0.)
    mesh, rows = evidence.mesh, evidence.rows[e]
    turn, excess = mesh.turns[e], evidence.excess[e]
    # Two equally strong adjacent turns can exchange order under a
    # rigid motion. Require a resolved difference to call one weaker.
    is_crease && abs(excess)+TIE < max(3abs(turn - excess), beside) && return :weak
    is_crease && any(i -> rows[i].closed && height_over(mesh, mesh.neighbors[e][i], e) < wave / 4, 1:2) && return :wave
    is_unexplained(mesh, evidence.rows, e) && return :hidden
    abs(turn) > pi / 6 + tie && return :facets
    evidence.likely_curvatures[e] * wave > 1 && return :wave
    evidence.distances[e] > near && return :facets
    sharpest = maximum(evidence.likely_curvatures[j] for f in mesh.neighbors[e] for j in mesh.facet_edges[f])
    return sharpest * wave > 1 / ALLOWANCE ? :wave : :weak
end

"""
At a joint, the edge is a crease if the walls that meet there leave a good part of the turn between them. The first row
of each wall shows its bend.
"""
function is_crease_at_joint(evidence::Evidence, e, weakest)
    turn = abs(evidence.joints[e])
    isfinite(turn) || return true
    excess = turn - evidence.joint_bends[e]
    return excess > max(weakest, evidence.settings.crease_part * turn)
end

"""
A crease is a line. It ends at a border, at a joint or at another crease, but not inside a wall. So a hole of one edge
in a line is closed, and creases without a proof that end inside a wall are dropped, one edge after the other. Steep
edges and those that no smooth wall explains stay. If a crease that stays ends inside a wall, its line must go on, and
the dropped edges that continue it come back.
"""
function mend_ends!(crease, proven, at_joint, evidence::Evidence, weakest, restored=nothing)
    mesh = evidence.mesh
    may_end = copy(at_joint)
    creases_at = zeros(Int, length(mesh.points))
    lines_at = [Int[] for _ in mesh.points]                         # all creases before the first step
    for e in eachindex(mesh.edges), v in mesh.edges[e]
        is_inner(mesh, e) || (may_end[v] = true)
        crease[e] || continue
        creases_at[v] += 1
        push!(lines_at[v], e)
    end
    is_end(v) = creases_at[v] == 1 && !may_end[v]
    stays(e) = proven[e] || evidence.errors[e] == 0 || !isnan(evidence.joints[e])
    is_loose(e) = crease[e] && !stays(e) && any(is_end, mesh.edges[e])
    close_holes!(crease, proven, creases_at, lines_at, is_end, evidence, weakest)
    queue = [e for e in eachindex(mesh.edges) if is_loose(e)]
    while !isempty(queue)
        e = pop!(queue)
        is_loose(e) || continue
        crease[e] = false
        for v in mesh.edges[e]
            creases_at[v] -= 1
            append!(queue, lines_at[v])
        end
    end

    ends = [v for v in eachindex(mesh.points) if is_end(v)]
    while !isempty(ends)
        # All ends grow by one edge at the same time, so that their order does not matter.
        found = [continuation(mesh, v, lines_at[v], crease, evidence.settings) for v in ends]
        if !isnothing(restored)
            # If both ends chose this edge, it cannot belong to a
            # dangling path. Otherwise remember where the line started.
            for (v,e) in zip(ends,found)
                iszero(e) && continue
                restored[e] = restored[e] in (0,v) ? v : -1
            end
        end
        filter!(>(0), unique!(found))
        for e in found, v in mesh.edges[e]
            crease[e] = true
            creases_at[v] += 1
        end
        ends = [v for e in found for v in mesh.edges[e] if is_end(v)]
    end
    return nothing
end

"""
An edge without a crease between two loose ends is a hole in a line, if it continues both of them and is not too weak for
the wave. It becomes a crease, unless it is a proven seam.
"""
function close_holes!(crease, proven, creases_at, lines_at, is_end, evidence::Evidence, weakest)
    mesh = evidence.mesh
    direction(e, v) = normalize(mesh.points[sum(mesh.edges[e])-v] - mesh.points[v])
    continues(e, v) = -dot(direction(e, v), direction(lines_at[v][findfirst(j -> crease[j], lines_at[v])], v)) > evidence.settings.alignment
    holes = [e for e in eachindex(mesh.edges) if !crease[e] && !proven[e] && is_inner(mesh, e) && isnan(evidence.joints[e]) &&
             abs(evidence.excess[e]) > weakest && all(v -> is_end(v) && continues(e, v), mesh.edges[e])]
    for e in holes, v in mesh.edges[e]
        crease[e] = true
        creases_at[v] += 1
        push!(lines_at[v], e)
    end
    return nothing
end

"The edge without a crease among `lines` that continues the only crease at the vertex `v`, or zero."
function continuation(mesh::Surface, v, lines, crease, settings)
    direction(e) = normalize(mesh.points[sum(mesh.edges[e])-v] - mesh.points[v])
    line = direction(lines[findfirst(e -> crease[e], lines)])
    # A branch can have two equally straight continuations. Retain
    # neither on the basis of traversal order. Compare the best two
    # scores after the search to make near ties independent of order.
    best, first, second = 0, -Inf, -Inf
    for e in lines
        crease[e] && continue
        straight = -dot(direction(e), line)
        if straight > first
            best, first, second = e, straight, first
        elseif straight > second
            second = straight
        end
    end
    return first > max(settings.alignment, second) + TIE ? best : 0
end

"""
The labels for the edges of the input. If such an edge consists of several parts, a crease at one of
them counts first, then a part without a proof, and then the larger angle.
"""
function for_input(evidence::Evidence, crease, proven, reason)
    rank(e) = (crease[e], !proven[e], abs(evidence.excess[e]))
    chosen = zeros(Int, length(evidence.edges))
    for (i, e) in evidence.parts
        (chosen[i] == 0 || rank(e) > rank(chosen[i])) && (chosen[i] = e)
    end
    c = evidence.connection
    gaps = count(e -> evidence.mesh.neighbors[e][2] == GAP, chosen)
    return CreaseSelection(copy(evidence.edges), [crease[e] ? :crease : :seam for e in chosen], proven[chosen], reason[chosen],
        evidence.excess[chosen], copy(evidence.sides_of_input), copy(c.vertex), c.joined, c.refused, gaps)
end
