# The simplest body. Where the mesh does not prove a label, it fits several bodies. The most plausible
# one has smooth walls and as few creases as possible.

"What the walls beside an edge leave of its turn."
struct Reading
    excess::Float64         # after the most precise wall
    error::Float64
    least::Float64          # the smallest excess that any wall leaves
    precise::Float64        # error that two of the three fits reach
end

"""
Error of reading `i` in a list of pairs (excess, error). Where another reading differs from it by more than both errors, the
rest of the difference counts as error, too.
"""
function error_among(readings, i)
    excess, error = readings[i]
    for (other, its_error) in readings
        error = max(error, abs(other - excess) - its_error)
    end
    return error
end

"""
What the walls beside `e` leave of its turn. Three smooth walls are fitted to its neighborhood, and the most precise one
counts. Where the others disagree with it, their difference counts as error. The relation between turn and
curvature is of first order, which adds a twelfth of the third power of every turn. The first rows on the two sides give one more reading. It assumes
that the curvature does not change much from there to the edge. A side that ends right behind the first facet is flat.

The bend beside `e` can end behind the first cell. Two cases are then possible. If the wall is straight on the other side of `e`, too, a single
cell holds all of the bend. The simplest body has a chamfer there with two creases, and not a round edge with one cell. Otherwise
it is a round edge with few cells.

A facet behind which the search ends is not a part of the wall on the other side, if this wall would be
much farther away from it than from the facet of that side. This is how a flat on a round bar looks: its
facet is a chord of the round wall, and the turns at its ends alone do not tell it from a coarse cell.
"""
function remaining_turn(walls::Walls, e)
    settings = walls.settings
    turn = walls.mesh.turns[e]
    a, b = walls.rows[e]
    # What the wall leaves if its two sides cause these turns.
    left(bends...) = (turn - sum(bends), settings.crease_part * sum(abs, bends) + 1e-9)
    in_a, in_b = is_one_cell(walls, a), is_one_cell(walls, b)
    # A one-cell bend can be read from either face. When both
    # readings qualify, keep their midpoint and cover both error
    # intervals. The order of the incident faces carries no evidence.
    first_ok = in_a && is_straight(b,turn,settings)
    second_ok = in_b && is_straight(a,turn,settings)
    if first_ok && second_ok
        x,dx = left(a.mean)
        y,dy = left(b.mean)
        excess = (x+y)/2
        error = max(dx,dy)+abs(x-y)/2
        return Reading(excess,error,min(abs(x),abs(y),abs(excess)),error)
    elseif first_ok || second_ok
        excess,error = left(first_ok ? b.mean : a.mean)
        return Reading(excess,error,abs(excess),error)
    end
    readings = NTuple{2,Float64}[]
    for v in walls.views[e]
        v.used > 0 || continue
        x, y = v.distances
        # Distances are dimensional. A ratio alone would let two
        # roundoff residuals discard an otherwise exact fit. Use
        # the same unit as start_both! and the angular tie margin.
        if a.closed || b.closed
            f,g = walls.mesh.neighbors[e]
            h = (walls.mesh.heights[f][side_of(walls.mesh,f,e)] +
                 walls.mesh.heights[g][side_of(walls.mesh,g,e)])/2
            (a.closed && x > settings.uneven*y + TIE*h ||
             b.closed && y > settings.uneven*x + TIE*h) && continue
        end
        excess, error = excess_and_error(v, settings)
        push!(readings, (excess, error + (v.cubes + abs(turn)^3) / 12 + 1e-9))
    end
    errors = sort!(last.(readings))
    # A polynomial cannot follow a bend that ends behind the first cell. There the first row counts as much as the fits.
    narrow = in_a || in_b
    narrow && push!(readings, left(in_a ? a.near : a.mean, in_b ? b.near : b.mean))
    least = minimum(abs(c) for (c, u) in readings if u <= good_part(turn, settings); init=Inf)
    narrow || a.closed || b.closed || push!(readings, left(a.mean, b.mean))
    isempty(readings) && push!(readings, left(a.mean, b.mean))
    best = argmin(last.(readings))
    excess, error = readings[best][1], error_among(readings, best)
    precise = narrow || length(errors) < 2 ? Inf : max(error, errors[2])
    return Reading(excess, error, min(least, abs(excess)), precise)
end

"A good part of the turn. On regular meshes, an excess or an error can be this part exactly, and it then counts as smaller."
good_part(turn, settings) = (settings.crease_part + 1e-6) * abs(turn)

"Does the first row show that the wall is straight on this side, compared with the turn of the edge?"
is_straight(row::FirstRow, turn, settings) = row.bound <= settings.straight * abs(turn)

"Does the wall bend on this side, and only in the first cell? Then it is straight behind the edge that shows the bend."
function is_one_cell(walls::Walls, row::FirstRow)
    row.main > 0 || return false
    turn = walls.mesh.turns[row.main]
    return abs(turn) > 1e-6 && is_straight(walls.rows[row.main][row.far], turn, walls.settings)
end

"""
Is an edge that turns by `turn` a crease? Every wall must leave more than a good part of its turn, or the excess is
many times its error. An edge that turns less than its wall is no crease.
"""
function stands_out(turn, r::Reading, noise, settings)
    abs(r.excess) > r.error + noise || return false
    abs(r.excess) > settings.certain * (r.precise + noise) && return true
    wall = turn - r.excess
    wall * turn > 0 && abs(turn) <= abs(wall) && return false
    return r.least > good_part(turn, settings)
end

"""
Finds the creases of the simplest body and returns the excess of every edge and its error. An edge that does not turn at
all (`flat`) is none. The clearest creases come first, because a crease also disturbs the walls that its neighbors show.
So an edge has to wait as long as another candidate within two rings of facets has more than twice its excess. The
walls then end at the new creases, and the edges nearby are looked at again. A crease that no longer stands out is taken
back. `noise` is the error of each turn that errors of the points can cause. The edges where the walls end at first are
creases in any case: steep ones, and those that no smooth wall explains.
"""
function simplest_body!(walls::Walls, inner, flat, noise)
    mesh, settings = walls.mesh, walls.settings
    n = length(mesh.edges)
    fixed = copy(walls.stops)
    free = [e for e in inner if !fixed[e]]
    excess = zeros(n)
    errors = zeros(n)
    changes = zeros(Int, n)
    seen = zeros(Int, length(mesh.facets))
    todo = free
    candidate = zeros(n)                                            # its excess, or zero
    for pass in 1:settings.passes
        for e in todo
            reading = remaining_turn(walls, e)
            excess[e], errors[e] = reading.excess, reading.error + noise[e]
            found = !flat[e] && stands_out(mesh.turns[e], reading, noise[e], settings)
            candidate[e] = found ? abs(excess[e]) : 0.0
        end
        next = copy(fixed)
        for (k, e) in enumerate(free)
            candidate[e] > 0 || continue
            next[e] = walls.stops[e] || !any(edges_around(mesh, e, 2, seen, pass * n + k)) do j
                !walls.stops[j] && candidate[j] > 2candidate[e]
            end
        end
        changed = findall(next .!= walls.stops)
        for e in changed
            changes[e] += 1
            changes[e] > 4 && (next[e] = walls.stops[e])            # it comes and goes: the last answer stays
        end
        changed = findall(next .!= walls.stops)
        isempty(changed) && break
        walls.stops .= next
        near = edges_near(mesh, changed, settings)
        look_at_rows!(walls, near)
        look_at_both_sides!(walls, near)
        todo = [e for e in near if !fixed[e]]
    end
    for e in inner
        fixed[e] && (excess[e] = mesh.turns[e])
    end
    return excess, errors
end

"The edges of all facets within `rings` rings around `e`. `mark` is a new number for each call."
function edges_around(mesh::Surface, e, rings, seen, mark)
    edges = Int[]
    ring = [f for f in mesh.neighbors[e] if f > 0]
    seen[ring] .= mark
    for _ in 0:rings
        next = Int[]
        for f in ring, j in mesh.facet_edges[f]
            j == e || push!(edges, j)
            for g in mesh.neighbors[j]
                g > 0 && seen[g] != mark || continue
                seen[g] = mark
                push!(next, g)
            end
        end
        ring = next
    end
    return edges
end

# A narrow intervening facet can lose the direction of its area
# vector. Test the two triangles together with the same determinant
# used for input panels. Overlap returns NaN and breaks the run.
function fan_turn(mesh,j)
    X = mesh.points
    a,b = mesh.edges[j]
    f,g = mesh.neighbors[j]
    apex(h) = X[mesh.facets[h][next_side(next_side(side_of(mesh,h,j)))]]
    return last(panel_hinge(X[a],X[b],apex(f),apex(g)))
end

# A straight rim may be divided at different places on either side
# of a slit. Follow the oriented fan at the end of each gap edge.
# Join only consecutive gap pieces on one flat sheet. The intervening
# triangles can also touch a midpoint that falls at the subdivision.
function gap_runs(mesh)
    parent = collect(eachindex(mesh.edges))
    faces = Dict{Int,Vector{Int}}()
    fan = Int[]
    for (e,(f,z)) in enumerate(mesh.neighbors)
        z == GAP || continue
        a,b = mesh.edges[e]
        empty!(fan)
        g,j = f,e
        # Each inner edge enters the next facet at b. Starting on
        # an open edge, this walk cannot enter a closed vertex fan.
        while true
            push!(fan,g)
            j = mesh.facet_edges[g][next_side(side_of(mesh,g,j))]
            if !is_inner(mesh,j)
                mesh.neighbors[j][2] == GAP || break
                u,v = mesh.edges[j]
                u == b || break
                x,y,w = mesh.points[a],mesh.points[b],mesh.points[v]
                dot(y-x,w-y) > 0 && ray_line(x,y,w) || break
                unite!(parent,e,j)
                for h in fan
                    push!(get!(Vector{Int},faces,h),e)
                end
                break
            end
            fan_turn(mesh,j) <= 128eps() || break
            g = other_facet(mesh,j,g)
        end
    end
    return parent,faces
end

function same_gap_run(runs, mesh, e, other, found)
    parent,faces = runs
    group = find_root(parent,other)
    host = first(mesh.neighbors[e])
    for f in found
        f == host && continue
        any(j -> find_root(parent,j) == group, get(faces,f,())) || return false
    end
    return true
end

# A notch ending at the midpoint leaves two independent fans.
# They can have opposite windings. Accept a single inward direction
# only when both gap sides meet end to end, face this same side and
# give the same half-plane. The fans remain separate.
function gap_tip(mesh, facing, e, other, found)
    length(found) >= 3 && get(facing,other,0) == e || return :check
    f,g = mesh.neighbors[e][1],mesh.neighbors[other][1]
    g in found || return :check
    a,b = mesh.edges[other]
    X = mesh.points
    for h in found, j in mesh.facet_edges[h]
        h != f && h != g && get(facing,j,0) == e || continue
        u,v = mesh.edges[j]
        if a == u || a == v
            x,y,z = b,a,a == u ? v : u
        elseif b == u || b == v
            x,y,z = a,b,b == u ? v : u
        else
            continue
        end
        dot(X[y]-X[x],X[z]-X[y]) > 0 && ray_line(X[x],X[y],X[z]) || continue
        # Several faces of the opposite fan may touch the tip.
        # Leave other contacts for the full section test.
        all(k -> k == f || y in mesh.facets[k], found) || continue
        uniform = norm(gap_inward(mesh,j)-gap_inward(mesh,other)) <= 128eps()
        # A thin triangle can lose its inward direction when its
        # altitude is formed by subtraction. On a common line, the
        # exact panel predicate still distinguishes the half-planes.
        if !uniform && !has_span(X[x],X[y],X[z])
            opposite(k,t) = X[mesh.facets[k][next_side(next_side(side_of(mesh,k,t)))]]
            uniform = panel_kind(X[x],X[y],opposite(h,j),opposite(g,other)) === :overlap
        end
        # Two distinct directions across from this side supply at
        # least three walls. Independent windings can make their
        # section look like a single bend in just one orientation.
        uniform || return :split
        length(found)==3 && return :uniform
    end
    return :check
end

# The assembly's search radius allows for a single-precision export.
# A free rim near the interior of another sheet sees both halves of that
# sheet. They can look like a smooth continuation even when the triangles
# are separate. Keep the exposed rim as a guess only. Do not change a
# paired gap, a possible triangle contact or a nearby opposite border.
function detached_rim(mesh, e, middle, found, radius)
    f, other = mesh.neighbors[e]
    other == BORDER || return false
    X = mesh.points
    P = map(i -> X[i], mesh.facets[f])
    for g in found
        g == f && continue
        Q = map(i -> X[i], mesh.facets[g])
        possible_contact(P,Q,128eps()) && return false
        # The projection must be inside every exposed side. A diagonal
        # within the sheet can pass through the midpoint.
        n = normalize(area_vector(X,mesh.facets[g]))
        for k in 1:3
            is_inner(mesh,mesh.facet_edges[g][k]) && continue
            v = Q[next_side(k)] - Q[k]
            dot(cross(n,v), middle-Q[k]) > 3radius*norm(v) || return false
        end
    end
    return true
end

# The closest mate of a long side can be a separate short piece
# far from its midpoint. Use the opposite rim here for a reciprocal
# slit or a collinear overlap, including folds too steep for a slit.
# Other nearby contacts still need the full section test.
function midpoint_rim(mesh, facing, e, found, middle, radius)
    f,h = mesh.neighbors[e]
    h in (BORDER,GAP) || return 0
    X = mesh.points
    a,b = mesh.edges[e]
    t = X[b]-X[a]
    for g in found
        g == f && continue
        for j in mesh.facet_edges[g]
            mesh.neighbors[j][2] in (BORDER,GAP) || continue
            u,v = mesh.edges[j]
            d = X[v]-X[u]
            norm(cross(t,d)) <= 128eps()*norm(t)*norm(d) || continue
            distance_from_edge(mesh,j,middle) <= 3radius || continue
            get(facing,j,0) == e && return j
            length(found) == 2 || continue
            (has_span(X[a],X[b],X[u]) || has_span(X[a],X[b],X[v])) && continue
            k = argmax(abs.(t))
            l,r = minmax(X[u][k],X[v][k])
            l <= middle[k] <= r || continue
            c = mesh.facets[f][next_side(next_side(side_of(mesh,f,e)))]
            d0 = mesh.facets[g][next_side(next_side(side_of(mesh,g,j)))]
            panel_kind(X[a],X[b],X[c],X[d0]) === :overlap && continue
            return j
        end
    end
    return 0
end

"""
For every joint the turn between the walls that meet there and the turn that these walls explain by their bend: at a gap,
and where another wall touches an edge. The turn is infinite if more than two walls meet. All other edges get `NaN`.
"""
function turns_at_joints(walls::Walls, across, radius; paired_borders=false)
    mesh = walls.mesh
    turns = fill(NaN, length(mesh.edges))
    bends = zeros(length(mesh.edges))
    partial = falses(length(mesh.edges))
    bend(e, f) = first_row!(walls.patch, mesh, e, f, walls.stops, walls.settings).mean
    direction(e) = mesh.points[mesh.edges[e][2]] - mesh.points[mesh.edges[e][1]]
    function paired_turn!(e,other)
        turns[e] = turn_across_gap(mesh, e, other; stable=paired_borders)
        # Facets of the same orientation pass a common border in opposite directions.
        same = dot(direction(e), direction(other)) < 0 ? 1 : -1
        bends[e] = abs(bend(e, mesh.neighbors[e][1]) + same * bend(other, mesh.neighbors[other][1]))
    end
    for (e,other) in across
        paired_turn!(e,other)
    end
    runs = nothing
    facing = paired_borders ? Dict(across) : nothing
    cells = FacetCells(mesh, radius)
    found = Int[]
    for e in eachindex(mesh.edges)
        mesh.neighbors[e][2] < 0 && isnan(turns[e]) && (turns[e] = Inf)
        a, b = mesh.points[mesh.edges[e][1]], mesh.points[mesh.edges[e][2]]
        # Facets that are thinner than the errors of the points touch everything beside them.
        norm(b - a) > 10radius && all(f -> f <= 0 || height_over(mesh, f, e) > 10radius, mesh.neighbors[e]) || continue
        middle = (a + b) / 2
        facets_at!(found, cells, mesh, middle)
        all(f -> f in mesh.neighbors[e], found) && continue
        for f in mesh.neighbors[e]
            f > 0 && !(f in found) && push!(found, f)
        end
        # The nearest piece of the opposite rim need not be the
        # one at this midpoint. Preserve the inward turn for the
        # same straight rim. A third sheet still needs the contact test.
        if paired_borders
            other = get(facing,e,0)
            j = other
            if other == 0 || !(mesh.neighbors[other][1] in found)
                actual = midpoint_rim(mesh,facing,e,found,middle,radius)
                actual > 0 && (j = actual)
            end
            if j > 0
                tip = gap_tip(mesh,facing,e,j,found)
                if tip === :split
                    turns[e] = Inf
                    continue
                end
                matched = tip === :uniform || (length(found)==2 && mesh.neighbors[j][1] in found)
                if !matched
                    isnothing(runs) && (runs = gap_runs(mesh))
                    matched = same_gap_run(runs,mesh,e,j,found)
                end
                if matched
                    j == other || paired_turn!(e,j)
                    continue
                end
            end
        end
        number, turn, outer = meeting_walls(mesh, e, found, radius)
        number > 0 || continue
        if paired_borders && number == 2 && detached_rim(mesh,e,middle,found,radius)
            partial[e] = true
            continue
        end
        turns[e] = number == 2 ? turn : Inf
        number == 2 || continue
        # The outer walls can belong to other edges at the same place. A wall that goes on there is flat.
        bends[e] = abs(sum(outer) do f
            s = findfirst(j -> distance_from_edge(mesh, j, middle) <= 3radius, mesh.facet_edges[f])
            s === nothing ? 0.0 : bend(mesh.facet_edges[f][s], f)
        end)
    end
    # Curved rims with different chord lengths can miss one another at every midpoint,
    # even while the two end caps overlap. Keep the binary guess but withhold its mark.
    for f in eachindex(mesh.facets)
        sides = mesh.facet_edges[f]
        any(e -> isnan(turns[e]) && walls.stops[e], sides) || continue
        t = mesh.facets[f]
        center = sum(v -> mesh.points[v], t) / 3
        facets_at!(found, cells, mesh, center)
        for g in found
            f == g && continue
            n, m = area_vector(mesh.points, t), area_vector(mesh.points, mesh.facets[g])
            dot(n, m) <= -(1 - TIE) * norm(n) * norm(m) || continue
            for e in sides
                isnan(turns[e]) && walls.stops[e] && (partial[e] = true)
            end
            break
        end
    end
    return turns, bends, partial
end

function distance_from_edge(mesh::Surface, e, x)
    a, b = mesh.points[mesh.edges[e][1]], mesh.points[mesh.edges[e][2]]
    return norm(x - a - clamp(dot(x - a, b - a) / dot(b - a, b - a), 0, 1) * (b - a))
end

"Direction from the side `j` into its facet, at right angles to the side."
function gap_inward(mesh,j)
    t = mesh.facets[mesh.neighbors[j][1]]
    k = side_of(mesh, mesh.neighbors[j][1], j)
    a, b, c = mesh.points[t[k]], mesh.points[t[next_side(k)]], mesh.points[t[next_side(next_side(k))]]
    return normalize(c - a - dot(c - a, b - a) / dot(b - a, b - a) * (b - a))
end

"Turn between the facet at the open side `e` and the facet at the open side `other` on the other side of a gap."
function turn_across_gap(mesh::Surface, e, other; stable=false)
    a,b = gap_inward(mesh,e),gap_inward(mesh,other)
    # The cosine alone loses a shallow turn below sqrt(eps()) and
    # can give a flat wall a spurious turn of the same size.
    stable && return atan(norm(cross(a,b)),-dot(a,b))
    return acos(clamp(-dot(a,b), -1, 1))
end
