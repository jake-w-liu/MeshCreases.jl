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
    for (bent, straight) in ((in_a, b), (in_b, a))
        bent && is_straight(straight, turn, settings) || continue
        # All of the bend lies in one cell. This is a chamfer, and the bend belongs to its two creases.
        excess, error = left(straight.mean)
        return Reading(excess, error, abs(excess), error)
    end
    readings = NTuple{2,Float64}[]
    for v in walls.views[e]
        v.used > 0 || continue
        x, y = v.distances
        (a.closed && x > settings.uneven * y || b.closed && y > settings.uneven * x) && continue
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

"""
For every joint the turn between the walls that meet there and the turn that these walls explain by their bend: at a gap,
and where another wall touches an edge. The turn is infinite if more than two walls meet. All other edges get `NaN`.
"""
function turns_at_joints(walls::Walls, across, radius; paired_borders=false)
    mesh = walls.mesh
    turns = fill(NaN, length(mesh.edges))
    bends = zeros(length(mesh.edges))
    bend(e, f) = first_row!(walls.patch, mesh, e, f, walls.stops, walls.settings).mean
    direction(e) = mesh.points[mesh.edges[e][2]] - mesh.points[mesh.edges[e][1]]
    for (e, other) in across
        turns[e] = turn_across_gap(mesh, e, other; stable=paired_borders)
        # Facets of the same orientation pass a common border in opposite directions.
        same = dot(direction(e), direction(other)) < 0 ? 1 : -1
        bends[e] = abs(bend(e, mesh.neighbors[e][1]) + same * bend(other, mesh.neighbors[other][1]))
    end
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
        # Two separately oriented open panels need not agree on the
        # exterior of a solid. When these are exactly the two panels of
        # a measured gap, keep the turn and bends from their inward
        # directions. A third panel still requires the contact test.
        if paired_borders && length(found)==2
            other = get(facing,e,0)
            other > 0 && mesh.neighbors[other][1] in found && continue
        end
        number, turn, outer = meeting_walls(mesh, e, found, radius)
        number > 0 || continue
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
    partial = falses(length(mesh.edges))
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

"Turn between the facet at the open side `e` and the facet at the open side `other` on the other side of a gap."
function turn_across_gap(mesh::Surface, e, other; stable=false)
    "Direction from the side `j` into its facet, at right angles to the side."
    function inward(j)
        t = mesh.facets[mesh.neighbors[j][1]]
        k = side_of(mesh, mesh.neighbors[j][1], j)
        a, b, c = mesh.points[t[k]], mesh.points[t[next_side(k)]], mesh.points[t[next_side(next_side(k))]]
        return normalize(c - a - dot(c - a, b - a) / dot(b - a, b - a) * (b - a))
    end
    a,b = inward(e),inward(other)
    # The cosine alone loses a shallow turn below sqrt(eps()) and
    # can give a flat wall a spurious turn of the same size.
    stable && return atan(norm(cross(a,b)),-dot(a,b))
    return acos(clamp(-dot(a,b), -1, 1))
end
