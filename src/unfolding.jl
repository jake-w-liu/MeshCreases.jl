# The exact relation between the turn of an edge and the curvature of the wall, and the search that
# collects the turns nearby.
#
# Let T be a facet with its corners on a smooth wall, S the curvature tensor of this wall (positive
# where the body is convex), e an edge of T, w the height of T over e, v the vector from the middle
# of e to the opposite corner, and c half of the edge vector. With
#
#     L(S) = (S(v,v) - S(c,c)) / 2w ,
#
# the turn at an edge is L of the mean curvature over the one facet plus L of the mean curvature
# over the other one. This holds for every shape of the facets, and the curvature may jump anywhere.
# A crease at the edge adds its angle.

# Coefficients of the unknown curvature. If the curvature varies linearly, minus its potential is a
# cubic with 7 second derivatives: S11, S12, S22 at the origin, and the slopes S11,x S11,y = S12,x
# S12,y = S22,x S22,y.
const Linear = SVector{7,Float64}
# If it varies quadratically, 5 more follow from a quartic.
const Quadratic = SVector{12,Float64}

"""
The relation as coefficients `(a, b, c)` with `L = a S11 + b S12 + c S22`, for the facet with the
edge `p`-`q` and the opposite corner `o`. The first axis points across the edge whose turn is
wanted. Lengths along the second axis are divided by `scale`. Long and flat facets then have
coefficients of equal size.
"""
@inline function relation(p::Vec2, q::Vec2, o::Vec2, scale)
    c = (q - p) / 2
    v = o - (p + q) / 2
    w = abs(c[1] * v[2] - c[2] * v[1]) / norm(c)
    v2 = v[2] / scale
    c2 = c[2] / scale
    return SVector(v[1]^2 - c[1]^2, 2(v[1] * v2 - c[1] * c2), v2^2 - c2^2) / 2w
end
@inline magnitude(k) = sqrt(k[1]^2 + k[2]^2 / 2 + k[3]^2)
@inline constant_part(a) = SVector(a[1], a[2], a[3])

"""
Coefficients for a curvature that varies linearly. The mean over a facet is the value at its center
`x`.
"""
@inline linear_row(k, x) =
    Linear(k[1], k[2], k[3], k[1] * x[1], k[1] * x[2] + k[2] * x[1], k[2] * x[2] + k[3] * x[1], k[3] * x[2])

"""
Coefficients for a curvature that varies quadratically, from the means of x^2, x y and y^2 over the
facet `t`.
"""
@inline function quadratic_row(k, t, scale)
    p, q, o = Vec2(t[1][1], t[1][2] / scale), Vec2(t[2][1], t[2][2] / scale), Vec2(t[3][1], t[3][2] / scale)
    m = (p + q + o) / 3
    u, v, w = p - m, q - m, o - m
    xx = m[1]^2 + (u[1]^2 + v[1]^2 + w[1]^2) / 12
    yy = m[2]^2 + (u[2]^2 + v[2]^2 + w[2]^2) / 12
    xy = m[1] * m[2] + (u[1] * u[2] + v[1] * v[2] + w[1] * w[2]) / 12
    return Quadratic(k[1], k[2], k[3],
        k[1] * m[1], k[1] * m[2] + k[2] * m[1], k[2] * m[2] + k[3] * m[1], k[3] * m[2],
        k[1] * xx / 2, k[1] * xy + k[2] * xx / 2, k[1] * yy / 2 + k[2] * xy + k[3] * xx / 2,
        k[2] * yy / 2 + k[3] * xy, k[3] * yy / 2)
end

"""
Largest distance between the facet `t` and the wall with the curvature parameters `x`, at 42 points
between its corners. The curvature is minus the second derivative of the height, so the same
parameters give the height of the wall.
"""
function distance_from_wall(x::SVector{K}, t, scale) where {K}
    k(i) = i <= K ? x[i] : 0.0
    corners = map(v -> Vec2(v[1], v[2] / scale), t)
    function height(v)
        X, Y = v[1], v[2]
        return -(k(1) * X^2 / 2 + k(2) * X * Y + k(3) * Y^2 / 2 +
                 k(4) * X^3 / 6 + k(5) * X^2 * Y / 2 + k(6) * X * Y^2 / 2 + k(7) * Y^3 / 6 +
                 k(8) * X^4 / 24 + k(9) * X^3 * Y / 6 + k(10) * X^2 * Y^2 / 4 + k(11) * X * Y^3 / 6 + k(12) * Y^4 / 24)
    end
    at_corners = map(height, corners)
    largest = 0.0
    for i in 0:8, j in 0:8-i
        weights = (i, j, 8 - i - j)
        largest = max(largest, abs(height(sum(weights .* corners) / 8) - sum(weights .* at_corners) / 8))
    end
    return largest
end

# -------------------------------------------------------------------------------------- the search
"One edge near the edge `e` whose turn is studied, as an equation for the curvature."
struct Neighbor
    row::Linear                     # turn = row * (curvature and its slopes)
    near_part::SVector{3,Float64}   # part of the facet that is nearer to e, for constant curvature
    size::Float64                   # size of the coefficients
    turn::Float64
    depth::Float64                  # distance of the middle of the edge from e
    edge::Int
end

const Waiting = Tuple{Float64,Int,NTuple{3,Vec2}}       # cost, facet, corners in the plane

"State of a search after one step: how many facets and shared edges it has found, and the cost of the step."
struct Step
    facets::Int
    shared::Int
    cost::Float64
end

"""
Facets around an edge `e`, unfolded one after another into a plane. The edge lies on the second
axis. For the view of one side, its facets have negative first coordinates, and the height of the
first facet is the unit of length. A `Patch` is a workspace that serves for all edges.
"""
mutable struct Patch
    stamp::Vector{Int}              # last search that has reached each facet
    slot::Vector{Int}               # its position in the lists below
    search::Int                     # number of the current search
    facets::Vector{Int}
    corners::Vector{NTuple{3,Vec2}}
    ways::Vector{Int}               # number of equally short paths to each facet
    neighbors::Vector{Neighbor}     # equations that a search on one side has found
    shared::Vector{Int}             # edges between two facets of the patch that a search on both sides has found
    steps::Vector{Step}
    front::Vector{Waiting}
    wanted::Linear                  # coefficients of the first facet for the turn at e
    size::Float64                   # and their size
    unit::Float64                   # unit of length
    scale::Float64                  # lengths along e are divided by it
    lateral::Float64                # weight of distances along e in the search
end
Patch(facets, lateral) = Patch(zeros(Int, facets), zeros(Int, facets), 0,
    Int[], NTuple{3,Vec2}[], Int[], Neighbor[], Int[], Step[], Waiting[], zero(Linear), 0.0, 1.0, 1.0, lateral)

@inline function center(corners, scale)
    x = (corners[1] + corners[2] + corners[3]) / 3
    return Vec2(x[1], x[2] / scale)
end

function clear!(patch::Patch)
    patch.search += 1
    empty!(patch.facets)
    empty!(patch.corners)
    empty!(patch.ways)
    empty!(patch.neighbors)
    empty!(patch.shared)
    empty!(patch.steps)
    empty!(patch.front)
end
function place!(patch::Patch, facet, corners)
    push!(patch.facets, facet)
    push!(patch.corners, corners)
    push!(patch.ways, 1)
    patch.stamp[facet] = patch.search
    patch.slot[facet] = length(patch.facets)
end

"Starts the view of the side of facet `f`. Returns half of the length of `e`, a little shortened."
function start_side!(patch::Patch, mesh::Surface, e, f)
    clear!(patch)
    s = side_of(mesh, f, e)
    l = mesh.side_lengths[f][s]
    w = mesh.heights[f][s]
    y = mesh.feet[f][s] - l / 2
    patch.unit = w
    patch.scale = (l / 2 + max(l / 2, abs(y))) / w
    p, q, o = Vec2(0, -l / 2w), Vec2(0, l / 2w), Vec2(-1, y / w)
    corners = s == 1 ? (p, q, o) : s == 2 ? (o, p, q) : (q, o, p)
    place!(patch, f, corners)
    k = relation(p, q, o, patch.scale)
    patch.wanted = linear_row(k, center(corners, patch.scale))
    patch.size = magnitude(k)
    return (1 - 1e-6) * l / 2w
end

"Starts the view over both sides of `e`. The unit of length is the mean height of the two facets."
function start_both!(patch::Patch, mesh::Surface, e)
    clear!(patch)
    f, g = mesh.neighbors[e]
    s, o = side_of(mesh, f, e), side_of(mesh, g, e)
    l = mesh.side_lengths[f][s]
    wf, wg = mesh.heights[f][s], mesh.heights[g][o]
    unit = (wf + wg) / 2
    yf = mesh.feet[f][s] - l / 2
    yg = l / 2 - mesh.feet[g][o]
    patch.unit = unit
    patch.scale = (l / 2 + max(l / 2, abs(yf), abs(yg))) / unit
    p, q = Vec2(0, -l / 2unit), Vec2(0, l / 2unit)
    a, b = Vec2(-wf, yf) / unit, Vec2(wg, yg) / unit
    c = s == 1 ? (p, q, a) : s == 2 ? (a, p, q) : (q, a, p)
    d = o == 1 ? (q, p, b) : o == 2 ? (b, q, p) : (p, b, q)
    place!(patch, f, c)
    place!(patch, g, d)
    return (relation(p, q, a, patch.scale), c), (relation(q, p, b, patch.scale), d)
end

"""
Corners of the facet `g` in the plane, where `g` lies behind side `s` of the facet in the given
slot.
"""
@inline function unfold(patch::Patch, mesh::Surface, slot, s, g)
    e = mesh.facet_edges[patch.facets[slot]][s]
    o = side_of(mesh, g, e)
    p, q = patch.corners[slot][s], patch.corners[slot][next_side(s)]
    t = q - p
    t = t / norm(t)
    out = Vec2(t[2], -t[1])
    a = q - t * (mesh.feet[g][o] / patch.unit) + out * (mesh.heights[g][o] / patch.unit)
    return o == 1 ? (q, p, a) : o == 2 ? (a, q, p) : (p, a, q)
end

"""
How a search spreads from an edge: `e` is the edge, and `stops` marks the edges that no search
crosses.
"""
struct Search
    e::Int
    stops::BitVector
    straight::Bool                  # straight behind e, the nearest facet first, or by distance
    half_width::Float64             # only facets that reach into this strip behind e count
    both_sides::Bool
end

"""
Looks at the edges of the facet in the given slot. An edge between two facets of the patch is found. A
search on one side keeps it as a `Neighbor`. A facet behind any other edge waits in the front, with its cost.
"""
function look!(patch::Patch, mesh::Surface, slot, search::Search)
    f = patch.facets[slot]
    @inbounds for s in 1:3
        e = mesh.facet_edges[f][s]
        (e == search.e || !is_inner(mesh, e) || search.stops[e]) && continue
        g = other_facet(mesh, e, f)
        if patch.stamp[g] == patch.search
            other = patch.slot[g]
            other < slot || continue
            search.both_sides ? push!(patch.shared, e) :
            push!(patch.neighbors, neighbor(patch, mesh, e, slot, s, other, side_of(mesh, g, e)))
        else
            c = unfold(patch, mesh, slot, s, g)
            x = center(c, patch.scale)
            search.both_sides || x[1] < 0 || continue
            max(c[1][2], c[2][2], c[3][2]) > -search.half_width || continue
            min(c[1][2], c[2][2], c[3][2]) < search.half_width || continue
            cost = search.straight ? -max(c[1][1], c[2][1], c[3][1]) : hypot(x[1], patch.lateral * x[2])
            push!(patch.front, (cost, g, c))
        end
    end
end

"The edge `e` between side `s` of the facet in slot `i` and side `o` of the facet in slot `j`."
@inline function neighbor(patch, mesh, e, i, s, j, o)
    a, b = patch.corners[i], patch.corners[j]
    x, y = center(a, patch.scale), center(b, patch.scale)
    ka = relation(a[s], a[next_side(s)], a[next_side(next_side(s))], patch.scale)
    kb = relation(b[o], b[next_side(o)], b[next_side(next_side(o))], patch.scale)
    # The two facets can place their common edge differently, because the wall is not a plane. The
    # mean counts.
    p, q = (a[s] + b[next_side(o)]) / 2, (a[next_side(s)] + b[o]) / 2
    # If both facets are equally far from the studied edge, both are the nearer one.
    equal = abs(x[1] - y[1]) <= TIE
    return Neighbor(linear_row(ka, x) + linear_row(kb, y), equal ? ka + kb : x[1] > y[1] ? ka : kb,
        magnitude(ka) + magnitude(kb), mesh.turns[e], -(p[1] + q[1]) / 2, e)
end

"""
Adds the next facet, if its cost is at most `limit`, together with all others of the same cost.
Returns the cost, or `Inf` if there is none. On symmetric meshes, equally short paths can lead to
the same facet. The mean of its positions does not depend on their order.
"""
function grow!(patch::Patch, mesh::Surface, search::Search, limit=Inf)
    front = patch.front
    while !isempty(front)
        low = minimum(first, front)
        low <= limit || return Inf
        old = length(patch.facets)
        k = 1
        while k <= length(front)
            cost, g, c = front[k]
            if cost > low + TIE
                k += 1
                continue
            end
            front[k] = front[end]
            pop!(front)
            if patch.stamp[g] != patch.search
                place!(patch, g, c)
            elseif (i = patch.slot[g]) > old
                n = patch.ways[i] += 1
                patch.corners[i] = patch.corners[i] .+ (c .- patch.corners[i]) ./ n
            end
        end
        for i in old+1:length(patch.facets)
            look!(patch, mesh, i, search)
        end
        length(patch.facets) > old && return low
    end
    return Inf
end

"""
Adds the nearest facets until there are `count`, and then all others at the same distance. The steps are kept, because
a search for fewer facets is the beginning of this one.
"""
function grow_to!(patch::Patch, mesh::Surface, search::Search, count)
    note(cost) = push!(patch.steps, Step(length(patch.facets), length(patch.shared), cost))
    note(0.0)
    reach = 0.0
    while length(patch.facets) < count
        cost = grow!(patch, mesh, search)
        cost < Inf || break
        note(cost)
        reach = max(reach, cost)
    end
    while (cost = grow!(patch, mesh, search, reach + TIE)) < Inf
        note(cost)
    end
end

"How many facets and shared edges a search for `count` facets finds, if a longer one has kept its `steps`."
function beginning(steps, count)
    i = 1
    reach = 0.0
    while steps[i].facets < count && i < length(steps)
        i += 1
        reach = max(reach, steps[i].cost)
    end
    while i < length(steps) && steps[i+1].cost <= reach + TIE
        i += 1
    end
    return steps[i].facets, steps[i].shared
end

# A tiny ridge keeps the normal equations regular. A result that depends on it is rejected, and so is a
# matrix that is not positive definite because of rounding.
const RIDGE = 1e-10
@inline factor(G::SMatrix{N,N}) where {N} = cholesky(Symmetric(G + (RIDGE * tr(G) / N) * one(G)); check=false)
@inline function solve(G, b)
    C = factor(G)
    return issuccess(C) ? C \ b : NaN * b
end
