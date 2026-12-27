# The triangle mesh with the connections between its facets and the lengths and angles that the
# method needs.

const Vec2 = SVector{2,Float64}
const Vec3 = SVector{3,Float64}
const Triangle = NTuple{3,Int}

# What stands in place of the second facet of an edge that does not belong to two regular facets.
const BORDER = 0        # free edge of an open sheet
const JUNCTION = -1     # more than two facets that do not enclose material in turn, as at a fin
const TWISTED = -2      # two facets whose orientations cannot agree
const HOLE = -3         # slit that a facet without area has left
const GAP = -4          # another open side runs along this one at a small distance

"""
Triangle mesh. Side `s` of a facet runs from its corner `s` to the next corner, and the opposite
corner is the third one. All lengths have the unit of the points, all angles are in radians.
"""
struct Surface
    points::Vector{Vec3}
    facets::Vector{Triangle}
    edges::Vector{NTuple{2,Int}}            # end points, in the order in which the first facet passes them
    neighbors::Vector{NTuple{2,Int}}        # the two facets of an edge, or one of the constants above as the second
    facet_edges::Vector{NTuple{3,Int}}      # the edge at each side of a facet
    side_lengths::Vector{NTuple{3,Float64}}
    heights::Vector{NTuple{3,Float64}}      # height of the facet over each side
    feet::Vector{NTuple{3,Float64}}         # foot of the opposite corner on each side, from its start
    turns::Vector{Float64}                  # angle between the two facets of an edge, positive where the body is convex
end

@inline next_side(s) = s == 3 ? 1 : s + 1
@inline area_vector(points, t) = cross(points[t[2]] - points[t[1]], points[t[3]] - points[t[1]])
longest_side(points, t) = maximum(s -> norm(points[t[next_side(s)]] - points[t[s]]), 1:3)
@inline is_inner(mesh, e) = mesh.neighbors[e][2] > 0
@inline function side_of(mesh, facet, e)
    sides = mesh.facet_edges[facet]
    return sides[1] == e ? 1 : sides[2] == e ? 2 : 3
end
@inline height_over(mesh, facet, e) = mesh.heights[facet][side_of(mesh, facet, e)]
@inline function other_facet(mesh, e, facet)
    f,g=mesh.neighbors[e]
    # A junction can have many incident facets but has no unique
    # opposite one. Every approach must see the same sentinel.
    return g<=0 || facet==f ? g : f
end

function Surface(points::Vector{Vec3}, facets::Vector{Triangle}, edges, neighbors, facet_edges)
    side_lengths = Vector{NTuple{3,Float64}}(undef, length(facets))
    heights = similar(side_lengths)
    feet = similar(side_lengths)
    for (f, t) in enumerate(facets)
        p = (points[t[1]], points[t[2]], points[t[3]])
        double_area = norm(area_vector(points, t))
        l = ntuple(s -> norm(p[next_side(s)] - p[s]), 3)
        side_lengths[f] = l
        heights[f] = ntuple(s -> double_area / l[s], 3)
        feet[f] = ntuple(s -> dot(p[next_side(next_side(s))] - p[s], p[next_side(s)] - p[s]) / l[s], 3)
    end
    turns = zeros(length(edges))
    for e in eachindex(edges)
        f, g = neighbors[e]
        g > 0 || continue
        a, b = area_vector(points, facets[f]), area_vector(points, facets[g])
        s = cross(a, b)
        turns[e] = copysign(atan(norm(s), dot(a, b)), dot(s, points[edges[e][2]] - points[edges[e][1]]))
    end
    return Surface(points, facets, edges, neighbors, facet_edges, side_lengths, heights, feet, turns)
end

"""
Largest change of the turn of edge `e` if each of its four corners moves by at most one unit of
length: the sum of the lengths of the four gradients.
"""
function sensitivity(mesh::Surface, e)
    opposite = 0.0
    first_end = zero(Vec3)
    second_end = zero(Vec3)
    for (i, f) in enumerate(mesh.neighbors[e])
        f > 0 || return Inf
        s = side_of(mesh, f, e)
        w = mesh.heights[f][s]
        y = mesh.feet[f][s] / mesh.side_lengths[f][s]
        i == 2 && (y = 1 - y)                               # the second facet passes the edge the other way
        opposite += 1 / w
        # Each facet rotates about the edge when a vertex moves in its normal direction.
        # The two endpoint terms share a displacement, so add the vectors before taking norms.
        n = normalize(area_vector(mesh.points, mesh.facets[f]))
        first_end += ((1 - y) / w) * n
        second_end += (y / w) * n
    end
    return opposite + norm(first_end) + norm(second_end)
end

"""
Diameter of a small sphere around the points. The body is never larger. By Jung's theorem, the
smallest such sphere is at most 1.22 times as large as the body. Its center is found by moving
toward the farthest points in smaller and smaller steps.
"""
function enclosing_diameter(points)
    center = sum(points) / length(points)
    best = Inf
    for step in 1:100
        distances = [norm(x - center) for x in points]
        radius = maximum(distances)
        best = min(best, radius)
        # Points that are equally far count together, so that their numbers do not matter.
        farthest = findall(>=(radius * (1 - TIE)), distances)
        center += (sum(points[farthest]) / length(farthest) - center) / (step + 1)
    end
    return 2best
end

"The value in the middle of a list, or the upper one of two. The order of the list changes."
upper_median(list) = partialsort!(list, length(list) ÷ 2 + 1)
