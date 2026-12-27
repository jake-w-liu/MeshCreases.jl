# Walls that touch an edge. A mesh can hold several bodies, and where two of them touch, no wave gets
# between them. So they are one body for the wave. If their outer walls continue each other there, the
# rim of the common wall is no edge of this body.

"Facets sorted into cells of about their own size, so that the facets at a point are found quickly."
struct FacetCells
    keys::Vector{UInt64}
    facets::Vector{Int32}           # in the order of the keys
    levels::Vector{Int}             # the size of the cells of a level is this power of two
    radius::Float64                 # two points that are nearer to each other are the same
end
cell_key(level, x) = hash((level, cell_of(x, exp2(level))))

function FacetCells(mesh::Surface, radius)
    keys = UInt64[]
    facets = Int32[]
    levels = Int[]
    for (f, t) in enumerate(mesh.facets)
        p = map(v -> mesh.points[v], t)
        lo, hi = min.(p...) .- radius, max.(p...) .+ radius
        level = ceil(Int, log2(maximum(hi - lo)))
        level in levels || push!(levels, level)
        a, b = cell_of(lo, exp2(level)), cell_of(hi, exp2(level))
        for i in a[1]:b[1], j in a[2]:b[2], k in a[3]:b[3]
            push!(keys, hash((level, (i, j, k))))
            push!(facets, f)
        end
    end
    order = sortperm(keys)
    return FacetCells(keys[order], facets[order], levels, radius)
end

"The facets that the point `x` touches."
function facets_at!(found, cells::FacetCells, mesh::Surface, x)
    empty!(found)
    for level in cells.levels
        for i in searchsorted(cells.keys, cell_key(level, x))
            f = Int(cells.facets[i])
            f in found || !touches(mesh, f, x, cells.radius) || push!(found, f)
        end
    end
    return found
end

function touches(mesh::Surface, f, x, radius)
    t = mesh.facets[f]
    a, b, c = mesh.points[t[1]], mesh.points[t[2]], mesh.points[t[3]]
    n = normalize(cross(b - a, c - a))
    abs(dot(x - a, n)) <= radius || return false
    inside(p, q) = dot(cross(n, q - p), x - p) >= -radius * norm(q - p)
    return inside(a, b) && inside(b, c) && inside(c, a)
end

"One half plane at an edge that a facet covers: its direction around the edge and the side of the free space."
struct HalfPlane
    angle::Float64
    free_behind::Bool               # free space lies at larger angles, metal at smaller ones
    facet::Int
    error::Float64                  # of the angle
end

"""
The half planes that the facets cover around the middle of the edge `e`, sorted by angle. A facet with
its rim at the edge covers one, and a facet that goes on across the edge covers two.
"""
function half_planes(mesh::Surface, e, facets, radius)
    p, q = mesh.points[mesh.edges[e][1]], mesh.points[mesh.edges[e][2]]
    middle = (p + q) / 2
    axis = normalize(q - p)
    u = normalize(cross(axis, abs(axis[1]) < 0.6 ? Vec3(1, 0, 0) : Vec3(0, 1, 0)))
    v = cross(axis, u)
    planes = HalfPlane[]
    for f in facets
        t = mesh.facets[f]
        c = map(i -> mesh.points[i] - middle, t)
        n = normalize(cross(c[2] - c[1], c[3] - c[1]))
        # A transverse panel can pierce the axis in a single point,
        # but cannot supply a wall along the edge. Allow for uncertainty
        # in both the direction of the edge and the normal of the panel.
        scale = min(norm(q-p),minimum(mesh.heights[f]))
        abs(dot(n,axis)) * scale <= 4radius + TIE*scale || continue
        cuts = Vec3[]
        # A tip at the midpoint can give a spurious wall in this
        # section even if the facet touches the edge at just one point.
        # A line entering the triangle at a corner must also meet its
        # opposite side. Test this in the plane normal to the edge.
        k = findfirst(x -> norm(x) <= 3radius, c)
        if k !== nothing
            project(x) = x - dot(x, axis) * axis
            a = project(c[next_side(k)])
            b = project(c[next_side(next_side(k))])
            d = b - a
            h = dot(d,d)
            tmin = iszero(h) ? 0.0 : clamp(-dot(a,d)/h,0.0,1.0)
            norm(a + tmin*d) <= 3radius || continue
            # The section itself can shrink to the vertex. Take its
            # one-sided limit along the edge. This retains a wall that
            # was subdivided at the midpoint by the adjacent body.
            push!(cuts,a,b)
        else
            along = map(x -> dot(x, axis), c)
            for s in 1:3
                o = next_side(s)
                (along[s] < 0) == (along[o] < 0) && continue
                push!(cuts, c[s] + (c[o] - c[s]) * (along[s] / (along[s] - along[o])))
            end
        end
        length(cuts) == 2 || continue
        width = norm(cuts[1] - cuts[2])
        for x in cuts
            norm(x) > max(1e-3width, 3radius) || continue           # the rim of the facet lies at the edge
            push!(planes, HalfPlane(atan(dot(x, v), dot(x, u)), dot(n, cross(axis, x)) > 0, f, 4radius / norm(x) + 1e-9))
        end
    end
    return sort!(planes; by=h -> h.angle)
end

"""
The walls that meet at an edge, if the facets at its middle are known: their number, the turn between
them if there are two, and a facet of each. Around the edge, metal and free space take turns. Where
facets lie on top of each other with metal on both sides, two bodies touch, and these facets do not
count. The number is zero if all facets lie on top of each other, as inside the common wall of two
bodies, or on a thin sheet that was meshed on both sides.
"""
function meeting_walls(mesh::Surface, e, facets, radius)
    planes = half_planes(mesh, e, facets, radius)
    n = length(planes)
    nothing_there = (0, 0.0, (0, 0))
    many = (3, pi / 1, (0, 0))
    together(a, b) = abs(rem2pi(a.angle - b.angle, RoundNearest)) <= a.error + b.error
    first_plane = findfirst(i -> !together(planes[i], planes[mod1(i - 1, n)]), 1:n)
    first_plane === nothing && return nothing_there
    groups = Vector{HalfPlane}[]
    for i in first_plane:first_plane+n-1
        h, last = planes[mod1(i, n)], planes[mod1(i - 1, n)]
        i > first_plane && together(h, last) ? push!(groups[end], h) : push!(groups, [h])
    end
    # What lies behind and before each group? Facets that all look the same way tell it. Others lie
    # between two groups that tell it.
    m = length(groups)
    agree(g) = all(h -> h.free_behind == g[1].free_behind, g)
    any(agree, groups) || return nothing_there
    function free(k, step)                                          # step: 1 behind the group, -1 before it
        agree(groups[k]) && return groups[k][1].free_behind == (step == 1)
        for i in 1:m
            other = groups[mod1(k + step * i, m)]
            agree(other) && return other[1].free_behind != (step == 1)
        end
    end
    left = [k for k in 1:m if agree(groups[k]) || free(k, 1) || free(k, -1)]
    isempty(left) && return nothing_there
    length(left) == 2 || return many
    a, b = left
    free(a, 1) != free(a, -1) && free(b, 1) != free(b, -1) && free(a, 1) != free(b, 1) || return many
    free(a, 1) || ((a, b) = (b, a))                                 # free space lies between a and b
    wall(k) = groups[k][something(findfirst(h -> h.free_behind == free(k, 1), groups[k]), 1)]
    return 2, mod2pi(wall(b).angle - wall(a).angle) - pi, (wall(a).facet, wall(b).facet)
end
