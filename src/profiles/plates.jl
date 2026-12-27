# A plate is a connected union across turns below coordinate resolution.
# Plate membership suggests a possible support. Every vertex is checked
# separately before accepting an interpolating wall.
function plates(E)
    mesh = E.mesh
    byface = zeros(Int, length(mesh.facets))
    vertices = Vector{Int}[]
    todo = Int[]
    for seed in eachindex(byface)
        byface[seed] == 0 || continue
        id = length(vertices)+1
        byface[seed] = id
        push!(todo, seed)
        points = Int[]
        while !isempty(todo)
            f = pop!(todo)
            append!(points, mesh.facets[f])
            for e in mesh.facet_edges[f]
                E.flat[e] || continue
                g = MC.other_facet(mesh, e, f)
                g > 0 && byface[g] == 0 || continue
                byface[g] = id
                push!(todo, g)
            end
        end
        sort!(points)
        unique!(points)
        push!(vertices, points)
    end
    return (; byface, vertices, rounding = MC.rounding_error(MC.used_points(E)))
end

# In coordinates along and across the proposed crease, check that
# every sample of this flat patch lies on one of its two boundaries.
# A sample between them can rule out a curved continuation.
function strip(m, plane, f, e, axis, origin, length_e, tol)
    facet = m.facets[f]
    i = MC.side_of(m, f, e)
    c = m.points[facet[MC.next_side(MC.next_side(i))]]
    a = c-origin
    y0 = dot(a, axis)
    normal = normalize(cross(axis, a))
    side = cross(normal, axis)
    h0 = dot(side, a)
    h0 > 4tol || return false
    vertices = plane.vertices[plane.byface[f]]
    # Identify the farthest off-axis sample along the strip before
    # computing its slope. No fit or radius needs to be supplied.
    y1, h1 = y0, h0
    for v in vertices
        p = m.points[v]-origin
        abs(dot(p, normal)) <= tol || return false
        h = dot(p, side)
        abs(h) <= tol && continue
        h > tol || return false
        y = dot(p, axis)
        if abs(y-y0) > abs(y1-y0)
            y1, h1 = y, h
        end
    end
    slope = abs(y1-y0) > 4tol ? (h1-h0)/(y1-y0) : 0.0
    width(y) = h0+slope*(y-y0)
    min(width(0.0), width(length_e)) > 4tol || return false
    return all(vertices) do v
        p = m.points[v]-origin
        h = dot(p, side)
        abs(h) <= tol || abs(h-width(dot(p, axis))) <= tol
    end
end

# Three transverse levels at −a, 0 and b admit both the folded graph
# z = t |x| and z = t x (2x + a − b)/(a + b), with t = tan(turn/2).
# The agreement is only at the samples. These equations impose no
# field error bound and give no guarantee about the generating body.
function two_strips(E, plane, e)
    m = E.mesh
    f, g = m.neighbors[e]
    g > 0 && !E.flat[e] && abs(m.turns[e]) < pi-1e-7 || return false
    a, b = m.edges[e]
    origin = m.points[a]
    delta = m.points[b]-origin
    l = norm(delta)
    axis = delta/l
    tol = max(128eps(E.size), 8plane.rounding, 1e-9*l)
    return strip(m, plane, f, e, axis, origin, l, tol) && strip(m, plane, g, e, axis, origin, l, tol)
end
