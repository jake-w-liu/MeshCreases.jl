# The first row: the nearest edges straight behind an edge. They bound the bend of the wall on this
# side. The search never crosses the edge, a border or a crease.

"What the first row behind one side of an edge shows. The turns are turns at this edge."
struct FirstRow
    mean::Float64           # turn if the curvature is that of the first row
    bound::Float64          # largest turn that the first row permits
    depth::Float64          # distance of the first row
    closed::Bool            # a crease or a border lies right behind the first facets
    behind::Float64         # largest turn of a crease right behind this row, as far as it acts across the edge
    near::Float64           # turn if only the facet at the edge is curved
    main::Int               # the edge of the row that counts most for this, or zero
    far::Int                # the side of this edge (1 or 2) that looks away
end
const CLOSED = FirstRow(0.0, Inf, 0.0, true, Inf, 0.0, 0, 0)
const NO_ROW = FirstRow(0.0, Inf, 0.0, false, Inf, 0.0, 0, 0)

"""
Do the facets reach behind the first facet, straight behind the middle of `e`? Edges in front of
this point do not show the curvature across `e`. On a ring of facets between two parallel circles,
for example, all of them may be flat, whether the wall between the circles is flat or not. The
corners of a row need not lie on a line, hence the 5%.
"""
function reaches_behind(patch::Patch)
    x = Vec2(-1.05, 0)
    return any(patch.corners) do c
        all(1:3) do s
            a = c[s]
            b = c[next_side(s)] - a
            b[1] * (x[2] - a[2]) - b[2] * (x[1] - a[1]) >= -1e-9
        end
    end
end

"Is the bound `x` clearly lower than `y`?"
@inline is_lower(x, y) = x < (1 - TIE) * y - TIE

"""
The first row on the side of facet `f`: the nearest facets straight behind `e` that show the
curvature across `e`. Two readings are kept. In one, the wall is curved in the facets next to `e`
alone, in the other it is curved everywhere alike. The bound takes the largest curvature that a
neighbor of the first row shows, because the terms of a single turn can cancel.
"""
function first_row!(patch::Patch, mesh::Surface, e, f, stops, settings)
    half_width = start_side!(patch, mesh, e, f)
    search = Search(e, stops, true, half_width, false)
    look!(patch, mesh, 1, search)
    wanted = constant_part(patch.wanted)
    size = norm(wanted)
    near_G = zero(SMatrix{3,3,Float64,9})
    even_G = zero(SMatrix{3,3,Float64,9})
    even_g = zero(SVector{3,Float64})
    used = 0
    result = NO_ROW
    behind = false
    while length(patch.facets) < settings.first_row_limit
        cost = grow!(patch, mesh, search)
        cost == Inf && (behind ? break : return CLOSED)
        while grow!(patch, mesh, search, cost + TIE) < Inf
        end
        behind || (behind = reaches_behind(patch)) || continue
        while used < length(patch.neighbors)
            used += 1
            n = patch.neighbors[used]
            a = n.near_part / n.size
            near_G += a * a'
            a = constant_part(n.row) / n.size
            even_G += a * a'
            even_g += (n.turn / n.size) * a
        end
        (tr(near_G) > 0 && tr(even_G) > 0) || continue
        near_z = solve(near_G, wanted)
        even_z = solve(even_G, wanted)
        missing_part = max(norm(wanted - near_G * near_z), norm(wanted - even_G * even_z))
        missing_part <= settings.missing_part * size || continue

        near_gain = even_gain = near_largest = even_largest = 0.0
        mean = misfit = terms = 0.0
        depth = 1.0
        curvature = solve(even_G, even_g)
        for n in patch.neighbors
            s = magnitude(n.near_part)
            near_c = abs(dot(near_z, n.near_part)) / n.size^2
            even_c = dot(even_z, constant_part(n.row)) / n.size^2
            mean += even_c * n.turn
            misfit = max(misfit, abs(n.turn - dot(constant_part(n.row), curvature)) / n.size)
            terms += abs(even_c * n.turn)
            near_gain += near_c * s
            even_gain += abs(even_c) * n.size
            near_largest = max(near_largest, abs(n.turn) / s)
            even_largest = max(even_largest, abs(n.turn) / n.size)
            near_c * s > 0.05patch.size && (depth = max(depth, n.depth))
        end
        shown = max(near_gain * near_largest, even_gain * even_largest)
        # If four or more turns agree with a constant curvature, no turn is small only because its
        # terms cancel. Then the turns themselves bound the result. The largest misfit shows how
        # much the curvature of a single facet can differ. It is taken twice.
        length(patch.neighbors) >= 4 && (shown = min(shown, terms + 2even_gain * misfit))
        # The part of the turn at e that the first row does not show is bounded with the largest
        # curvature at any edge of these facets. This is needed only if this stage can be better than the last ones.
        missing_part > 1e-6size && is_lower(2shown, result.bound) && (shown += missing_part * largest_curvature(patch, mesh, e))
        # All curvature of the first row may lie in the facet at e and fall linearly to zero across
        # it. The wall then turns at e by at most twice what the first row shows. Every stage of the
        # search gives a bound, and the smallest one counts.
        if is_lower(2shown, result.bound)
            # What lies behind the row, and its main edge, belong to the first complete row.
            behind_row, near, main, far = isfinite(result.bound) ? (result.behind, result.near, result.main, result.far) :
                                          (crease_behind(patch, mesh, e, stops), main_edge(patch, mesh, wanted[1])...)
            result = FirstRow(mean, 2shown, depth * patch.unit, false, behind_row, near, main, far)
        end
        max(near_gain, even_gain) <= settings.first_row_gain * patch.size && break
    end
    return result
end

"""
The edge of the first row that shows most of a bend across the studied edge. If only the cell between the two edges is bent,
it causes nearly the same turn at both of them. Returns the turn at the studied edge, whose coefficient is `wanted`, the edge of
the row, and its side that looks away.
"""
function main_edge(patch::Patch, mesh::Surface, wanted)
    near, main, share = 0.0, 0, TIE
    for n in patch.neighbors
        across = n.near_part[1]
        across * abs(n.turn) > share * n.size || continue
        share = across * abs(n.turn) / n.size + TIE
        near, main = n.turn * wanted / across, n.edge
    end
    main == 0 && return 0.0, 0, 0
    f, g = mesh.neighbors[main]
    x(t) = center(patch.corners[patch.slot[t]], patch.scale)[1]
    return near, main, x(f) < x(g) ? 1 : 2
end

"""
Largest turn of a crease behind the first facet on the facets of the patch, as far as it acts across `e`. A
crease at an angle to `e` turns the wall about its own direction.
"""
function crease_behind(patch::Patch, mesh::Surface, e, stops)
    largest = 0.0
    for (i, f) in enumerate(patch.facets), s in 1:3
        j = mesh.facet_edges[f][s]
        j != e && is_inner(mesh, j) && stops[j] || continue
        a, b = patch.corners[i][s], patch.corners[i][next_side(s)]
        (a[1] + b[1]) / 2 < -1.05 || continue
        d = b - a
        largest = max(largest, abs(mesh.turns[j] * d[2]) / norm(d))
    end
    return largest
end

"Largest curvature that a single edge of the facets shows."
function largest_curvature(patch::Patch, mesh::Surface, e)
    largest = 0.0
    for (i, f) in enumerate(patch.facets), s in 1:3
        j = mesh.facet_edges[f][s]
        j != e && is_inner(mesh, j) || continue
        c = patch.corners[i]
        k = relation(c[s], c[next_side(s)], c[next_side(next_side(s))], patch.scale)
        largest = max(largest, abs(mesh.turns[j]) / magnitude(k))
    end
    return largest
end
