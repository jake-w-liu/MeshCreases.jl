# One smooth wall over both sides of an edge. The edge itself and the edges that continue it are
# left out, because they would share its crease. What the turn of the edge has beyond this wall is
# its excess.

"One smooth wall over both sides of an edge `e`, fitted to the turns of the nearest facets."
struct WallView
    excess::Float64                 # turn of e beyond that of the wall
    scatter::Float64                # misfit of the neighbors, weighted by their influence at e
    scatter_of_all::Float64         # the same with the influence that they had before outliers were set aside
    distances::NTuple{2,Float64}    # largest distance between this wall and each of the two facets
    curvature::Float64              # of this wall across e
    level::Float64                  # turn that the most curved neighbor would cause at e
    used::Int                       # number of neighbors
    cubes::Float64                  # third powers of their turns, weighted by their influence at e
end
const NO_VIEW = WallView(Inf, Inf, Inf, (Inf, Inf), 0.0, 0.0, 0, 0.0)

"""
Marks the edges that continue the line of `e` at its end `v`, where it leaves in the given
direction. Of several equally good ones, all are marked, and the line ends there.
"""
function mark_continuation!(marked, neighbors, v, direction, alignment)
    for _ in neighbors                                              # as far as the search has come
        best = 0
        straightest = alignment
        for (j, n) in enumerate(neighbors)
            c = ahead(n, v, direction)
            !marked[j] && c > straightest && ((best, straightest) = (j, c))
        end
        best == 0 && return
        equal = 0
        for (j, n) in enumerate(neighbors)
            if !marked[j] && ahead(n, v, direction) > straightest - TIE
                marked[j] = true
                equal += 1
            end
        end
        equal == 1 || return
        n = neighbors[best]
        v, direction = n.first == v ? (n.second, n.direction) : (n.first, -n.direction)
    end
end

"One smooth wall over both sides of `e`, from the nearest `count` facets."
function view_both!(patch::Patch, mesh::Surface, e, stops, count, settings)
    (ka, ta), (kb, tb) = start_both!(patch, mesh, e)
    search = Search(e, stops, false, Inf, true)
    look!(patch, mesh, 1, search)
    look!(patch, mesh, 2, search)
    grow_to!(patch, mesh, search, count)
    neighbors = patch.neighbors
    scale = patch.scale
    n = length(neighbors)
    n >= 3 || return NO_VIEW
    left_out = falses(n)
    mark_continuation!(left_out, neighbors, mesh.edges[e][1], Vec2(0, -1), settings.alignment)
    mark_continuation!(left_out, neighbors, mesh.edges[e][2], Vec2(0, 1), settings.alignment)

    rows = Vector{Quadratic}(undef, n)
    weights = zeros(n)
    level = 0.0
    # Nearer neighbors count more. The unit is the mean square distance of the facets.
    spread = sum(c -> sum(abs2, center(c, scale / 2)), patch.corners) / length(patch.corners)
    for (i, a) in enumerate(neighbors)
        f, g = mesh.neighbors[a.edge]
        c, d = patch.corners[patch.slot[f]], patch.corners[patch.slot[g]]
        s, o = side_of(mesh, f, a.edge), side_of(mesh, g, a.edge)
        kc = relation(c[s], c[next_side(s)], c[next_side(next_side(s))], scale)
        kd = relation(d[o], d[next_side(o)], d[next_side(next_side(o))], scale)
        rows[i] = quadratic_row(kc, c, scale) + quadratic_row(kd, d, scale)
        middle = (c[s] + c[next_side(s)] + d[o] + d[next_side(o)]) / 4
        weights[i] = left_out[i] ? 0.0 : 1 / (1 + (middle[1]^2 + (2middle[2] / scale)^2) / spread)^2
        level = max(level, abs(a.turn) / a.size)
    end
    wanted = quadratic_row(ka, ta, scale) + quadratic_row(kb, tb, scale)
    size = magnitude(ka + kb)
    used = Base.count(>(0), weights)
    for unknowns in (12, 7, 3)                                      # the richest wall that the mesh determines
        used >= 2unknowns || continue
        fit = fit_wall(Val(unknowns), rows, weights, neighbors, wanted, mesh.turns[e])
        fit === nothing && continue
        fit.gain <= 4size || unknowns == 3 || continue
        distances = map(t -> patch.unit * distance_from_wall(fit.x, t, scale), (ta, tb))
        curvature = abs(fit.x[1]) / patch.unit
        return WallView(fit.excess, fit.scatter, fit.scatter_of_all, distances, curvature, level * size, used, fit.cubes)
    end
    return NO_VIEW
end

"Least squares that set outliers aside: least absolute deviations by repeated weighting."
function fit_wall(::Val{K}, rows, weights, neighbors, wanted_row, turn) where {K}
    n = length(rows)
    first_K = SOneTo(K)
    wanted = wanted_row[first_K]
    size(j) = neighbors[j].size
    trust = ones(n)
    largest = maximum(j -> weights[j] > 0 ? abs(neighbors[j].turn) / size(j) : 0.0, 1:n)
    function normal_equations()
        G = zero(SMatrix{K,K,Float64,K * K})
        g = zero(SVector{K,Float64})
        for j in 1:n
            weights[j] > 0 || continue
            a = rows[j][first_K]
            u = weights[j] * trust[j] / size(j)^2
            G += u * (a * a')
            g += (u * neighbors[j].turn) * a
        end
        return G, g
    end
    x = zero(SVector{K,Float64})
    first_z = z = wanted
    for sweep in 0:4
        G, g = normal_equations()
        C = factor(G)
        issuccess(C) || return nothing
        z = C \ wanted
        sweep == 0 && (first_z = z)
        # Otherwise the neighbors do not determine the turn at e.
        norm(wanted - G * z) <= 1e-3 * norm(wanted) || return nothing
        x = C \ g
        sweep == 4 && break
        for j in 1:n
            weights[j] > 0 || continue
            miss = abs(neighbors[j].turn - dot(rows[j][first_K], x)) / size(j)
            trust[j] = 1 / max(miss, 1e-3largest + 1e-14)
        end
    end
    scatter = scatter_of_all = gain = cubes = 0.0
    for j in 1:n
        weights[j] > 0 || continue
        a = rows[j][first_K]
        u = weights[j] / size(j)^2
        influence = abs(u * trust[j] * dot(z, a))
        miss = abs(neighbors[j].turn - dot(a, x))
        scatter += influence * miss
        cubes += influence * abs(neighbors[j].turn)^3
        scatter_of_all += abs(u * dot(first_z, a)) * miss
        gain += influence * size(j)
    end
    return (; x, excess=turn - dot(wanted, x), scatter, scatter_of_all, gain, cubes)
end

"""
Excess of one view and its error. If a part of the neighbors was set aside, they could be the other
wall of a joint. The agreement of the rest must then be much closer than the misfit of all, or this
misfit counts.
"""
@inline function excess_and_error(view::WallView, settings)
    error = settings.misfits * view.scatter
    if view.scatter_of_all > 3view.scatter && abs(view.excess) + error > settings.accident * view.scatter_of_all
        error = settings.misfits * view.scatter_of_all
    end
    return view.excess, error
end

"The view with the smallest misfit, the largest neighborhood of equal ones."
function clearest(views)
    least = minimum(v -> v.scatter, views)
    return views[findlast(v -> v.scatter <= least + TIE, views)]
end

"""
Factor for the curvature that a view shows, because it may be too small: one plus the misfit of the
view relative to the turns nearby. A flat wall has no curvature.
"""
function misfit_factor(view::WallView, settings)
    view.level > 0 || return 0.0
    return 1 + (abs(view.excess) + settings.misfits * view.scatter) / view.level
end

"""
Curvature of the smooth wall across the edge, the largest one that a view shows. An edge without a
view counts as sharp.
"""
function largest_curvature(views, settings)
    all(v -> v.used == 0, views) && return Inf
    return maximum(v -> v.used > 0 ? misfit_factor(v, settings) * v.curvature : 0.0, views)
end
