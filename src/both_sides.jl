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

"An edge near the studied one: its ends and its direction in the plane."
struct Link
    first::Int
    second::Int
    direction::Vec2
end

"""
Cosine of the angle between `direction` and the edge `n`, seen from its end at the vertex `v`. It is
-1 if the edge does not end there.
"""
@inline ahead(n::Link, v, direction) =
    n.first == v ? dot(n.direction, direction) : n.second == v ? -dot(n.direction, direction) : -1.0

"""
Marks the edges among the first `count` links that continue the line of `e` at its end `v`, where it leaves in the given
direction. Of several equally good ones, all are marked, and the line ends there.
"""
function mark_continuation!(marked, links, count, v, direction, alignment)
    for _ in 1:count                                                # as far as the search has come
        best = 0
        straightest = alignment
        for j in 1:count
            c = ahead(links[j], v, direction)
            !marked[j] && c > straightest && ((best, straightest) = (j, c))
        end
        best == 0 && return
        equal = 0
        for j in 1:count
            if !marked[j] && ahead(links[j], v, direction) > straightest - TIE
                marked[j] = true
                equal += 1
            end
        end
        equal == 1 || return
        n = links[best]
        v, direction = n.first == v ? (n.second, n.direction) : (n.first, -n.direction)
    end
end

"Scratch space for the three fits of one edge. Reused only inside one call to Evidence."
struct Fit
    rows::Vector{Quadratic}
    places::Vector{Float64}
    links::Vector{Link}
    corners::Vector{NTuple{3,Vec2}}
    left_out::Vector{Bool}
    weights::Vector{Float64}
    trust::Vector{Float64}
    equations::Vector{NamedTuple{(:turn,:size),Tuple{Float64,Float64}}}
end
Fit() = Fit(Quadratic[], Float64[], Link[], NTuple{3,Vec2}[], Bool[], Float64[], Float64[], NamedTuple{(:turn,:size),Tuple{Float64,Float64}}[])

"Writes the equations of all edges that the search has found."
function set_up!(fit::Fit, patch::Patch, mesh::Surface)
    n = length(patch.shared)
    for v in (fit.rows, fit.places, fit.links, fit.left_out, fit.weights, fit.equations)
        resize!(v, n)
    end
    scale = patch.scale
    @inbounds for (j, e) in enumerate(patch.shared)
        f, g = mesh.neighbors[e]
        c, d = patch.corners[patch.slot[f]], patch.corners[patch.slot[g]]
        s, o = side_of(mesh, f, e), side_of(mesh, g, e)
        kc = relation(c[s], c[next_side(s)], c[next_side(next_side(s))], scale)
        kd = relation(d[o], d[next_side(o)], d[next_side(next_side(o))], scale)
        row = quadratic_row(kc, c, scale) + quadratic_row(kd, d, scale)
        fit.rows[j] = row
        fit.equations[j] = (turn=mesh.turns[e], size=magnitude(kc)+magnitude(kd))
        middle = (c[s] + c[next_side(s)] + d[o] + d[next_side(o)]) / 4
        fit.places[j] = middle[1]^2 + (2middle[2] / scale)^2
        # The two facets can place their common edge differently, because the wall is not a plane. The mean counts.
        p, q = (c[s] + d[next_side(o)]) / 2, (c[next_side(s)] + d[o]) / 2
        direction = Vec2(q[1] - p[1], (q[2] - p[2]) / scale)
        fit.links[j] = Link(mesh.facets[f][s], mesh.facets[f][next_side(s)], direction / norm(direction))
    end
end

"""
Smooth walls over both sides of `e`, one for each of the `counts`: it is fitted to the turns of so many facets around `e`. The largest count is the
last one.
"""
function views_both!(patch::Patch, fit::Fit, mesh::Surface, e, stops, counts, settings)
    (ka, ta), (kb, tb) = start_both!(patch, mesh, e)
    search = Search(e, stops, false, Inf, true)
    look!(patch, mesh, 1, search)
    look!(patch, mesh, 2, search)
    grow_to!(patch, mesh, search, counts[end])
    set_up!(fit, patch, mesh)
    wanted = quadratic_row(ka, ta, patch.scale) + quadratic_row(kb, tb, patch.scale)
    size = magnitude(ka + kb)
    turn = mesh.turns[e]
    return map(counts) do count
        facets, n = beginning(patch.steps, count)
        n >= 3 || return NO_VIEW
        used = set_weights!(fit, patch, mesh, e, facets, n, settings)
        # the richest wall that the mesh determines
        view = one_view(Val(12), fit, n, used, wanted, size, turn, patch.unit, ta, tb, patch.scale)
        view === nothing && (view = one_view(Val(7), fit, n, used, wanted, size, turn, patch.unit, ta, tb, patch.scale))
        view === nothing && (view = one_view(Val(3), fit, n, used, wanted, size, turn, patch.unit, ta, tb, patch.scale))
        return view === nothing ? NO_VIEW : view
    end
end

"""
Weights of the first `n` equations: nearer ones count more. The unit is the mean square distance of the first `facets` facets. Edges on the
line of `e` have the weight 0. Returns the number of the others.
"""
function set_weights!(fit::Fit, patch::Patch, mesh::Surface, e, facets, n, settings)
    left_out = fit.left_out
    fill!(view(left_out, 1:n), false)
    mark_continuation!(left_out, fit.links, n, mesh.edges[e][1], Vec2(0, -1), settings.alignment)
    mark_continuation!(left_out, fit.links, n, mesh.edges[e][2], Vec2(0, 1), settings.alignment)
    scale = patch.scale
    copyto!(resize!(fit.corners, facets), 1, patch.corners, 1, facets)
    spread = sum(c -> sum(abs2, center(c, scale / 2)), fit.corners) / facets
    used = 0
    @inbounds for j in 1:n
        fit.weights[j] = left_out[j] ? 0.0 : 1 / (1 + fit.places[j] / spread)^2
        used += fit.weights[j] > 0
    end
    return used
end

"The view with `K` unknowns, or nothing if the edges nearby do not determine them."
function one_view(::Val{K}, fit::Fit, n, used, wanted, size, turn, unit, ta, tb, scale) where {K}
    used >= 2K || return nothing
    wall = fit_wall(Val(K), n, fit.rows, fit.weights, fit.equations, wanted, turn, fit.trust)
    wall === nothing && return nothing
    wall.gain <= 4size || K == 3 || return nothing
    distances = map(t -> unit * distance_from_wall(wall.x, t, scale), (ta, tb))
    level = @inbounds maximum(j -> abs(fit.equations[j].turn) / fit.equations[j].size, 1:n)
    return WallView(wall.excess, wall.scatter, wall.scatter_of_all, distances, abs(wall.x[1]) / unit, level * size, used, wall.cubes)
end

"Least squares that set outliers aside: least absolute deviations by repeated weighting."
function fit_wall(::Val{K}, n, rows, weights, neighbors, wanted_row, turn, buffer=Float64[]) where {K}
    first_K = SOneTo(K)
    wanted = wanted_row[first_K]
    size(j) = neighbors[j].size
    trust = fill!(resize!(buffer,n),1.0)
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
    # At a fold between two planes the central turn is real. Dividing
    # it by roundoff in the other turns gives a spurious wall bend and
    # distance. Use the angular floor of the flatness test.
    return 1 + (abs(view.excess) + settings.misfits * view.scatter) / max(view.level, TIE)
end

"""
Curvature of the smooth wall across the edge, the largest one that a view shows. An edge without a
view counts as sharp.
"""
function largest_curvature(views, settings)
    all(v -> v.used == 0, views) && return Inf
    return maximum(v -> v.used > 0 ? misfit_factor(v, settings) * v.curvature : 0.0, views)
end
