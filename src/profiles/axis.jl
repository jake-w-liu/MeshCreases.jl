struct Cap
    axis::V
    center::V
    face::Int
    cycle::Vector{Int}
end

function simplecycle(edges)
    length(edges) >= 6 || return Int[]
    adj = Dict{Int,Vector{Int}}()
    for (i, j) in edges
        push!(get!(adj, i, Int[]), j)
        push!(get!(adj, j, Int[]), i)
    end
    all(z -> length(z) == 2, values(adj)) || return Int[]
    i = first(keys(adj))
    r = [i]
    k = 0
    for _ in 1:length(edges)
        a, b = adj[i]
        p = (a == k ? b : a)
        p == first(r) && break
        push!(r, p)
        k, i = i, p
    end
    return length(r) == length(edges) ? r : Int[]
end
project(x, t) = x-dot(t, x)*t
function caps(E, pl, tol)
    m = E.mesh
    X = m.points
    samples = MC.used_points(E)
    any(x -> x[2] < 0, m.neighbors) && return Cap[]
    if any(x -> x[2] == 0, m.neighbors)
        # For a mesh open at both ends, the boundary curves supply
        # the two supporting planes. Reject incomplete or split rims.
        adj = Dict{Int,Vector{Int}}()
        for (e, (i, j)) in enumerate(m.edges)
            m.neighbors[e][2] == 0 || continue
            push!(get!(adj, i, Int[]), j)
            push!(get!(adj, j, Int[]), i)
        end
        all(q -> length(q) == 2, values(adj)) || return Cap[]
        rims = Cap[]
        while !isempty(adj)
            i = first(keys(adj))
            k = 0
            R = Int[]
            while haskey(adj, i)
                push!(R, i)
                j, l = pop!(adj, i)
                i, k = (k == j ? l : j), i
            end
            length(R) >= 6 && i == first(R) || return Cap[]
            c = sum(i -> X[i], R)/length(R)
            A = sum(cross(X[i]-c, X[j]-c) for (i, j) in zip(R, circshift(R, -1)))
            norm(A) > tol^2 || return Cap[]
            t = normalize(A)
            all(i -> abs(dot(t, X[i]-c)) < tol, R) || return Cap[]
            lo, hi = extrema(x -> dot(t, x-c), samples)
            lo >= -tol || hi <= tol || return Cap[]
            push!(rims, Cap(lo >= -tol ? t : -t, c, 0, R))
        end
        return length(rims) == 2 ? rims : Cap[]
    end
    boundary = [NTuple{2,Int}[] for _ in pl.vertices]
    for (e, (f, g)) in enumerate(m.neighbors)
        k, h = pl.byface[f], pl.byface[g]
        h == k && continue
        push!(boundary[k], m.edges[e])
        push!(boundary[h], m.edges[e])
    end
    res = Cap[]
    for k in eachindex(boundary)
        ring = simplecycle(boundary[k])
        isempty(ring) && continue
        # Every point of the body must be on the same side of the plane.
        C = sum(i -> X[i], ring)/length(ring)
        A = sum(cross(X[i]-C, X[j]-C) for (i, j) in zip(ring, circshift(ring, -1)))
        norm(A) > tol^2 || continue
        t = normalize(A)
        all(i -> abs(dot(t, X[i]-C)) < tol, pl.vertices[k]) || continue
        lo, hi = extrema(x -> dot(t, x-C), samples)
        lo >= -tol || hi <= tol || continue
        push!(res, Cap(lo >= -tol ? t : -t, C, k, ring))
    end
    return res
end

# Circle through a rim in its own plane. Every sample must agree.
function circle(X, cap, tol)
    a, t = cap.center, cap.axis
    q = X[cap.cycle[1]]-a
    norm(q) > tol || return nothing
    u = normalize(q)
    v = cross(t, u)
    P = [XY(dot(X[i]-a, u), dot(X[i]-a, v)) for i in cap.cycle]
    R = maximum(norm, P)
    all(x -> norm(x) > tol, P) || return nothing
    A = reduce(vcat, ([p[1]/R p[2]/R 1.0] for p in P))
    svdvals(A)[3] > 1e-4sqrt(length(P)) || return nothing
    d = A\[dot(p, p)/R^2 for p in P]
    c = a+R/2*(d[1]*u+d[2]*v)
    r = sum(i -> norm(X[i]-c), cap.cycle)/length(P)
    all(i -> abs(norm(X[i]-c)-r) <= tol, cap.cycle) || return nothing
    return c, r
end

function cap_pairs(E, pl, tol)
    C = caps(E, pl, tol)
    P = Tuple{Cap,Cap}[]
    for i in eachindex(C), j in 1:(i-1)
        a, b = C[i], C[j]
        norm(a.axis+b.axis) < 8tol/E.size || continue
        dot(a.axis, b.center-a.center) > 100tol || continue
        push!(P, (a, b))
    end
    return P
end

# Start with the least degree supported by a full axial band.
# t=0 and t=1 denote the rings. The gradient must be regular at both.
function band(z, r, I, lo, hi, tol)
    h = hi-lo
    h > 100tol || return nothing
    s = (z[I] .- lo) ./ h
    y = r[I]
    unit = maximum(y)
    # Number of *distinct* heights, merging repeated points on each ring.
    w = sort(s)
    nd = 1
    a = w[1]
    for u in w
        if u > a+tol/h
            nd += 1
            a = u
        end
    end
    nd >= 3 || return nothing
    L = hcat(ones(length(I)), s)
    for variant in 1:3
        A = variant == 1 ? L : hcat(L, s .^ 2)
        size(A, 2) < nd || continue
        σ = svdvals(A)
        σ[end] > sqrt(tol/h)*σ[1] || continue
        square = variant == 3
        target = square ? y .^ 2 : y
        β = A\target
        # A sampled positive radius can vanish or change sign
        # between rings. Test the fitted polynomial over the band.
        floor = square ? tol^2 : tol
        min(β[1],sum(β)) > floor || continue
        if variant != 1 && β[3] > 0
            x = clamp(-β[2]/(2β[3]),0.,1.)
            β[1]+x*(β[2]+x*β[3]) > floor || continue
        end
        test = A*β
        if square
            minimum(test) > tol^2 || continue
            test = sqrt.(test)
        end
        maximum(abs.(test .- y)) <= tol || continue
        v0 = β[2]/h
        v1 = (β[2]+(variant == 1 ? 0.0 : 2β[3]))/h
        if square
            v0 /= 2sqrt(β[1])
            v1 /= 2sqrt(sum(β))
        end
        return (; left = atan(v0), right = atan(v1), variant, nd)
    end
    return nothing
end

function radial_samples(E, pl, A, B, tol)
    m = E.mesh
    X = m.points
    C = circle(X, A, tol)
    D = circle(X, B, tol)
    C === nothing && return nothing
    D === nothing && return nothing
    center = C[1]
    t = A.axis
    norm(project(D[1]-center, t)) <= tol || return nothing
    z = [dot(t, x-center) for x in X]
    r = [norm(project(x-center, t)) for x in X]
    side = falses(length(X))
    for (f, v) in enumerate(m.facets)
        pl.byface[f] in (A.face, B.face) && continue
        for i in v

            side[i] = true
        end
    end
    I = sort(findall(side), by = i -> z[i])
    minimum(r[I]) > 10tol || return nothing
    # Look for closed parallel cycles among vertices with equal axial
    # coordinates. Every such cycle must have a constant radius.
    rings = Vector{Int}[]
    levels = Float64[]
    id = zeros(Int, length(X))
    i = 1
    while i <= length(I)
        j = i
        while j < length(I) && z[I[j+1]]-z[I[i]] < 2tol
            j += 1
        end
        if j-i+1 >= 6
            R = I[i:j]
            maximum(r[R])-minimum(r[R]) <= 2tol || return nothing
            push!(rings, R)
            push!(levels, sum(z[R])/length(R))
            id[R] .= length(rings)
        end
        i = j+1
    end
    length(rings) >= 2 && Set(first(rings)) == Set(A.cycle) && Set(last(rings)) == Set(B.cycle) || return nothing
    layer = [NTuple{2,Int}[] for _ in levels]
    for (e, (a, b)) in enumerate(m.edges)
        side[a] && side[b] || continue
        f, g = m.neighbors[e]
        g > 0 && pl.byface[f] == pl.byface[g] && pl.byface[f] in (A.face, B.face) && continue
        if id[a] == id[b] > 0
            push!(layer[id[a]], (a, b))
        else
            lower, upper = minmax(z[a], z[b])
            searchsortedlast(levels, lower+2tol) == searchsortedlast(levels, upper-2tol) || return nothing
        end
    end
    all(k -> length(simplecycle(layer[k])) == length(rings[k]), eachindex(levels)) || return nothing
    return (; levels, rings, id, layer, side, I, z, r)
end

function revolving(E, pl, A, B, tol)
    data = radial_samples(E, pl, A, B, tol)
    isnothing(data) && return nothing
    m = E.mesh
    (; levels, rings, id, layer, side, I, z, r) = data
    N = length(levels)
    # Rings without intermediate samples do not support a separate
    # derivative on each side. Fit the whole profile, or join adjacent
    # exact linear segments. A single interval never determines a jump.
    if all(i -> id[i] > 0, I)
        whole = band(z, r, I, first(levels), last(levels), tol)
        if isnothing(whole)
            means = [sum(r[ids])/length(ids) for ids in rings]
            rise = diff(means) ./ diff(levels)
            knots = [
                1
                [
                    j for j in 2:(N-1) if
                    abs(rise[j-1]-rise[j]) > 8tol/min(levels[j]-levels[j-1], levels[j+1]-levels[j])
                ]
                N
            ]
            minimum(diff(knots)) >= 2 || return nothing
        else
            knots = [1, N]
        end
    else
        knots = collect(1:N)
    end
    slopes = Float64[]
    varieties = Int[]
    for (k, l) in zip(knots, knots[2:end])
        J = [i for i in I if levels[k]-2tol <= z[i] <= levels[l]+2tol]
        fit = band(z, r, J, levels[k], levels[l], tol)
        isnothing(fit) && return nothing
        push!(varieties, fit.variant)
        push!(slopes, fit.left, fit.right)
    end
    turns = zeros(N)
    turns[knots] = [pi/2-slopes[1]; [slopes[2k-2]-slopes[2k-1] for k in 2:(length(knots)-1)]; pi/2+slopes[end]]
    β = fill(NaN, length(m.edges))
    for (e, (a, b)) in enumerate(m.edges)
        if id[a] == id[b] > 0 && (a, b) in layer[id[a]]
            β[e] = abs(turns[id[a]])
        elseif side[a] && side[b]
            β[e] = 0.0
        end
    end
    radius = all(==(1), varieties) ? minimum(r[I]) : 0.0
    return (; β, turns, varieties, radius)
end
