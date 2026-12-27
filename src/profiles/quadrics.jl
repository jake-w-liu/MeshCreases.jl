function incident(m)
    ids = [Int[] for _ in m.points]
    for (e, p) in enumerate(m.edges), v in p
        push!(ids[v], e)
    end
    return ids
end

const Point = SVector{3,Float64}
const Matrix4 = SMatrix{4,4,Float64,16}

struct Quadric
    H::Matrix4
    origin::Point
    unit::Float64
    tol::Float64
end

# Isometric coordinates for a symmetric homogeneous quadratic form.
# A rotated point cloud induces an orthogonal change of columns.
function quadric(points, ids, noise)
    n = length(ids)
    n >= 12 || return nothing
    origin = sum(i -> points[i], ids)/n
    unit = maximum(i -> norm(points[i]-origin), ids)
    unit > 0 || return nothing
    A = Matrix{Float64}(undef, n, 10)
    rt = sqrt(2.0)
    for (j, i) in enumerate(ids)
        x, y, z = (points[i]-origin)/unit
        A[j, 1] = x*x
        A[j, 2] = y*y
        A[j, 3] = z*z
        A[j, 4] = rt*x*y
        A[j, 5] = rt*x*z
        A[j, 6] = rt*y*z
        A[j, 7] = rt*x
        A[j, 8] = rt*y
        A[j, 9] = rt*z
        A[j, 10] = 1
    end
    # Reject underdetermined supports. A smooth quadric requires a
    # well-separated single zero singular value and a regular gradient.
    tol = max(1e-10, 4noise/unit)
    F = svd!(A; full = false)
    s = F.S
    s[10] <= tol*s[1] && s[9] > max(1e-9, 100tol)*s[1] || return nothing
    a, b, c, d, e, f, g, h, k, l = F.Vt[10, :]
    H = @SMatrix [a d/rt e/rt g/rt; d/rt b f/rt h/rt; e/rt f/rt c k/rt; g/rt h/rt k/rt l]
    sh = svdvals(H)
    # An equation that is a product of two plane equations has rank <=2.
    sh[3] > max(1e-7, 100tol)*sh[1] || return nothing
    q = Quadric(H, origin, unit, tol)
    for i in ids
        fits(q, points[i]) || return nothing
    end
    return q
end

xyzw(q, x) = SVector(((x-q.origin)/q.unit)..., 1.0)
gradient(q, x) = Point((q.H*xyzw(q, x))[SVector(1, 2, 3)])
function fits(q, x)
    p = xyzw(q, x)
    a = q.H*p
    g = norm(a[SVector(1, 2, 3)])
    return g > sqrt(q.tol) && abs(dot(p, a)) <= 2q.tol*g
end

# Unit normals pointing out of a triangle agree with this orientation
# of the fitted wall. The actual gradient is evaluated at the sampled
# endpoints, never at an interpolated chord midpoint.
function estimate(q, x, n)
    g = gradient(q, x)
    a = dot(g, n)
    abs(a) > norm(g)*0.05 || return zero(Point)
    return sign(a)*normalize(g)
end

# Sum the squared deviations about the mean normal at each corner.
# Twice this sum bounds the squared distance between any two votes
# and equals it for a pair. This conservative test can reject several
# mildly inconsistent fits. Consecutive votes alone can miss a conflict.
function vote!(N, spread, conflict, m, n, q, f, count)
    for s in 1:3
        z = estimate(q, m.points[m.facets[f][s]], n[f])
        if iszero(z)
            conflict[f] = true
            continue
        end
        delta = z-N[s,f]
        N[s,f] += delta/count
        if count>1
            spread[s,f] += dot(delta,z-N[s,f])
            2spread[s,f] > (1e-5 - 64eps())^2 && (conflict[f] = true)
        end
    end
end

function neighborhood!(ids, seen, inc, m, start, mark)
    empty!(ids)
    push!(ids, start)
    seen[start] = mark
    first = 1
    for ring in 1:3
        last = length(ids)
        for i in first:last
            v = ids[i]
            for e in inc[v]
                a, b = m.edges[e]
                u = a+b-v
                seen[u] == mark && continue
                seen[u] = mark
                push!(ids, u)
            end
        end
        first = last+1
        ring >= 2 && length(ids) >= 12 && break
    end
    return ids
end

function quadric_jumps(E)
    m = E.mesh
    n = length(m.edges)
    nf = length(m.facets)
    inc = incident(m)
    normals = [normalize(MC.area_vector(m.points, f)) for f in m.facets]
    N = fill(zero(Point), 3, nf)
    spread = zeros(3, nf)
    conflict = falses(nf)
    smooth = falses(n)
    seeds = zeros(Int, nf)
    ids = Int[]
    faces = Int[]
    seen = zeros(Int, length(m.points))
    reached = zeros(Int, nf)
    error = E.resolution
    fit_normals = Point[]
    for v in eachindex(m.points)
        any(e -> MC.is_inner(m, e)&&!E.flat[e], inc[v]) || continue
        neighborhood!(ids, seen, inc, m, v, v)
        q = quadric(m.points, ids, error)
        q === nothing && continue
        # Extend one facet ring at a time, only through sampled points
        # that satisfy the same equation. Stop after two additional rings.
        empty!(faces)
        for i in ids, e in inc[i], f in m.neighbors[e]
            f > 0 && reached[f] != v && all(k -> seen[k] == v, m.facets[f]) || continue
            reached[f] = v
            push!(faces, f)
        end
        first = 1
        for pass in 1:2
            last = length(faces)
            for i in first:last
                f = faces[i]
                for e in m.facet_edges[f]
                    g = MC.other_facet(m, e, f)
                    g > 0 && reached[g] != v || continue
                    all(k -> fits(q, m.points[k]), m.facets[g]) || continue
                    reached[g] = v
                    push!(faces, g)
                end
            end
            first = last+1
        end
        # Five distinct generator lines always fit a conic. Require
        # additional independent directions and a regular orientation.
        empty!(fit_normals)
        for f in faces
            for k in m.facets[f]
                g = normalize(gradient(q, m.points[k]))
                if all(u -> norm(u-g) > max(1e-5, 10q.tol), fit_normals)
                    push!(fit_normals, g)
                end
                length(fit_normals) >= 6 && break
            end
            length(fit_normals) >= 6 && break
        end
        length(fit_normals) >= 6 || continue
        for f in faces
            seeds[f] += 1
            vote!(N, spread, conflict, m, normals, q, f, seeds[f])
            for e in m.facet_edges[f]
                g = MC.other_facet(m, e, f)
                g > 0 && reached[g] == v || continue
                good = true
                for a in m.edges[e]
                    # At a cut through a cylinder, the surface normal
                    # can be perpendicular to the cap normal. A rounding
                    # error in the sign gives no support for a smooth join.
                    u = estimate(q, m.points[a], normals[f])
                    other = estimate(q, m.points[a], normals[g])
                    good &= dot(u, other) > 0
                end
                good && (smooth[e] = true)
            end
        end
    end
    # A jump needs independent, regular fits on both sides. A patch
    # that merely looks planar may be one strip on a curved surface.
    angle = fill(NaN, n)
    nside(f, s) = N[findfirst(==(s), m.facets[f]), f]
    for e in eachindex(m.edges)
        f, g = m.neighbors[e]
        g > 0 && !E.flat[e] && !smooth[e] || continue
        seeds[f] > 0 && seeds[g] > 0 && !conflict[f] && !conflict[g] || continue
        a, b = m.edges[e]
        n1, n2 = nside(f, a), nside(g, a)
        n3, n4 = nside(f, b), nside(g, b)
        any(iszero, (n1, n2, n3, n4)) && continue
        angle[e] = min(atan(norm(cross(n1, n2)), dot(n1, n2)), atan(norm(cross(n3, n4)), dot(n3, n4)))
    end
    return (; smooth, angle)
end
