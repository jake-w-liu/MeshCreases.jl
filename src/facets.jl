"""
    facet_edges(points, triangles) -> FacetEdges

Classify the actual triangular panels. Equal coordinates (including signed
zeros) in the Float64 input are identified. No distances are rounded to
decide whether two panels are coplanar. A narrow fold is still a fold.

`kind` is `:boundary` for a single face, `:crease` for two noncoplanar
faces, `:seam` for coplanar faces on opposite sides and `:overlap` for
coplanar faces on the same side. More than two faces give `:junction`.
A zero-area face makes its incident sides `:degenerate`. A zero-length
side has number 0 in `sides`. The other entries index `edges`, pairs of
input indices. `vertex` maps each used vertex to its representative.
`turn` estimates the unsigned panel turn in radians for a regular pair,
zero on a seam and NaN where no regular pair exists. When a nonzero
turn rounds to zero the exact classification still reports a crease.

This is local incidence, using whole sides. A vertex on the interior of
a longer side does not split it. A triangle on a sampled curved wall
can share a crease of the panels with no crease on the underlying wall.
Use [`analyze_edges`](@ref) for physical estimates and ray choices.
"""
facet_edges(points, triangles) = panel_incidence(check_mesh(points, triangles)...)

struct FacetEdges
    edges::Vector{NTuple{2,Int}}
    kind::Vector{Symbol}
    turn::Vector{Float64}
    sides::Vector{NTuple{3,Int}}
    vertex::Vector{Int}
end

# Each stored number is an integer times a power of two. Express three or
# four points in a single such unit *before* subtracting. This path covers
# subnormals, very small determinants and subtraction overflow.
integer_frame(points...) = integer_coordinates(points)
function integer_coordinates(points)
    shift = minimum(exponent(abs(c)) for p in points for c in p if !iszero(c))
    function lift(c)
        iszero(c) && return BigInt(0)
        f, e = frexp(c)
        return BigInt(Int64(ldexp(f, 53))) << (e - shift - 1)
    end
    return map(p -> map(lift, p), points)
end

# The fast tests use a conservative absolute error after scaling the
# largest component of a displacement to one. Each component then has
# error below 4 eps, each minor below 24 eps, and the triple product
# below 128 eps. The guards also keep subnormal inputs off the fast path.
function has_span(a, b, c)
    (a == b || b == c || a == c) && return false
    u, v = b-a, c-a
    scale = max(maximum(abs, u), maximum(abs, v))
    if floatmin(Float64) <= scale < Inf
        maximum(abs, cross(u/scale, v/scale)) > 64eps() && return true
    end
    p, q, r = integer_frame(a, b, c)
    return !iszero(cross(q-p, r-p))
end

# Test the altitude against the face's own span before any grouping.
# A face below resolution in isolation cannot set the scale of its
# neighbors. Exact incidence above is independent of this estimate.
function resolves_height(a, b, c, limit)
    u, v, w = b-a, c-a, c-b
    span = max(maximum(abs,u), maximum(abs,v), maximum(abs,w))
    iszero(span) && return false
    isinf(span) && return resolves_height(a/2, b/2, c/2, limit)
    if span < floatmin(Float64)
        return resolves_height(zero(a), ldexp.(u,1022), ldexp.(v,1022), limit)
    end
    x, y = u/span, v/span
    return norm(cross(x,y)) > limit * max(norm(x),norm(y),norm(y-x))
end

function panel_hinge(a, b, c, d)
    # Reversing a triangle or visiting its neighbor first must not
    # break a tie between equal turns. Fix the subtraction order
    # geometrically, independently of mesh numbering and winding.
    a,b = minmax(a,b)
    c,d = minmax(c,d)
    u, v, w = b-a, c-a, d-a
    scale = max(maximum(abs, u), maximum(abs, v), maximum(abs, w))
    if floatmin(Float64) <= scale < Inf
        x, y, z = u/scale, v/scale, w/scale
        f, g = cross(x, y), cross(x, z)
        triple = abs(dot(f,z))
        # Small relative differences of nearly equal products can
        # change a narrow turn even when they cannot change its kind.
        if triple > 1e-5
            return :crease, atan(triple*norm(x),-dot(f,g))
        end
        # Exact equality along an axis settles most flat engineering panels.
        for k in 1:3
            if a[k] == b[k] == c[k] == d[k] && min(abs(f[k]), abs(g[k])) > 64eps()
                return signbit(f[k]) == signbit(g[k]) ? (:overlap, NaN) : (:seam, 0.0)
            end
        end
    end
    p, q, r, s = integer_frame(a, b, c, d)
    normal = cross(q-p, r-p)
    triple = abs(dot(normal, s-p))
    cosine = -dot(normal,cross(q-p,s-p))
    if iszero(triple)
        return cosine > 0 ? (:seam, 0.0) : (:overlap, NaN)
    end
    # |(u × v) × (u × w)| = |u| |u ⋅ (v × w)|. Use exact
    # products before taking a root. The quotient remains rescalable
    # even when the four coordinates span the full Float64 range.
    iszero(cosine) && return :crease, pi/2
    # Keep the power of two separate until the last division. The shift
    # must be even for the root. Keep guard bits for Float64 rounding and
    # avoid depending on a caller's BigFloat precision or rounding mode.
    function leading(x)
        shift = max(0, ndigits(x; base=2) - 64) & ~1
        return Float64(x >> shift), shift
    end
    l, i = leading(dot(q-p,q-p))
    t, j = leading(triple)
    c0, k = leading(abs(cosine))
    tangent = ldexp(sqrt(l) * t / c0, i÷2 + j - k)
    return :crease, atan(tangent, cosine > 0 ? 1.0 : -1.0)
end

panel_kind(a,b,c,d) = first(panel_hinge(a,b,c,d))

function panel_incidence(X, F, valid_faces=nothing)
    same = Dict{Vec3,Int}()
    used = falses(length(X))
    for f in F, v in f
        used[v] = true
    end
    rep = [used[i] ? get!(same, X[i] .+ 0.0, i) : i for i in eachindex(X)]
    ids = Dict{NTuple{2,Int},Int}()
    edges = NTuple{2,Int}[]
    first = Int[]
    kind = Symbol[]
    turn = Float64[]
    sizehint!(ids, 2length(F))
    sides = Vector{Triangle}(undef, length(F))
    for (j, face) in enumerate(F)
        t = map(v -> rep[v], face)
        valid = has_span(X[t[1]], X[t[2]], X[t[3]])
        isnothing(valid_faces) || (valid_faces[j] = valid)
        sides[j] = ntuple(3) do k
            a, b, c = t[k], t[next_side(k)], t[next_side(next_side(k))]
            a == b && return 0
            key = minmax(a, b)
            i = get!(ids, key, length(edges)+1)
            if i > length(edges)
                push!(edges, key)
                push!(first, c)
                push!(turn, NaN)
                push!(kind, valid ? :boundary : :degenerate)
            elseif !valid || kind[i] === :degenerate
                kind[i] = :degenerate
                turn[i] = NaN
            elseif kind[i] === :boundary
                kind[i], turn[i] = panel_hinge(X[a], X[b], X[first[i]], X[c])
            else
                kind[i] = :junction
                turn[i] = NaN
            end
            i
        end
    end
    return FacetEdges(edges, kind, turn, sides, rep)
end
