# Exact homogeneous line coordinates for two distinct stored vertices.
# In integer_frame, a = p * 2^e and b = q * 2^e. A direction d and
# the moment a × d determine a 3D line. The six integers below differ
# from (q-p, a × (q-p)) by one common power of two. Removing the gcd
# and fixing the sign gives one key for either direction and any span.
function facet_line(a, b)
    p, q = integer_frame(a,b)
    e = minimum(exponent(abs(x)) for v in (a,b) for x in v if !iszero(x)) - 52
    d = q-p
    m = cross(p,d)
    u = map(x -> x << max(-e,0), d)
    v = map(x -> x << max(e,0), m)
    key = (u...,v...)
    g = gcd(key...)
    signbit(first(x for x in d if !iszero(x))) && (g = -g)
    return map(x -> div(x,g), key)
end

# Every collinear side lies in one such group. Sort the endpoints
# once along a nonconstant coordinate of that line. A vertex strictly
# inside a side is a cut precisely when a nonzero side on this line
# starts or ends there. A lone vertex at a crossing cannot add a cut.
function facet_cuts(X, edges)
    lines = Dict{NTuple{6,BigInt},Vector{Int}}()
    for (i,(a,b)) in enumerate(edges)
        push!(get!(Vector{Int}, lines, facet_line(X[a],X[b])),i)
    end
    cuts = Dict{Int,Vector{Int}}()
    for group in values(lines)
        length(group) > 1 || continue
        a,b = edges[first(group)]
        k = findfirst(j -> X[a][j] != X[b][j],1:3)
        ids = unique!(Int[v for i in group for v in edges[i]])
        sort!(ids; by=v -> X[v][k])
        rank = Dict(v=>j for (j,v) in enumerate(ids))
        for i in group
            x,y = edges[i]
            l,r = rank[x],rank[y]
            abs(l-r) > 1 && (cuts[i] = ids[l:sign(r-l):r])
        end
    end
    return cuts
end

"""
    facet_segments(points, triangles)

Classify the exact local incidence of triangular panel sides, including
partial collinear joins. After the same Float64 conversion as
[`facet_edges`](@ref), split overlapping nonzero sides at their endpoints.
There is no distance tolerance. An isolated point or a crossing adds no
split. This does not check contacts through face interiors, weld gaps,
or infer the shape of a sampled wall.

The result is a named tuple. `panels` is the whole-side result from
[`facet_edges`](@ref). `edges[j]` is an unordered pair of representative
input vertex numbers. `kind[j]` and `turn[j]` have the meanings in
`facet_edges` on the open piece between those endpoints. Select
`:boundary` and `:crease` pieces for the free edges and folds of
regular panels. Inspect `:junction`, `:overlap` and `:degenerate`
separately. Only the classification is exact.

- `sources[j]` lists all covering indices in `panels.edges`.
- `pieces[i]` lists the segments of whole side `panels.edges[i]`,
  ordered from its first endpoint to its second.
- `incidence[j]` lists every covering `(face, local_side)`, including
  repetitions from degenerate faces. Each pair refers back through
  `panels.sides[face][local_side]`. A zero-length side remains zero
  there and contributes no segment.
"""
function facet_segments(points, triangles)
    X,F = check_mesh(points,triangles)
    panels = panel_incidence(X,F)
    cuts = facet_cuts(X,panels.edges)
    origin = [NTuple{2,Int}[] for _ in panels.edges]
    for (f,row) in enumerate(panels.sides), k in 1:3
        iszero(row[k]) || push!(origin[row[k]],(f,k))
    end

    index = Dict{NTuple{2,Int},Int}()
    edges = NTuple{2,Int}[]
    sources = Vector{Int}[]
    pieces = [Int[] for _ in panels.edges]
    incidence = Vector{NTuple{2,Int}}[]
    function add_piece(i,a,b)
        key = minmax(a,b)
        j = get!(index,key,length(edges)+1)
        if j > length(edges)
            push!(edges,key)
            push!(sources,Int[])
            push!(incidence,NTuple{2,Int}[])
        end
        push!(pieces[i],j)
        push!(sources[j],i)
        append!(incidence[j],origin[i])
    end
    for (i,(a,b)) in enumerate(panels.edges)
        path = get(cuts,i,nothing)
        if isnothing(path)
            add_piece(i,a,b)
        else
            for k in 2:length(path)
                add_piece(i,path[k-1],path[k])
            end
        end
    end

    kind = Vector{Symbol}(undef,length(edges))
    turn = fill(NaN,length(edges))
    opposite(f,k) = X[panels.vertex[F[f][next_side(next_side(k))]]]
    for (j,(a,b)) in enumerate(edges)
        src = sources[j]
        if length(src) == 1
            i = only(src)
            kind[j],turn[j] = panels.kind[i],panels.turn[i]
        elseif any(i -> panels.kind[i] === :degenerate, src)
            kind[j] = :degenerate
        elseif length(incidence[j]) > 2
            kind[j] = :junction
        else
            left,right = incidence[j]
            kind[j],turn[j] = panel_hinge(X[a],X[b],opposite(left...),opposite(right...))
        end
    end
    return (;panels,edges,kind,turn,sources,pieces,incidence)
end
