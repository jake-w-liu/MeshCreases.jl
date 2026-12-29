module QuadricPairs

using LinearAlgebra
using ..MeshCreases: integer_coordinates, exact_limit, Vec3, check_mesh, mesh_issues

# The probes and the rows of a left inverse can be chosen in ordinary
# precision. Only integer inequalities below are allowed to exclude a wall.
const BITS = 64
const GRID = big(1) << BITS
const UNIT = GRID^4
const FACTOR = GRID
const SCALE = UNIT * FACTOR
const POWERS = [(i,j,k) for k=0:4 for j=0:4-k for i=0:4-j-k]
basis(degree) = filter(p -> sum(p) <= degree, POWERS)

# Identify an exact Euclidean similarity first. A regular patch remains
# a quadric in this chart even when the original coordinates would overflow
# on subtraction. Charge the rounding of each chart coordinate to the box.
function chart(X, ids, tol)
    lifted = integer_coordinates(push!(X[ids], Vec3(tol,0,0)))
    error = pop!(lifted)[1]
    lo = reduce((a,b) -> min.(a,b), lifted)
    hi = reduce((a,b) -> max.(a,b), lifted)
    span = maximum(hi-lo)
    span > 2error || return nothing
    centers = map(lifted) do p
        ntuple(i -> div((2p[i]-lo[i]-hi[i])*GRID,span,RoundNearest),3)
    end
    return centers, cld(2error*GRID,span)+1
end

# Bound a row of monomials or one of its coordinate derivatives.
# Every row has the same denominator GRID^4. For |h|<=r, the error
# in x^a is at most (|x|+r)^a-|x|^a, also for multi-indices a.
function row(x, error, powers, axis=0)
    p = ntuple(i -> ntuple(k -> x[i]^(k-1),5),3)
    q = ntuple(i -> ntuple(k -> (abs(x[i])+error)^(k-1),5),3)
    values = Vector{BigInt}(undef,length(powers))
    radius = zeros(BigInt,length(powers))
    for (i,e) in enumerate(powers)
        if axis != 0 && iszero(e[axis])
            values[i] = BigInt(0)
            continue
        end
        a,b,c = ntuple(j -> 1+e[j]-(j==axis),3)
        h = p[1][a]*p[2][b]*p[3][c]
        l = q[1][a]*q[2][b]*q[3][c]
        factor = (axis==0 ? 1 : e[axis]) * (big(1) << (BITS*(7-a-b-c)))
        values[i] = factor*h
        radius[i] = factor*(l-abs(h))
    end
    return values, radius
end

function rows(X, error, powers, ids)
    A = Matrix{BigInt}(undef,length(ids),length(powers))
    radii = Vector{BigInt}(undef,length(ids))
    for (i,k) in enumerate(ids)
        v,r = row(X[k],error,powers)
        A[i,:] = v
        radii[i] = sum(r)
    end
    return A, radii
end

# Only the choice of rows depends on floating point QR.
function select_rows(X, powers, ids)
    A = Matrix{Float64}(undef,length(powers),length(ids))
    for (i,id) in enumerate(ids)
        x,y,z = map(t -> ldexp(Float64(t),-BITS),X[id])
        for (j,(a,b,c)) in enumerate(powers)
            A[j,i] = x^a*y^b*z^c
        end
    end
    return ids[qr!(A,ColumnNorm()).p[1:min(size(A)...)]]
end

# For an exact row matrix H differing from G by at most radii in
# row 1-norm, certify ||I-BH||∞ < 1. B is only a proposal.
function proposal_inverse(G)
    proposal = try
        inv(ldexp.(Float64.(G),-4*BITS))
    catch err
        err isa SingularException || err isa LinearAlgebra.LAPACKException || rethrow()
        return nothing
    end
    W = ldexp.(proposal,BITS)
    all(isfinite,W) || return nothing
    return round.(BigInt,W)
end

function contraction(G,radii)
    B = proposal_inverse(G)
    isnothing(B) && return nothing
    R = -(B*G)
    for i in axes(R,1)
        R[i,i] += SCALE
    end
    r = vec(sum(abs,R,dims=2)) + abs.(B)*radii
    maximum(r) < SCALE || return nothing
    return (; B, R, r)
end

# Ten independent conditions exclude a common quadratic equation.
# When both walls are planes, four independent conditions suffice.
function distinct(X, error, ids, patch)
    length(ids)>=length(patch) || return false
    chosen = select_rows(X,patch,ids)
    G,rad = rows(X,error,patch,chosen)
    return !isnothing(contraction(G,rad))
end

# A change in one measured coordinate changes all powers at once.
# Keep this dependence to first order. Bound the remaining terms
# individually with the binomial expansion.
function motion(x,error,radius,U,weight,powers)
    first = zeros(BigInt,size(U,2))
    rest = radius*GRID
    for axis in 1:3
        d = row(x,error,powers,axis)[1]
        first += abs.(transpose(U)*d)
        rest -= error*abs.(d)
    end
    @assert all(>=(0),rest)
    return error*sum(first) + dot(weight,rest)
end

# Write the polynomial coefficients as q+V*u, with a pivot of one
# in q and zero in V. For the actual sample matrix A, a contraction
# ||I-A*V||∞ < 1 also proves that no nonzero solution has a zero
# pivot. Then ||u||∞ <= ||A*q||∞/(1-||I-A*V||∞). All comparisons
# use a common integer scale. An inaccurate V can only lose a proof.
function witness(X,error,powers)
    n = length(powers)
    length(X)>=n-1 || return nothing
    chosen = select_rows(X,powers,collect(eachindex(X)))
    A,rad = rows(X,error,powers,chosen)
    if length(chosen)==n && !isnothing(contraction(A,rad))
        throw(ArgumentError("samples exclude the requested surface model at this position error"))
    end
    H = A[1:n-1,:]
    pivot = qr(ldexp.(Float64.(H),-4*BITS),ColumnNorm()).p[end]
    keep = setdiff(1:n,pivot)
    B = proposal_inverse(H[:,keep])
    isnothing(B) && return nothing
    V = zeros(BigInt,n,n-1)
    V[keep,:] = B
    q = zeros(BigInt,n)
    q[pivot] = FACTOR
    # Correct the proposed null vector with the exact measured
    # residual before estimating errors in the coordinates.
    for _ in 1:3
        q -= div.(V*(H*q),SCALE,RoundNearest)
    end
    weights = vec(sum(abs,V,dims=2))
    R = H*V
    for i in axes(R,1)
        R[i,i] -= SCALE
    end
    rho = BigInt(0)
    loss = BigInt(0)
    for i in axes(H,1)
        x = X[chosen[i]]
        v,r = row(x,error,powers)
        rho = max(rho, GRID*sum(abs,view(R,i,:))+motion(x,error,r,V,weights,powers))
        rho < GRID*SCALE || return nothing
        loss = max(loss, GRID*abs(dot(v,q))+motion(x,error,r,reshape(q,:,1),abs.(q),powers))
    end
    return (;V, q, weights, loss, margin=GRID*SCALE-rho)
end

function excludes(w,v,r)
    gap = abs(dot(v,w.q))-dot(r,abs.(w.q))
    gap > 0 || return false
    spread = sum(abs,transpose(w.V)*v)+dot(r,w.weights)
    return gap*w.margin > spread*w.loss
end

function exclusive_vertices(X,error,powers)
    w = witness(X,error,powers)
    resolved = falses(length(X))
    isnothing(w) && return resolved
    for (i,x) in enumerate(X)
        excludes(w,row(x,error,powers)...) &&
            throw(ArgumentError("a sampled point contradicts the requested surface model at this position error"))
        # Both factors vanish at a common point, so every partial
        # derivative of their product must be zero there.
        resolved[i] = any(a -> excludes(w,row(x,error,powers,a)...),1:3)
    end
    return resolved
end

# The same surface supplies every face incident on an exclusive vertex.
# Each connected set therefore supplies samples of just one quadratic.
function regions(triangles, exclusive)
    parent = collect(eachindex(triangles))
    function findroot(i)
        while i != parent[i]
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        return i
    end
    firstface = zeros(Int,length(exclusive))
    for (i,f) in enumerate(triangles), v in f
        exclusive[v] || continue
        other = firstface[v]
        if iszero(other)
            firstface[v] = i
        else
            parent[findroot(i)] = findroot(other)
        end
    end
    roots = findroot.(eachindex(triangles))
    sets = Dict{Int,Vector{Int}}()
    for (group,f) in zip(roots,triangles)
        append!(get!(Vector{Int},sets,group),f)
    end
    for ids in values(sets)
        unique!(sort!(ids))
    end
    return roots,sets
end

# A certified difference fixes parity, even if two groups only
# communicate via another surface. Each disconnected set can flip.
function coloring(graph)
    color = Dict{Int,Int}()
    for id in keys(graph)
        haskey(color,id) && continue
        color[id] = id
        pending = [id]
        while !isempty(pending)
            a = pop!(pending)
            for b in graph[a]
                if !haskey(color,b)
                    color[b] = -color[a]
                    push!(pending,b)
                elseif color[b] != -color[a]
                    throw(ArgumentError("inconsistent two-surface assignments"))
                end
            end
        end
    end
    return color
end

function classify!(decision, triangles, panels, X, error, exclusive, patch)
    # Two neighboring triangles provide at most four conditions.
    any(exclusive) || length(patch)==4 || return
    roots, sets = regions(triangles,exclusive)
    for ids in values(sets)
        distinct(X,error,ids,patch) &&
            throw(ArgumentError("a common patch is impossible under the requested surface model"))
    end
    adjacent = fill((0,0),length(panels.edges))
    for (i,t) in enumerate(panels.sides), e in t
        adjacent[e] = (roots[i],first(adjacent[e]))
    end
    graph = Dict(k=>Int[] for k in keys(sets))
    seen = Set{Tuple{Int,Int}}()
    for (a,b) in adjacent
        (a==b || b==0 || minmax(a,b) in seen) && continue
        push!(seen,minmax(a,b))
        length(sets[a]) + length(sets[b]) < length(patch)+2 && continue
        ids = sort!(union(sets[a],sets[b]))
        distinct(X,error,ids,patch) || continue
        push!(graph[a],b)
        push!(graph[b],a)
    end
    color = coloring(graph)
    # A parity path can put several disjoint groups on one surface.
    # Check each new collection for a contradiction as well.
    classes = Dict{Int,Vector{Int}}()
    for g in keys(sets)
        push!(get!(Vector{Int},classes,color[g]),g)
    end
    for groups in values(classes)
        length(groups) > 1 || continue
        ids = sort!(unique!(reduce(vcat,[sets[g] for g in groups])))
        distinct(X,error,ids,patch) &&
            throw(ArgumentError("continuation along the join contradicts the requested surface model"))
    end
    for (i,(a,b)) in enumerate(adjacent)
        b==0 && continue
        abs(color[a])==abs(color[b]) || continue
        decision[i] = color[a]==color[b] ? :seam : :crease
    end
    return
end

# Three noncollinear exact vertices determine a plane, even when
# the turn along the next side rounds to zero. Use one integer frame
# for all faces. Only used positions can affect the result.
function exact_planes(X, F, panels, ids, index)
    Y = integer_coordinates(X[ids])
    planes = Tuple{eltype(Y),BigInt}[]
    onplane(v,p) = dot(Y[v],p[1]) == p[2]
    for t in F
        f = map(v -> index[panels.vertex[v]],t)
        any(p -> all(v -> onplane(v,p),f),planes) && continue
        length(planes)<2 || throw(ArgumentError("faces require more than two planes"))
        a,b,c = map(v -> Y[v],f)
        n = cross(b-a,c-a)
        push!(planes,(n,dot(n,a)))
    end
    exclusive = falses(length(X))
    if length(planes)==2
        for i in ids
            exclusive[i] = !all(p -> onplane(index[i],p),planes)
        end
    end
    decision = [k===:boundary ? :crease : k for k in panels.kind]
    return (; panels.edges, panels.kind, panels.turn, panels.sides, panels.vertex,
            decision, exclusive=exclusive[panels.vertex])
end

include("sample_groups.jl")

function solve(points, triangles, position_error, planar_patches)
    X,F = check_mesh(points,triangles)
    tol = exact_limit(position_error,"position_error")
    tol >= 0 || throw(ArgumentError("position_error must be nonnegative"))
    planar_patches isa Integer && !(planar_patches isa Bool) && 0<=planar_patches<=2 ||
        throw(ArgumentError("planar_patches must be 0, 1 or 2"))
    planes = Int(planar_patches)
    issues = mesh_issues(X,F)
    p = issues.panels
    # A long side against a pair of shorter sides would otherwise
    # appear to be three free edges on the very same wall.
    isempty(issues.degenerate_faces) && isempty(issues.disconnected_vertices) &&
        isempty(issues.intersections) && all(k -> k in (:crease,:seam,:boundary),p.kind) ||
        throw(ArgumentError("expected conforming triangles with regular fans and whole shared sides"))
    ids = sort!(unique!(collect(Iterators.flatten(p.edges))),by=i->Tuple(X[i]))
    index = zeros(Int,length(X))
    index[ids] = eachindex(ids)
    planes==2 && iszero(tol) && return exact_planes(X,F,p,ids,index)
    decision = [k===:boundary ? :crease : :undecided for k in p.kind]
    exclusive = falses(length(X))
    box = chart(X,ids,tol)
    if !isnothing(box)
        x,r = box
        resolved = exclusive_vertices(x,r,basis(4-planes))
        exclusive[ids] = resolved
        faces = [map(v->index[p.vertex[v]],t) for t in F]
        classify!(decision, faces, p, x, r, resolved, basis(planes==2 ? 1 : 2))
        SampleGroups.solve!(decision,faces,p,x,r,planes)
    end
    return (; p.edges, p.kind, p.turn, p.sides, p.vertex, decision, exclusive=exclusive[p.vertex])
end

end

"""
    quadric_edges(points, triangles; position_error, planar_patches=0)

Test physical sides under an independently known two-surface model.
Every face samples one of at most two regular implicit quadrics. A pair
of incident faces has a physical crease exactly when they use different
quadrics. A free side is a crease. Use a conforming triangulation that
represents the intended whole-side incidence and free boundaries.
Identical stored coordinates of used vertices must denote the same
true position. Give an upper bound on the Euclidean error in each
Float64 vertex, including conversion and rounding.

Set `planar_patches=1` when at most one surface can be curved, or
`planar_patches=2` when both are known to be planes. This lowers the
degree of the equation for the combined surface. For two planes
with zero error, each triangle determines its own plane exactly.

The result follows [`facet_edges`](@ref). Its `decision` is `:crease`,
`:seam` or `:undecided` per side. A true `exclusive[i]` rules out vertex
`i` lying on both surfaces. A false entry makes no assertion. Unused
vertices have false entries. No wavelength or ray guess is involved.

A detected contradiction raises an `ArgumentError`. Success cannot
establish the two-surface premise or the position bound. The test can
leave every interior side open, including on a single smooth quadric.
"""
quadric_edges(points,triangles;position_error,planar_patches=0) =
    QuadricPairs.solve(points,triangles,position_error,planar_patches)
