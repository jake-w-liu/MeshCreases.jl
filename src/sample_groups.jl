module SampleGroups

using LinearAlgebra
using StaticArrays
using ..QuadricPairs
const Q = QuadricPairs
const LINEAR = Q.basis(1)
# Keep the matrix columns aligned with the gradient formulas below.
const QUADRATIC = [(0,0,0),(1,0,0),(2,0,0),(0,1,0),(1,1,0),
                   (0,2,0),(0,0,1),(1,0,1),(0,1,1),(0,0,2)]

# A plane through one point per ball has a unit normal m and
# residuals zᵢ of magnitude at most r at the observed centers.
# D*m = (z₂-z₁)i + (z₃-z₁)j + (z₄-z₁)n. A convex norm takes
# its maximum at some corner of the residual box. Reversing
# all signs gives the same length. Equality permits contact.
function separate(a,b,c,p,r)
    u,v,w = b-a,c-a,p-a
    n = cross(u,v)
    D2 = dot(n,w)^2
    rr = 4r^2
    D2 > rr*dot(n,n) || return false
    i,j = cross(v,w),cross(w,u)
    return all(s -> D2>rr*dot(s,s),(i,j,i+j,i+n,j+n,i+j+n))
end

function no_plane(X,r,ids)
    length(ids)>=4 || return false
    a,b,c,p = Q.select_rows(X,LINEAR,ids)
    return separate(X[a],X[b],X[c],X[p],r)
end

# For every admissible sample matrix H, |I-H*B| <= E/S entrywise.
# A positive vector w with E*w < S*w proves invertibility in the
# weighted maximum norm. Floating point proposes the weights only.
function contraction(E, S)
    largest = maximum(vec(sum(E,dims=2)))
    largest < S && return true
    any(i -> E[i,i]>=S,axes(E,1)) && return false
    W = try
        (I-Float64.(E)/Float64(S)) \ ones(size(E,1))
    catch err
        err isa SingularException || err isa LinearAlgebra.LAPACKException || rethrow()
        return false
    end
    all(t -> isfinite(t) && t>0,W) || return false
    w = round.(BigInt,ldexp.(W./maximum(W),52))
    return all(>(0),w) && all(E*w .< S*w)
end

# Increasing the volume of the square sample matrix changes
# only the choice of witness. The test below still has to pass.
function probes(X,ids)
    n = length(QUADRATIC)
    P = Matrix{Float64}(undef,length(ids),n)
    for (i,id) in enumerate(ids)
        x,y,z = ldexp.(Float64.(X[id]),-Q.BITS)
        for (j,(a,b,c)) in enumerate(QUADRATIC)
            P[i,j] = x^a*y^b*z^c
        end
    end
    pick = qr(transpose(P),ColumnNorm()).p[1:n]
    for _ in 1:n
        influence = try
            P*inv(P[pick,:])
        catch err
            err isa SingularException || err isa LinearAlgebra.LAPACKException || rethrow()
            break
        end
        magnitude,key = findmax(abs,influence)
        isfinite(magnitude) && magnitude>1+sqrt(eps()) || break
        i,j = Tuple(key)
        i in pick && break
        pick[j] = i
    end
    return ids[pick],P[pick,:]
end

# A proposal can fail cheaply when even the gradient term seems too
# large for this inverse. False negatives only forgo this witness.
function promising(H,B,r)
    u = ldexp(Float64(r),-Q.BITS)
    A = Matrix{Float64}(undef,10,10)
    for j in 1:10, i in 1:10
        x,y,z = H[i,2],H[i,4],H[i,7]
        dx = B[2,j] + 2x*B[3,j] + y*B[5,j] + z*B[8,j]
        dy = B[4,j] + x*B[5,j] + 2y*B[6,j] + z*B[9,j]
        dz = B[7,j] + x*B[8,j] + y*B[9,j] + 2z*B[10,j]
        A[i,j] = u*sqrt(dx*dx+dy*dy+dz*dz)
    end
    w = ones(10)
    for _ in 1:10
        v = A*w
        all(v .> w) && return false
        all(v .< w) && return true
        w = v
    end
    return true
end

# Work directly in units of one grid step. For coefficients B[:,j],
# the motion of its polynomial on a ball of radius r is at most
# r times its gradient norm plus r² times the absolute quadratic
# coefficient sum. The nearest grid point contributes at most
# sqrt(3)/2 of a unit to the Euclidean radius.
function error_matrix(X,chosen,B,r)
    g = Q.GRID
    S = g*g*Q.FACTOR
    E = Matrix{BigInt}(undef,10,10)
    for j in 1:10
        b = view(B,:,j)
        remainder = r^2*sum(i -> abs(b[i]),(3,5,6,8,9,10))
        for (i,k) in enumerate(chosen)
            x,y,z = X[k]
            lx = g*b[2]+x*b[3]+y*b[5]+z*b[8]
            ly = g*b[4]+y*b[6]+z*b[9]
            lz = g*b[7]+z*b[10]
            center = g*g*b[1]+x*lx+y*ly+z*lz
            dx = lx+x*b[3]
            dy = ly+x*b[5]+y*b[6]
            dz = lz+x*b[8]+y*b[9]+z*b[10]
            first = r*(isqrt(dx^2+dy^2+dz^2)+1)
            E[i,j] = abs(i==j ? center-S : center)+first+remainder
        end
    end
    return E,S
end

function no_quadric(X,r,ids)
    length(ids)>=10 || return false
    chosen,H = probes(X,ids)
    inverse = try
        inv(H)
    catch err
        err isa SingularException || err isa LinearAlgebra.LAPACKException || rethrow()
        return false
    end
    W = ldexp.(inverse,Q.BITS)
    all(isfinite,W) && promising(H,inverse,r) || return false
    B = round.(BigInt,W)
    E,S = error_matrix(X,chosen,B,r)
    return contraction(E,S)
end

# Sample spatially separated triangles. Any choice gives a valid
# implication. Poor choices can leave a larger set undecided.
function seeds(X,F,limit; weight_area=true)
    P = [SVector{3,Float64}(ldexp.(Float64.(v),-Q.BITS)) for v in X]
    centers = [sum(j -> P[j],f) for f in F]
    area = map(F) do f
        a,b,c = map(i -> P[i],f)
        norm(cross(b-a,c-a))
    end
    dist = ones(length(F))
    used = falses(length(F))
    picked = Int[]
    while length(picked)<min(limit,length(F))
        # The first probe has large area. Subsequent probes either
        # balance area and separation or maximize separation alone.
        use_area = weight_area || isempty(picked)
        score(k) = used[k] ? -1.0 : use_area ? dist[k]*area[k] : dist[k]
        i = argmax(k -> (score(k), F[k]),eachindex(F))
        push!(picked,i)
        used[i] = true
        for j in eachindex(dist)
            d = centers[j]-centers[i]
            dist[j] = length(picked)==1 ? dot(d,d) : min(dist[j],dot(d,d))
        end
    end
    return picked
end

reject(X,r,ids,plane) = plane ? no_plane(X,r,ids) : no_quadric(X,r,ids)
pooled(old,f) = sort!(union(old,collect(f)))

function partitions(X,r,F,planes,chosen)
    # A state holds two sets of corner indices and one surface number
    # per selected triangle. Count every surviving assignment.
    active = [(Int[],Int[],Int[])]
    for (k,i) in enumerate(chosen)
        next = empty(active)
        for (a,b,tags) in active
            add = pooled(a,F[i])
            reject(X,r,add,planes>=1) || push!(next,(add,b,[tags;1]))
            # For equal degree bounds the names of the two surfaces
            # can be exchanged. Fix just the first triangle.
            if k!=1 || planes==1
                add = pooled(b,F[i])
                reject(X,r,add,planes==2) || push!(next,(a,add,[tags;2]))
            end
        end
        isempty(next) && throw(ArgumentError("no assignment fits the requested surface model"))
        # Stop the entire proof if it branches too widely. Discarding
        # just some possibilities would invalidate a consensus.
        length(next)>96 && return nothing
        active = next
    end
    return active
end

# For additional probes keep both options open unless one is
# impossible. If neither is possible the state is inconsistent.
function prune(X,r,F,planes,chosen,states)
    survivors = empty(states)
    for (left,right,tags) in states
        ok = true
        extended = copy(tags)
        for i in @view chosen[length(tags)+1:end]
            a = pooled(left,F[i])
            b = pooled(right,F[i])
            lhs = reject(X,r,a,planes>=1)
            rhs = reject(X,r,b,planes==2)
            if lhs && rhs
                ok = false
                break
            end
            if lhs
                right = b
            elseif rhs
                left = a
            end
            push!(extended,lhs ? 2 : rhs ? 1 : 0)
        end
        ok && push!(survivors,(left,right,extended))
    end
    isempty(survivors) && throw(ArgumentError("no continuation fits the requested surface model"))
    return survivors
end

# Bound the number of rows used to extend a group. Excluding a
# subset also excludes every superset. Keep the original probes
# and points that span the quadratic basis.
function representatives(X,ids,original)
    length(ids)<=192 && return ids
    chosen = Q.select_rows(X,QUADRATIC,ids)
    return sort!(union(original,chosen))
end

function extend(X,r,F,planes,chosen,state)
    a,b,tags = state
    face = zeros(Int,length(F))
    face[chosen] = tags
    for pass in 1:2
        changed = false
        for i in eachindex(F)
            iszero(face[i]) || continue
            lhs = reject(X,r,pooled(a,F[i]),planes>=1)
            rhs = reject(X,r,pooled(b,F[i]),planes==2)
            lhs && rhs && return nothing
            lhs || rhs || continue
            face[i] = lhs ? 2 : 1
            changed = true
        end
        changed || break
        a,b = map(1:2) do k
            sort!(unique!(collect(Iterators.flatten(F[face .== k]))))
        end
        (reject(X,r,a,planes>=1) || reject(X,r,b,planes==2)) && return nothing
        a = representatives(X,a,state[1])
        b = representatives(X,b,state[2])
    end
    return face
end

function solve!(decision,triangles,panels,X,r,planes)
    any(==(:undecided),decision) || return
    pts = [SVector{3,BigInt}(x) for x in X]
    triangles = [Tuple(sort(collect(f))) for f in triangles]
    chosen = seeds(pts,triangles,48)
    active = partitions(pts,r,triangles,planes,chosen[1:min(end,14)])
    if isnothing(active)
        # Broad facets on the same ring can use up the assignment
        # budget before either cap is sampled near its axis. Start a
        # fresh exhaustive search with dispersed probes. Never reuse
        # a partial set of alternatives from an abandoned search.
        dispersed = seeds(pts,triangles,48; weight_area=false)
        n = min(14,length(dispersed))
        dispersed[1:n]==chosen[1:n] && return
        chosen = dispersed
        active = partitions(pts,r,triangles,planes,chosen[1:n])
        isnothing(active) && return
    end
    active = prune(pts,r,triangles,planes,chosen,active)
    length(active)>4 && return
    adjacent = fill((0,0),length(panels.edges))
    for (i,t) in enumerate(panels.sides), e in t
        adjacent[e] = (i,first(adjacent[e]))
    end
    states = Vector{Int}[]
    for part in active
        face = extend(pts,r,triangles,planes,chosen,part)
        isnothing(face) && continue
        push!(states,face)
    end
    isempty(states) && throw(ArgumentError("inconsistent face assignments for the requested surface model"))
    for (i,(a,b)) in enumerate(adjacent)
        b==0 && continue
        all(f -> f[a]!=0 && f[b]!=0,states) || continue
        d = first(states)[a] == first(states)[b]
        all(f -> (f[a]==f[b])==d,states) || continue
        mark = d ? :seam : :crease
        decision[i] in (:undecided,mark) || throw(ArgumentError("inconsistent side assignment"))
        decision[i] = mark
    end
    nothing
end

end
