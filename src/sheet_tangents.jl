# A second smooth graph can follow a panel with more than one bend.
# The values at the samples are prescribed. Their gradients are free.
# Choose one per vertex, then check the global C¹,¹ interpolation
# inequalities of Le Gruyer. See the manual for the C² construction
# and the panel error bound. All coordinates have unit cloud radius.

project(p) = SVector(p[1],p[2])

function tangent_gradients(m,X)
    normals = fill(zero(eltype(X)),length(X))
    for f in m.facets
        n = area_vector(X,f)
        for i in f
            normals[i] += n
        end
    end
    # All projected areas have the same sign in a valid chart.
    all(n -> abs(n[3])>TIE,normals) || return nothing
    return [-project(n)/n[3] for n in normals]
end

@inline function pair_bound(p,q,g,h)
    d = project(q-p)
    r2 = dot(d,d)
    r2 > TIE || return Inf
    a = abs(2(q[3]-p[3])-dot(g+h,d))
    b = g-h
    # Leave positive room for smoothing, including on affine data.
    return (a+sqrt(a*a+r2*dot(b,b))+TIE)/(r2-TIE)
end

function gradient_bound(m,X,G,largest)
    k = 0.
    for (i,j) in m.edges
        k = max(k,pair_bound(X[i],X[j],G[i],G[j]))
    end
    isfinite(k) && k>0 || return Inf
    # The worst pair need not span an edge. At distance r, the
    # numerator of pair_bound is at most 4*range(z)+6*largest*r+TIE.
    # Beyond the positive root of this comparison it cannot raise k.
    lo,hi = extrema(p -> p[3],X)
    u = 3largest/k
    width = u+hypot(u,sqrt((4(hi-lo)+TIE)/k+TIE))+TIE
    n = length(X)
    budget = (1<<23) + 128n
    if n<=512 || (width>=2 && n*(n-1)÷2<=budget)
        for j in 2:n, i in 1:j-1
            k = max(k,pair_bound(X[i],X[j],G[i],G[j]))
        end
        return k
    end
    # If there are too many pairs, limit the search distance. Use
    # the envelope above for every pair outside the smaller disk.
    # Count neighbors by distance, independent of grid orientation.
    # The cloud radius is one. If the radius covers the whole
    # cloud and direct enumeration exceeded the budget above,
    # shrink it before the first grid pass.
    while width>sqrt(TIE)
        if width<2
            upper = nearby_pairs(X,G,width,k,budget)
            !isnothing(upper) && return upper
        end
        width = min(width,2.)/sqrt(2.)
        width>sqrt(TIE) || return Inf
        k = max(k,(4(hi-lo)+6largest*width+TIE)/(width^2-TIE))
    end
    return Inf
end

function nearby_pairs(X,G,width,k,budget)
    boxes = Dict{NTuple{2,Int},Vector{Int}}()
    for (i,p) in enumerate(X)
        a,b = floor(Int,p[1]/width),floor(Int,p[2]/width)
        for x in a-1:a+1, y in b-1:b+1
            ids = get(boxes,(x,y),nothing)
            isnothing(ids) && continue
            for j in ids
                d = project(X[j]-p)
                dot(d,d)<=width^2 || continue
                budget -= 1
                budget>=0 || return nothing
                k = max(k,pair_bound(X[j],p,G[j],G[i]))
            end
        end
        push!(get!(() -> Int[],boxes,(a,b)),i)
    end
    return k
end

function tangent_competitor(m,X,radius,steepest)
    G = tangent_gradients(m,X)
    isnothing(G) && return nothing
    largest = maximum(norm,G)
    k = gradient_bound(m,X,G,largest)
    isfinite(k) && k>0 || return nothing
    slope2,height = triangle_bounds(m,X,G,k)
    largest+sqrt(slope2)+TIE < tan(min(pi/4,steepest/2)) || return nothing
    return ((height+TIE)*radius,k/radius)
end

function triangle_bounds(m,X,G,k)
    slope2 = height = 0.
    for (i,j) in m.edges
        d = project(X[j]-X[i])
        b = G[i]-G[j]
        # Append an interior point to the same interpolation test.
        # The barycentric weights on the three side terms sum to
        # at most 1/3. Take the larger bound over both error signs.
        a = k*dot(d,d)-dot(b,b)/k
        slope2 = max(slope2,k*a/3)
        height = max(height,(a+2abs(dot(d,b)))/12)
    end
    return slope2,height
end

# Mark the measured folds of a graph and flat segments incident on
# two nonparallel folds. At such a vertex an unresolved change of
# slope can cancel a further turn. The moment matrix distinguishes
# parallel strips from bends with different directions.
function slope_support(E,X)
    m = E.mesh
    moment = fill(zero(SMatrix{2,2,Float64,4}),length(X))
    turns = BitSet()
    for (k,(i,j)) in enumerate(m.edges)
        is_inner(m,k) && (!E.flat[k] || abs(m.turns[k])>TIE) || continue
        push!(turns,k)
        d = project(X[j]-X[i])
        Q = (d*d')/dot(d,d)
        moment[i] += Q
        moment[j] += Q
    end
    full(Q) = det(Q)>TIE*tr(Q)^2
    corners = map(full,moment)
    for (k,(i,j)) in enumerate(m.edges)
        (corners[i] || corners[j]) && push!(turns,k)
    end
    return turns
end
