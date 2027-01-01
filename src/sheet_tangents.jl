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

function tangent_data(m,X)
    G = tangent_gradients(m,X)
    isnothing(G) && return nothing
    largest = maximum(norm,G)
    k = gradient_bound(m,X,G,largest)
    isfinite(k) && k>0 || return nothing
    return (;G,largest,k)
end

function tangent_competitor(m,X,radius,steepest,jets=tangent_data(m,X))
    isnothing(jets) && return nothing
    (;G,largest,k) = jets
    slope2,height = triangle_bounds(m,X,G,k)
    largest+sqrt(slope2)+TIE < tan(min(pi/4,steepest/2)) || return nothing
    return ((height+TIE)*radius,k/radius)
end

# Largest value of a*λ₂*λ₃ + b*λ₃*λ₁ + c*λ₁*λ₂ over a triangle.
# At a corner the value is zero. On a side the maximum is one
# quarter of its coefficient when positive. An interior maximum
# requires all three strict triangle inequalities on the coefficients.
function barycentric_maximum(a,b,c)
    u,v = minmax(a,b)
    q,p = minmax(v,c)
    z,y = minmax(u,q)
    p>0 || return 0.
    # p ≥ y ≥ z. Use z-(p-y) to retain the narrowest side of a
    # nearly flat triangle. The two ratios below lie in (0,1].
    d = z-(p-y)
    d>0 || return p/4
    return p/(4-(d/y)*(d/z))
end

function triangle_bounds(m,X,G,k)
    terms = map(m.edges) do (i,j)
        d = project(X[j]-X[i])
        b = G[i]-G[j]
        a = k*dot(d,d)-dot(b,b)/k
        h = 2dot(d,b)
        (a,a+h,a-h)
    end
    # The maximum over a whole sheet is attained on one triangle.
    # Pair inequalities for its three sides share the same weights
    # and the same sign of the interpolation error.
    slope2 = height = 0.
    faces = if hasproperty(m,:facet_edges)
        m.facet_edges
    else
        # A single triangle may be supplied as just its three sides.
        length(terms)==3 || throw(ArgumentError("triangle connectivity required"))
        ((1,2,3),)
    end
    for (i,j,l) in faces
        x,y,z = terms[i],terms[j],terms[l]
        bound(r) = barycentric_maximum(x[r],y[r],z[r])
        slope2 = max(slope2,k*bound(1))
        height = max(height,bound(2)/4,bound(3)/4)
    end
    return slope2,height
end

# Mark the measured folds of a graph and flat segments incident on
# two nonparallel folds. At such a vertex an unresolved change of
# slope can cancel a further turn. The moment matrix distinguishes
# parallel strips from bends with different directions.
function slope_support(E,X,m=E.mesh)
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
