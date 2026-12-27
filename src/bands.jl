# Two independently meshed sections of an open tube can have
# different polygonal rims. Over part of the join, their chords may be
# far apart and not even parallel. Compare entire bands before using a
# continuation across this gap. Never promote the resulting ray guess.
const JOINED_RIM = -3.0
const EXPOSED_RIM = -4.0

# Each band needs exactly two simple boundary cycles. Separate the
# bands by facet connectivity, since two rings can share a vertex.
function band_rims(m, boundary)
    unused = Set(boundary)
    adj = Dict{Int,Vector{Int}}()
    for e in boundary, i in m.edges[e]
        push!(get!(adj,i,Int[]),e)
    end
    all(a -> length(a)==2,values(adj)) || return nothing
    rings = Vector{Int}[]
    while !isempty(unused)
        length(rings)<2 || return nothing
        e = first(unused)
        p = m.edges[e][1]
        start = p
        ring = Int[]
        while e in unused
            delete!(unused,e)
            push!(ring,e)
            a,b = m.edges[e]
            p = p==a ? b : a
            i,j = adj[p]
            e = i==e ? j : i
        end
        p==start && length(ring)>=6 || return nothing
        push!(rings,ring)
    end
    return length(rings)==2 ? rings : nothing
end

function band_circle(m,ring,tol)
    ids = SurfaceModels.simplecycle(m.edges[ring])
    isempty(ids) && return nothing
    X = m.points
    center = sum(i -> X[i],ids)/length(ids)
    area = sum(cross(X[i]-center,X[j]-center) for (i,j) in zip(ids,circshift(ids,-1)))
    norm(area)>tol^2 || return nothing
    axis = normalize(area)
    all(i -> abs(dot(X[i]-center,axis))<=tol,ids) || return nothing
    circle = SurfaceModels.circle(X, SurfaceModels.Cap(axis,center,0,ids), tol)
    isnothing(circle) && return nothing
    origin,r = circle
    r > 32tol || return nothing
    return (; origin,axis,r)
end

function round_band(m,faces,boundary,tol)
    rims = band_rims(m,boundary)
    isnothing(rims) && return nothing
    a,b = map(r -> band_circle(m,r,tol),rims)
    (isnothing(a) || isnothing(b)) && return nothing
    h = dot(b.origin-a.origin,a.axis)
    abs(h)>32tol || return nothing
    norm(b.origin-a.origin-h*a.axis)<=tol || return nothing
    a.r*norm(cross(a.axis,b.axis))<=tol || return nothing
    t = copysign(1.,h)*a.axis
    H = abs(h)
    X = m.points
    # In the angle-height plane every triangle must have the same
    # orientation, with no fold through the axis, and the area must be
    # one full turn times the length of the band.
    radius(z) = a.r+(b.r-a.r)*(z/H)
    function cylindrical(i)
        d = X[i]-a.origin
        z = dot(d,t)
        return d-z*t,z
    end
    angle(u,v) = atan(dot(t,cross(u,v)),dot(u,v))
    area = 0.
    for f in faces
        p,q,r = map(cylindrical,m.facets[f])
        all(s -> -tol<=s[2]<=H+tol && abs(norm(s[1])-radius(s[2]))<=tol,(p,q,r)) || return nothing
        u,v = angle(p[1],q[1]), angle(p[1],r[1])
        max(abs(u),abs(v),abs(u-v)) < pi || return nothing
        part = u*(r[2]-p[2]) - v*(q[2]-p[2])
        iszero(part) && return nothing
        area*part>=0 || return nothing
        area += part/2
    end
    abs(abs(area)-2pi*H)<=max(32tol,64length(faces)*eps(H)) || return nothing
    return (; a,b,rims)
end

function joined_rims!(turn,E)
    m = E.mesh
    count(z -> z[2]<=0,m.neighbors) >= 24 || return
    parent = collect(eachindex(m.facets))
    for (f,g) in m.neighbors
        g>0 && unite!(parent,f,g)
    end
    groups = Dict{Int,Vector{Int}}()
    for f in eachindex(parent)
        push!(get!(groups,find_root(parent,f),Int[]),f)
    end
    length(groups)>=2 || return
    # Try roundoff first so a precisely sampled slope change survives
    # beside another band exported in single precision.
    tight = 512eps(E.size)
    loose = min(E.resolution,2eps(Float32)*E.size)
    bands = map(values(groups)) do faces
        boundary = [e for f in faces for e in m.facet_edges[f] if !is_inner(m,e)]
        length(boundary)>=12 || return nothing
        band = round_band(m,faces,boundary,tight)
        !isnothing(band) && return (; band..., tol=tight)
        loose>tight || return nothing
        band = round_band(m,faces,boundary,loose)
        isnothing(band) ? nothing : (; band..., tol=loose)
    end
    any(isnothing,bands) && return
    tol = maximum(b -> b.tol,bands)
    axis = first(bands).a.axis
    for band in bands, c in (band.a,band.b)
        c.r*norm(cross(c.axis,axis))<=tol || return
        norm(SurfaceModels.project(c.origin-first(bands).a.origin,axis))<=tol || return
    end
    # Do not select a pair among overlapping shells or branches.
    height(c) = dot(axis,c.origin)
    ends(b) = minmax(height(b.a),height(b.b))
    sort!(bands;by=ends)
    pairs = zip(bands,Iterators.drop(bands,1))
    all(ends(l)[2] <= ends(r)[1]+max(l.tol,r.tol) for (l,r) in pairs) || return
    for (left,right) in pairs
        tol = max(left.tol,right.tol)
        x = height(left.a)>height(left.b) ? 1 : 2
        y = height(right.a)<height(right.b) ? 1 : 2
        a,b = (left.a,left.b)[x],(right.a,right.b)[y]
        L,R = left.rims[x],right.rims[y]
        # Distinguish a resolved slot or radial step from two polygonal
        # approximations of one circle. For an actual common rim compare
        # the two one-sided slopes of the fitted radius.
        span(c) = height(c.b)-height(c.a)
        slope(c) = (c.b.r-c.a.r)/span(c)
        uncertainty = 4tol*(inv(abs(span(left)))+inv(abs(span(right))))
        # Working coordinates can round two distinct input samples to
        # one position. Only a common vertex can support continuation.
        samples = Set(i for e in L for i in m.edges[e])
        shared = any(i in samples for e in R for i in m.edges[e])
        !shared && height(b)<height(a)-tight && continue
        if !shared || height(b)-height(a)>tol || abs(a.r-b.r)>tol ||
           abs(slope(left)-slope(right))>uncertainty
            turn[L] .= EXPOSED_RIM
            turn[R] .= EXPOSED_RIM
            continue
        end
        turn[L] .= JOINED_RIM
        turn[R] .= JOINED_RIM
    end
end
