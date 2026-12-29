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

function bore_axis(a,b,tol)
    abs(a.r-b.r)<=2tol || return nothing
    r = (a.r+b.r)/2
    # For a shallow bore, a small error in either center divided by
    # the plate thickness can give an inaccurate axis. The normal of
    # a rim has a lever arm of one radius. Weight the three directions
    # by the squared lengths used to obtain them, after orienting both
    # normals toward the far rim. Work in dimensionless ratios.
    axis = b.origin-a.origin
    h = norm(axis)
    h>32tol || return nothing
    direction = axis/h
    normal(v) = copysign(1.,dot(direction,v))*v
    scale = max(h,r)
    t = normalize((h/scale)^2*direction +
                  (r/scale)^2*(normal(a.axis)+normal(b.axis)))
    # Measure the possible displacement at each rim. Extrapolating
    # either normal over a deep hole magnifies angular roundoff.
    norm(axis-dot(axis,t)*t)<=tol || return nothing
    a.r*norm(cross(a.axis,t))<=tol || return nothing
    b.r*norm(cross(b.axis,t))<=tol || return nothing
    return t
end

# Estimate an unoriented line using each rim at its own scale.
# A tilt by theta moves a sample on that circle out of plane by
# r*sin(theta)*cos(phi), with mean square r^2*sin(theta)^2/2.
# Add the squared transverse errors of the centers. Minimizing
# this sum gives the largest eigenvector of the matrix below.
# Test individual displacements afterwards, including the span
# of the pair. No single normal is extrapolated along the tube.
function common_band_axis(rims,tol)
    center = sum(c -> c.origin,rims)/length(rims)
    scale = maximum(c -> max(c.r,norm(c.origin-center)),rims)
    scatter = sum(rims) do c
        d = (c.origin-center)/scale
        u = (c.r/scale)*c.axis
        2d*d' + u*u'
    end
    values,Q = eigen(Symmetric(Matrix(scatter)))
    values[3]>values[2] || return nothing
    t = Vec3(Q[:,3])
    for c in rims
        c.r*norm(cross(c.axis,t))<=tol || return nothing
        norm(SurfaceModels.project(c.origin-center,t))<=tol || return nothing
    end
    return t
end

function round_band(m,faces,boundary,tol; bore=false)
    rims = band_rims(m,boundary)
    isnothing(rims) && return nothing
    a,b = map(r -> band_circle(m,r,tol),rims)
    (isnothing(a) || isnothing(b)) && return nothing
    if bore
        t = bore_axis(a,b,tol)
        isnothing(t) && return nothing
        H = dot(t,b.origin-a.origin)
        H>32tol || return nothing
    else
        axis = common_band_axis((a,b),tol)
        isnothing(axis) && return nothing
        h = dot(b.origin-a.origin,axis)
        abs(h)>32tol || return nothing
        norm(b.origin-a.origin-h*axis)<=tol || return nothing
        t = copysign(1.,h)*axis
        H = abs(h)
    end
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
    return (; a,b,rims,t)
end

# Translate a Float32 rounding cell to the working coordinates.
# At powers of two its lower and upper halves can differ by a factor
# of two. Reject extremes for which a neighbor may be infinite or
# flushed to zero. The fit then leaves the rims exposed.
function rounding_cell(x,power)
    a = Float32(x)
    a==x || return nothing
    iszero(x) && return (0.,0.)
    lo,hi = Float64(prevfloat(a)),Float64(nextfloat(a))
    all(y -> floatmin(Float32)<=abs(y)<=floatmax(Float32),(lo,hi)) || return nothing
    return ldexp(lo-x,power-1),ldexp(hi-x,power-1)
end

# A power-of-two change of units preserves the significands but can
# take an entire band outside the Float32 exponent range. Try one
# binary shift for the whole grid. Keep a native Float32 export in
# its own frame, including any extreme cells rejected above.
function band_shift(source,ids)
    native = true
    lower,upper = typemin(Int),typemax(Int)
    for i in ids, x in source[i]
        iszero(x) && continue
        native &= Float32(x)==x
        e = exponent(x)
        # Stay one binade inside either end so both neighbors are normal.
        lower = max(lower,-125-e)
        upper = min(upper,126-e)
    end
    native && return 0
    lower <= upper || return nothing
    return clamp(0,lower,upper)
end

# When a whole regular band was stored in single precision, one
# shared sample after rounding is necessary but insufficient. The
# neighboring band must fit to roundoff. Continue its profile through
# all the rounding cells with one positive length for the new band.
function fits_rounded_band(m,source,power,low,rim,high,cap,precise,tol,shared)
    isnothing(source) && return shared
    ids = Set(i for f in low.faces for i in m.facets[f])
    shift = band_shift(source,ids)
    isnothing(shift) && return shared
    scaled(i) = ldexp.(source[i],shift)
    single(i) = Vec3(Float32.(scaled(i)))
    all(i -> single(i)==scaled(i),ids) || return shared
    any(single(i)!=scaled(i) for e in precise for i in m.edges[e]) || return shared
    n = length(rim)
    levels,remainder = divrem(length(ids),n)
    levels>=2 && remainder==0 || return false
    samples = Set(scaled(i).+0. for i in rim)
    anchors = Set(i for e in precise for i in m.edges[e] if (single(i).+0.) in samples)
    isempty(anchors) && return false
    far = norm(low.a.origin-cap.origin)>norm(low.b.origin-cap.origin) ? low.a : low.b
    t = copysign(1.,dot(far.origin-cap.origin,high.t))*high.t
    H = dot(far.origin-cap.origin,t)
    H>tol || return false
    slope = (high.b.r-high.a.r)/dot(high.b.origin-high.a.origin,t)
    function complete(anchor)
        a = m.points[anchor]-cap.origin
        u = normalize(a-dot(a,t)*t)
        v = cross(t,u)
        seen = falses(n,levels)
        lo,hi = 0.,Inf
        for i in ids
            d = m.points[i]-cap.origin
            k = round(Int,dot(d,t)/H*(levels-1))
            0<=k<levels && ((k==0)==(i in rim)) || return false
            j = mod(round(Int,atan(dot(d,v),dot(d,u))*(n/(2pi))),n)
            seen[j+1,k+1] && return false
            seen[j+1,k+1] = true
            angle = 2j/n
            r = cospi(angle)*u+sinpi(angle)*v
            # A vertex at station k must be at cap.r*r + h*step
            # relative to the cap center for the same h at all grid
            # points. Intersect the intervals for h one coordinate at
            # a time. Require a bijection with the full angular grid.
            step = (k/(levels-1))*(t+slope*r)
            w = d-cap.r*r
            for l in 1:3
                cell = rounding_cell(ldexp(source[i][l],shift),power-shift)
                isnothing(cell) && return false
                lower,upper = w[l]+cell[1]-tol,w[l]+cell[2]+tol
                if iszero(step[l])
                    lower<=0<=upper || return false
                else
                    x,y = minmax(lower/step[l],upper/step[l])
                    lo,hi = max(lo,x),min(hi,y)
                    lo<=hi || return false
                end
            end
        end
        return hi>0
    end
    return any(complete,anchors)
end

function joined_rims!(turn,E,source=nothing,power=0)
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
        !isnothing(band) && return (; band..., faces, tol=tight)
        loose>tight || return nothing
        band = round_band(m,faces,boundary,loose)
        isnothing(band) ? nothing : (; band..., faces, tol=loose)
    end
    any(isnothing,bands) && return
    tol = maximum(b -> b.tol,bands)
    axis = common_band_axis([c for b in bands for c in (b.a,b.b)],tol)
    isnothing(axis) && return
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
        # Test for a common sample before assuming continuity.
        # A precise band and a quantized band may store it differently.
        samples = Set(i for e in L for i in m.edges[e])
        shared = any(i in samples for e in R for i in m.edges[e])
        # A sub-resolution axial offset can switch sign under
        # rounding. Without a common point, keep both open rims
        # for either sign. Larger overlaps failed the span check.
        different = abs(a.r-b.r)>tol || abs(slope(left)-slope(right))>uncertainty
        if !different && height(b)-height(a)<=tol && left.tol!=right.tol
            k = power+E.power
            shared = if left.tol>right.tol
                fits_rounded_band(m,source,k,left,samples,right,b,R,tight,shared)
            else
                facing = Set(i for e in R for i in m.edges[e])
                fits_rounded_band(m,source,k,right,facing,left,a,L,tight,shared)
            end
        end
        if !shared || height(b)-height(a)>tol || different
            turn[L] .= EXPOSED_RIM
            turn[R] .= EXPOSED_RIM
            continue
        end
        turn[L] .= JOINED_RIM
        turn[R] .= JOINED_RIM
    end
end

# A drilled wall between two flat faces may have narrow triangles
# that turn steeply along an apparently smooth cylinder. Seek two
# circular rims and independent samples outside the prism generated
# by their vertices. No physical mark follows from this model.
function drilled_wall(m,faces,boundary,plates,capface,tol)
    band = round_band(m,faces,boundary,tol; bore=true)
    isnothing(band) && return nothing
    a,b = band.a,band.b
    r = (a.r+b.r)/2
    t = band.t
    X = m.points
    project(v) = v-dot(t,v)*t
    rim = unique!([k for e in boundary for k in m.edges[e]])
    # Each lid must extend outside the hole and meet exactly one rim.
    caps = Int[]
    for (ring,base) in zip(band.rims,(a,b))
        cap = 0
        for e in ring
            u,v = m.edges[e]
            f,g = m.neighbors[e]
            if capface[g]
                f = g
            end
            p = plates.byface[f]
            (iszero(cap) || p==cap) || return nothing
            cap = p
            other = m.facets[f][next_side(next_side(side_of(m,f,e)))]
            l = project(X[u]-base.origin)
            d = project(X[v]-X[u])
            c = project(X[other]-X[u])
            # The other corner must lie on the far side of the chord.
            radial = dot(t,cross(d,l))
            abs(radial)>tol*norm(d) || return nothing
            copysign(1.,radial)*dot(t,cross(d,c))>tol*norm(d) || return nothing
        end
        cap in caps && return nothing
        push!(caps,cap)
        all(i -> abs(dot(t,X[i]-base.origin))<=4tol,plates.vertices[cap]) || return nothing
    end
    u = normalize(project(X[first(rim)]-a.origin))
    v = cross(t,u)
    phi(p) = atan(dot(v,p),dot(u,p))
    h = dot(t,b.origin-a.origin)
    # Check all vertices against the common radius below. A rim point
    # has support at most (r+2tol)max(0,cos(delta)) in direction d, where
    # delta is its angular distance to d. Test all rim points by
    # checking the two closest angles on the circle.
    angles = sort!([phi(X[i]-a.origin) for i in rim])
    good = Float64[]
    for i in unique!([i for f in faces for i in m.facets[f]])
        p = X[i]-a.origin
        abs(norm(project(p))-r)<=2tol || return nothing
        4tol < dot(t,p) < h-4tol || continue
        x = phi(p)
        k = searchsortedfirst(angles,x)
        left = k==1 ? last(angles)-2pi : angles[k-1]
        right = k>length(angles) ? first(angles)+2pi : angles[k]
        delta = min(x-left,right-x)
        2r*sin(delta/2)^2>8tol && push!(good,x)
    end
    # Require support around the cylinder, beyond any semicircle.
    length(good)>=3 || return nothing
    sort!(good)
    max(first(good)+2pi-last(good),maximum(diff(good))) < pi-8tol/r || return nothing
    return r+2tol
end

# Work on each edge-connected sheet separately. A point shared
# with another sheet cannot change the topology of a through hole.
# Count vertices actually used by the assembled facets after welding.
function closed_handle_faces(m,joint)
    seen = falses(length(m.facets))
    eligible = falses(length(m.facets))
    visited = zeros(Int,length(m.points))
    faces = Int[]
    for seed in eachindex(seen)
        seen[seed] && continue
        seen[seed] = true
        empty!(faces)
        push!(faces,seed)
        closed = true
        vertices = 0
        head = 1
        while head<=length(faces)
            f = faces[head]
            head += 1
            for v in m.facets[f]
                if visited[v]!=seed
                    visited[v] = seed
                    vertices += 1
                end
            end
            for e in m.facet_edges[f]
                g = other_facet(m,e,f)
                if g<=0
                    closed = false
                    continue
                end
                !isnothing(joint) && joint[e] && (closed=false)
                if !seen[g]
                    seen[g] = true
                    push!(faces,g)
                end
            end
        end
        # On a closed triangular sheet 2E = 3F. A through hole needs
        # V - E + F <= 0. This condition alone does not identify it.
        closed && vertices<=length(faces)÷2 || continue
        for f in faces
            eligible[f] = true
        end
    end
    return eligible
end

function drilled_walls!(varying,E,plates,joint=nothing)
    m = E.mesh
    count(v -> length(v)>=6,plates.vertices)>=2 || return
    eligible = closed_handle_faces(m,joint)
    any(eligible) || return
    # Remove the two-dimensional plates, then find each strip by
    # adjacency. The two ends must both belong to planar patches.
    mask = [length(plates.vertices[k])>=6 for k in plates.byface]
    parent = collect(eachindex(mask))
    for (f,g) in m.neighbors
        eligible[f] || continue
        mask[f] || mask[g] || unite!(parent,f,g)
    end
    parts = Dict{Int,Vector{Int}}()
    for f in eachindex(mask)
        eligible[f] && !mask[f] && push!(get!(Vector{Int},parts,find_root(parent,f)),f)
    end
    tol = max(E.resolution,512eps(E.size))
    radii = nothing
    for faces in values(parts)
        length(faces)>=12 || continue
        boundary = Int[]
        for f in faces, e in m.facet_edges[f]
            mask[other_facet(m,e,f)] && push!(boundary,e)
        end
        length(boundary)>=12 || continue
        limit = drilled_wall(m,faces,boundary,plates,mask,tol)
        isnothing(limit) && continue
        isnothing(radii) && (radii=fill(Inf,length(m.edges)))
        for f in faces, e in m.facet_edges[f]
            mask[other_facet(m,e,f)] && continue
            varying[e] = true
            radii[e] = limit
        end
    end
    return radii
end
