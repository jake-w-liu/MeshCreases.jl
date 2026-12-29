# A cylindrical strip has straight generators. Perpendicular to them,
# the three sampled chords below the pole must lie on one circle tangent
# there. A faceted cap can have exactly these samples too. This model
# supplies a ray hypothesis only and never resolves a physical label.

# Each corner of the polygon must lead to a unique corner on the next
# section, along the common boundary of the two adjacent plates.
function cap_rails(E,planes,incident,corners,plates)
    m = E.mesh
    rails = Int[]
    for (i,v) in enumerate(corners)
        pair = minmax(plates[mod1(i-1,length(plates))],plates[i])
        rail = 0
        for e in incident[v]
            f,g = m.neighbors[e]
            g>0 || continue
            minmax(planes.byface[f],planes.byface[g])==pair || continue
            iszero(rail) && m.turns[e]>E.roundoff[e] || return nothing
            rail = e
        end
        iszero(rail) && return nothing
        push!(rails,rail)
    end
    return rails
end

# Follow one triangular strip from rail to rail. Each triangle advances
# exactly one of its two rows. This recovers the order of the opposite
# row even with unequal subdivisions and arbitrary diagonal choices.
function cap_strip(E,planes,plate,left,right,near)
    m = E.mesh
    n = length(planes.vertices[plate])
    n>=length(near)+3 || return nothing
    e = left
    f,g = m.neighbors[e]
    f = planes.byface[f]==plate ? f : g
    u,v = m.edges[e]
    far = [u==first(near) ? v : u]
    seen = Set(near)
    first(far) in seen && return nothing
    push!(seen,first(far))
    inner,outer = Int[],Int[]
    i = 1
    # A strip with no interior sites has n-2 triangles.
    for step in 1:n-2
        f>0 && planes.byface[f]==plate || return nothing
        s = side_of(m,f,e)
        a,b = next_side(s),next_side(next_side(s))
        t = m.facets[f]
        minmax(t[s],t[a])==minmax(near[i],last(far)) || return nothing
        w = t[b]
        # p joins the current near site to w, q the far site to w.
        p,q = m.facet_edges[f][b],m.facet_edges[f][a]
        if t[s]!=near[i]
            p,q = q,p
        end
        if i<length(near) && w==near[i+1]
            push!(inner,p)
            i += 1
            e = q
        else
            w in seen && return nothing
            push!(seen,w)
            push!(far,w)
            push!(outer,q)
            e = p
        end
        if e==right
            step==n-2 && i==length(near) && length(seen)==n || return nothing
            return (; inner,outer,far)
        end
        E.flat[e] || return nothing
        f = other_facet(m,e,f)
    end
    return nothing
end

# A station must be a resolved convex bend along the complete chord.
# The same new plate must be visible beyond every one of its sides.
function cap_beyond(E,planes,plate,edges)
    m = E.mesh
    found = 0
    for e in edges
        f,g = m.neighbors[e]
        g>0 && m.turns[e]>E.roundoff[e] || return nothing
        p,q = planes.byface[f],planes.byface[g]
        p!=q && (p==plate || q==plate) || return nothing
        other = p==plate ? q : p
        iszero(found) || found==other || return nothing
        found = other
    end
    return iszero(found) ? nothing : found
end

# In projected coordinates the pole is (0,0), the center is (0,R)
# and h measures depth into the cap. Intersect the intervals given by
# abs(hypot(r,R-h)-R) <= tol at all sites. Factoring h^2-tol^2
# avoids squaring lengths or subtracting two nearly equal radii.
function cap_circle(X,pole,axis,inward,rows,tol)
    row = first(rows)
    outward = normalize(cross(X[last(row)]-X[first(row)],axis))
    along = cross(axis,outward)
    lower,upper = 0.,Inf
    previous = 0.
    rmin,rmax = Inf,-Inf
    for sites in rows
        rmin,rmax = Inf,-Inf
        for (i,v) in enumerate(sites)
            i==1 || dot(X[v]-X[sites[i-1]],along)>8tol || return nothing
            d = X[v]-pole
            h,r = dot(d,inward),dot(d,outward)
            r>previous+8tol && h>8tol || return nothing
            rmin,rmax = min(rmin,r),max(rmax,r)
            lower = max(lower,(h-tol)/2 + (r/2)*(r/(h+tol)))
            upper = min(upper,(h+tol)/2 + (r/2)*(r/(h-tol)))
        end
        rmax-rmin<=tol || return nothing
        previous = rmax
    end
    isfinite(upper) && upper-lower>8eps(upper) || return nothing
    # Every feasible radius must keep the stations before the equator.
    # A fit to the deepest station alone can miss the common interval.
    depth = maximum(v->dot(X[v]-pole,inward),last(rows))
    depth+8tol<lower || return nothing
    return (; radius=lower+(upper-lower)/2, lower)
end

# At each corner the inward ridge must be the unique straightest
# continuation. The line repair considers only local crease candidates.
# Here a proposed ridge competes with every nonflat side at the corner.
function cap_direction(E,incident,v,source,target)
    m = E.mesh
    direction(e) = normalize(m.points[sum(m.edges[e])-v]-m.points[v])
    inward = -direction(source)
    best = E.settings.alignment
    for e in incident[v]
        (e==source || e==target || E.flat[e]) && continue
        best = max(best,dot(inward,direction(e)))
    end
    return dot(inward,direction(target))>best+TIE
end

function cap_tracks(E,incident,corners,outer,fan,third)
    m = E.mesh
    tracks = NTuple{2,Int}[]
    for (i,(spoke,anchor)) in enumerate(fan)
        rail = third[i]
        if !(m.turns[rail]-E.roundoff[rail]>m.turns[anchor]+E.roundoff[anchor] &&
             cap_direction(E,incident,outer[i],rail,anchor) &&
             cap_direction(E,incident,corners[i],anchor,spoke))
            return empty!(tracks)
        end
        push!(tracks,(anchor,rail))
    end
    return tracks
end

function tip_cap(E,planes,incident,tip,link,ids,corners,axis,strips,outer,fan,tol)
    X = E.mesh.points
    pole = X[tip]
    n = length(corners)
    near = [link.cycle[ids[i]:ids[i+1]] for i in 1:n]
    middle,far = Vector{Int}[],Vector{Int}[]
    rims,second = Vector{Int}[],Vector{Int}[]
    plates = first.(strips)
    rails = cap_rails(E,planes,incident,corners,plates)
    isnothing(rails) && return nothing
    beyond = Int[]
    for i in 1:n
        j = mod1(i+1,n)
        band = cap_strip(E,planes,plates[i],rails[i],rails[j],near[i])
        isnothing(band) && return nothing
        first(band.far)==outer[i] && last(band.far)==outer[j] || return nothing
        isnothing(cap_beyond(E,planes,plates[i],band.inner)) && return nothing
        p = cap_beyond(E,planes,plates[i],band.outer)
        isnothing(p) && return nothing
        push!(beyond,p)
        push!(middle,band.far)
        push!(rims,band.inner)
        push!(second,band.outer)
    end
    allunique(vcat(plates,beyond)) || return nothing
    rails = cap_rails(E,planes,incident,outer,beyond)
    isnothing(rails) && return nothing
    for i in 1:n
        j = mod1(i+1,n)
        band = cap_strip(E,planes,beyond[i],rails[i],rails[j],middle[i])
        isnothing(band) && return nothing
        band.inner==second[i] || return nothing
        push!(far,band.far)
    end
    # The cycle fixes the sign of the outward normals. Depth increases
    # toward the sections independently of the cycle's winding.
    inward = dot(X[first(corners)]-pole,axis)>0 ? axis : -axis
    previous = 0.
    for ring in (near,middle,far)
        lo,hi = extrema(v->dot(X[v]-pole,inward),Iterators.flatten(ring))
        hi-lo<=tol && lo>previous+8tol || return nothing
        previous = hi
    end
    radius,lower = Inf,Inf
    for rows in zip(near,middle,far)
        r = cap_circle(X,pole,axis,inward,rows,tol)
        isnothing(r) && return nothing
        radius = min(radius,r.radius)
        lower = min(lower,r.lower)
    end
    tracks = cap_tracks(E,incident,corners,outer,fan,rails)
    return (; radius,lower,rims,tracks,second)
end

const CircularCap = NamedTuple{(:fan,:radius,:lower,:rims,:tracks,:second),
    Tuple{Vector{NTuple{2,Int}},Float64,Float64,Vector{Vector{Int}},
          Vector{NTuple{2,Int}},Vector{Vector{Int}}}}

function circular_caps(E,planes)
    caps = CircularCap[]
    tip_continuations(E,planes,caps)
    return caps
end

# A spoke and the next side may both have been lost. Recover the
# two intervals together only if all the third intervals have their
# own local support. Restored rays cannot supply that evidence.
# A quadric on each flank can establish the jump independently of
# the facet vote. The angle is the smaller of the two endpoint
# jumps. Require the signed excess to agree even after fit error.
function supported_tracks(s,E,index,cap,restored,weak,jumps=nothing)
    isempty(cap.tracks) && return false
    for (k,(anchor,rail)) in enumerate(cap.tracks)
        i = index[rail]
        if !E.creases[rail]
            cutoff = ALLOWANCE*weak+E.roundoff[rail]
            if isnothing(jumps) || !isfinite(jumps[rail]) || !(jumps[rail]>cutoff) ||
               !(E.excess[rail]-E.errors[rail]>cutoff)
                return false
            end
        end
        if !iszero(restored[rail]) || !s.ray[i] || s.ruling[i] ||
           !(s.reason[i] in (:none,:facets,:hidden,:weak))
            return false
        end
        for e in (first(cap.fan[k]),anchor)
            j = index[e]
            if s.ruling[j] || !(E.mesh.turns[e]-E.roundoff[e]>ALLOWANCE*weak)
                return false
            end
            if !s.ray[j] && !(s.decision[j]===:undecided && s.reason[j] in (:weak,:hidden,:facets,:wave))
                return false
            end
        end
    end
    return true
end

# A line can initially be extended along a ring when the inward
# ridge is missing. Only reconsider an open branch grown
# from the same corner. Leave the whole path alone at a junction or
# where it meets another ridge, a marked edge or a second corner.
function cap_ends!(dropped,s,m,index,cap,restored,guards,extended=false)
    degree = zeros(Int,length(m.points))
    for (e,(a,b)) in enumerate(m.edges)
        if s.ray[index[e]]
            degree[a] += 1
            degree[b] += 1
        end
    end
    path = Int[]
    function branch(pair,rim)
        spoke,anchor = pair
        s.ray[index[anchor]] || return
        extended || s.decision[index[anchor]]===:crease || return
        a,b = m.edges[spoke]
        v = a in m.edges[anchor] ? a : b
        degree[v]==2+s.ray[index[spoke]] || return
        empty!(path)
        for e in rim
            i = index[e]
            if !s.ray[i]
                degree[v]==1 && union!(dropped,path)
                return
            end
            restored[e]==v && !(e in guards) || return
            !s.ruling[i] && s.decision[i]===:undecided && s.reason[i]===:weak || return
            u,w = m.edges[e]
            v = u==v ? w : u
            degree[v]<=2 || return
            push!(path,i)
        end
    end
    function check(fan,rims)
        for (k,rim) in enumerate(rims)
            branch(fan[k],rim)
            branch(fan[mod1(k+1,length(rims))],Iterators.reverse(rim))
        end
    end
    check(cap.fan,cap.rims)
    extended && check(cap.tracks,cap.second)
    return
end
