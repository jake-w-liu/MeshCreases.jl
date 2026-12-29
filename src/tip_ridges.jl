# A pointed end of a polygonal vault can have a less pronounced turn
# than the seams between its strips. Look for two independently sampled
# polygonal sections, joined by the same ridges that run toward the tip.
# This supports a ray hypothesis only. For instance, a circular cap whose
# height above the first section is h*max(0,1-r^2/R^2)^3, with R the
# distance to its nearest side, can interpolate the same tip and first
# section with no radial crease.

# Recover the link of the tip directly from its triangles. Each link
# edge must have one exterior triangle across it, outside the fan.
function tip_link(m,tip,incident)
    spokes = Dict{Int,Int}()
    beyond = Dict{NTuple{2,Int},Int}()
    for e in incident[tip]
        is_inner(m,e) || return nothing
        a,b = m.edges[e]
        v = a==tip ? b : a
        haskey(spokes,v) && return nothing
        spokes[v] = e
        for f in m.neighbors[e]
            t = m.facets[f]
            s = side_of(m,f,e)
            w = t[next_side(next_side(s))]
            v < w || continue   # visit each triangle just once
            k = t[s]==tip ? next_side(s) : next_side(next_side(s))
            rim = m.facet_edges[f][k]
            g = other_facet(m,rim,f)
            g>0 && !(tip in m.facets[g]) || return nothing
            haskey(beyond,(v,w)) && return nothing
            beyond[(v,w)] = g
        end
    end
    cycle = SurfaceModels.simplecycle(keys(beyond))
    length(cycle)==length(spokes) && all(v->haskey(spokes,v),cycle) || return nothing
    return (; cycle,spokes,beyond)
end

# Use the area of the entire polygon. Check both its local turns and
# their sum. A star traversed more than once can pass every local test.
function tip_section(X,tip,corners,tol)
    area = zero(Vec3)
    perimeter = 0.
    for i in eachindex(corners)
        p,q = corners[i],corners[mod1(i+1,length(corners))]
        area += cross(X[p]-X[tip],X[q]-X[tip])
        perimeter += norm(X[p]-X[q])
    end
    norm(area)>8tol*perimeter || return nothing
    axis = normalize(area)
    # Use the full width. A band measured from the first corner
    # would change when the same polygon starts at a different vertex.
    lo,hi = extrema(v->dot(X[v]-X[tip],axis),corners)
    hi-lo<=tol && (lo>8tol || hi< -8tol) || return nothing
    total = 0.
    n = length(corners)
    for i in eachindex(corners)
        a,b,c = X[corners[mod1(i-1,n)]],X[corners[i]],X[corners[mod1(i+1,n)]]
        u,v = b-a,c-b
        min(norm(u),norm(v))>8tol || return nothing
        # Check convexity and containment of the projected tip.
        s = dot(axis,cross(u,v))
        s>8tol*max(norm(u),norm(v)) || return nothing
        dot(axis,cross(v,X[tip]-b))>8tol*norm(v) || return nothing
        total += atan(s,dot(u,v)-dot(u,axis)*dot(v,axis))
    end
    pi<total<3pi || return nothing
    return axis
end

# A single chord admits a smooth interpretation. Require samples inside
# each straight side and fit the plane beyond it from the full row of
# exterior triangles. Reject folds or backtracking within that row.
function tip_strip(m,planes,link,tip,side,tol)
    X = m.points
    a,b = X[first(side)],X[last(side)]
    u = normalize(b-a)
    plate = 0
    z = zero(Vec3)
    for i in 2:length(side)
        p,q = side[i-1],side[i]
        dot(X[q]-X[p],u)>8tol && norm(cross(X[q]-a,u))<=tol || return nothing
        f = link.beyond[minmax(p,q)]
        plate==0 && (plate=planes.byface[f])
        planes.byface[f]==plate || return nothing
        for v in m.facets[f]
            (v==p || v==q) && continue
            haskey(link.spokes,v) && return nothing
            z += cross(u,X[v]-a)
        end
    end
    norm(z)>8tol*(length(side)-1) || return nothing
    normal = normalize(z)
    abs(dot(X[tip]-a,normal))>8tol || return nothing
    for i in 2:length(side)
        p,q = side[i-1],side[i]
        for v in m.facets[link.beyond[minmax(p,q)]]
            (v==p || v==q) && continue
            abs(dot(X[v]-a,normal))<=tol || return nothing
            dot(cross(u,X[v]-a),normal)>8tol || return nothing
        end
    end
    return plate,normal
end

# Follow the two exterior planes through the corner. There must be a
# unique outward continuation with a resolved increase in turn.
function tip_anchor(E,planes,tip,link,vertex,incident,left,right,tol)
    m = E.mesh
    X = m.points
    target = link.spokes[vertex]
    m.turns[target]>E.roundoff[target] || return nothing
    pair = minmax(first(left),first(right))
    pair[1]!=pair[2] || return nothing
    chosen = nothing
    for e in incident[vertex]
        f,g = m.neighbors[e]
        g>0 || continue
        minmax(planes.byface[f],planes.byface[g])==pair || continue
        isnothing(chosen) || return nothing
        a,b = m.edges[e]
        w = a==vertex ? b : a
        w!=tip && !haskey(link.spokes,w) || return nothing
        d = X[w]-X[vertex]
        dot(d,X[vertex]-X[tip])>8tol*norm(d) || return nothing
        max(abs(dot(last(left),d)),abs(dot(last(right),d)))<=tol || return nothing
        m.turns[e]-E.roundoff[e]>m.turns[target]+E.roundoff[target] || return nothing
        chosen = (e,w)
    end
    return chosen
end

# The second section need not have the same subdivisions. Follow a
# unique chain of mesh sides strictly increasing along the second chord.
function tip_chord(m,planes,incident,plate,a,b,p,q,tol)
    X = m.points
    span,width = norm(X[b]-X[a]),norm(X[q]-X[p])
    min(span,width)>8tol || return false
    u,v = (X[b]-X[a])/span,(X[q]-X[p])/width
    dot(u,v)>0 && norm(cross(u,v))<=2tol*(1/span+1/width) || return false
    # A branch entering a chord can only be seen in reverse.
    forward = tip_chain(m,planes,incident,plate,p,q,v,width,tol)
    isnothing(forward) && return false
    backward = tip_chain(m,planes,incident,plate,q,p,-v,width,tol)
    return !isnothing(backward) && forward==reverse!(backward)
end

function tip_chain(m,planes,incident,plate,p,q,v,width,tol)
    X = m.points
    i = p
    advance = 0.
    path = [p]
    while i!=q
        next = 0
        for e in incident[i]
            f,g = m.neighbors[e]
            planes.byface[f]==plate || (g>0 && planes.byface[g]==plate) || continue
            k,l = m.edges[e]
            j = k==i ? l : k
            d = X[j]-X[p]
            advance+8tol<dot(v,d)<=width+tol && norm(cross(v,d))<=tol || continue
            iszero(next) || return nothing
            next = j
        end
        iszero(next) && return nothing
        i = next
        advance = dot(v,X[i]-X[p])
        push!(path,i)
    end
    return length(path)>=3 ? path : nothing
end

function tip_fan(E,planes,incident,tip,tol,caps)
    m = E.mesh
    link = tip_link(m,tip,incident)
    isnothing(link) && return nothing
    cycle = link.cycle
    ids = findall(v->!E.flat[link.spokes[v]],cycle)
    corners = cycle[ids]
    n = length(corners)
    n>=3 || return nothing
    axis = tip_section(m.points,tip,corners,tol)
    isnothing(axis) && return nothing
    append!(cycle,cycle[1:first(ids)])
    push!(ids,length(cycle))
    strips = Tuple{Int,Vec3}[]
    for i in 1:n
        ids[i+1]-ids[i]>=2 || return nothing
        strip = tip_strip(m,planes,link,tip,view(cycle,ids[i]:ids[i+1]),tol)
        isnothing(strip) && return nothing
        push!(strips,strip)
    end
    allunique(first.(strips)) || return nothing
    outer = Int[]
    fan = NTuple{2,Int}[]
    for (i,v) in enumerate(corners)
        found = tip_anchor(E,planes,tip,link,v,incident,strips[mod1(i-1,n)],strips[i],tol)
        isnothing(found) && return nothing
        e,w = found
        push!(outer,w)
        push!(fan,(link.spokes[v],e))
    end
    allunique(outer) || return nothing
    lo,hi = extrema(v->dot(m.points[v]-m.points[tip],axis),outer)
    hi-lo<=4tol || return nothing
    for i in 1:n
        j = mod1(i+1,n)
        tip_chord(m,planes,incident,first(strips[i]),corners[i],corners[j],outer[i],outer[j],tol) || return nothing
    end
    if !isnothing(caps)
        fit = tip_cap(E,planes,incident,tip,link,ids,corners,axis,strips,outer,fan,tol)
        if !isnothing(fit)
            push!(caps,(; fan, fit...))
        end
    end
    return fan
end

# One pair of mesh edge indices per corner, in cyclic order. The caller
# must check all anchor rays before applying any proposals from a fan.
function tip_continuations(E,planes,caps=nothing)
    fans = Vector{NTuple{2,Int}}[]
    m = E.mesh
    iszero(E.connection.refused) && iszero(E.connection.joined) || return fans
    any(E.flat) && any(!,E.flat) || return fans
    tol = max(256eps(E.size),4planes.rounding)
    incident = SurfaceModels.incident(m)
    for (tip,edges) in enumerate(incident)
        length(edges)>=6 || continue
        bends = count(e->!E.flat[e],edges)
        3<=bends<=length(edges)÷2 || continue
        fan = tip_fan(E,planes,incident,tip,tol,caps)
        isnothing(fan) || push!(fans,fan)
    end
    return fans
end

# Mesh edge indices and original edge indices need not agree. Require
# a bijection, and read every vote before changing any ray. One fan
# cannot supply the missing support for another on this pass.
function continue_rays!(s,E,fans,weak,caps=(),restored=nothing,wave=Inf,jumps=nothing)
    n = length(E.mesh.edges)
    length(E.parts)==n==length(s.edges) || return
    index = zeros(Int,n)
    seen = falses(n)
    for (i,e) in E.parts
        iszero(index[e]) && !seen[i] || return
        index[e] = i
        seen[i] = true
    end
    pending = BitSet()
    dropped = BitSet()
    guards = BitSet()
    if !isempty(caps)
        for fan in fans, (t,a) in fan
            push!(guards,t,a)
        end
        for cap in caps, (_,rail) in cap.tracks
            push!(guards,rail)
        end
    end
    for fan in fans
        # All normal sections must clear the cutoff, even at the
        # smallest radius allowed by the coordinates. Allow for
        # rounding in the interval endpoints and the scaled wavelength.
        k = findfirst(c->c.fan===fan && c.lower>ALLOWANCE*wave+8eps(c.lower),caps)
        if !isnothing(k) && !isnothing(restored) &&
           supported_tracks(s,E,index,caps[k],restored,weak,jumps)
            for (target,anchor) in fan
                push!(pending,index[target],index[anchor])
            end
            cap_ends!(dropped,s,E.mesh,index,caps[k],restored,guards,true)
            continue
        end
        supported = true
        for (target,anchor) in fan
            i = index[target]
            # Use the measured cap radius in place of an unresolved
            # local radius only on an independently supported ridge.
            resolved = !isnothing(k) && s.reason[i]===:wave && s.decision[index[anchor]]===:crease
            eligible = s.decision[i]===:undecided && (resolved || s.reason[i] in (:facets,:weak,:hidden))
            if !s.ray[index[anchor]] || s.ruling[i] ||
               !(E.mesh.turns[target]>ALLOWANCE*weak) || (!s.ray[i] && !eligible)
                supported = false
                break
            end
        end
        supported || continue
        for (target,_) in fan
            push!(pending,index[target])
        end
        if !isnothing(k) && !isnothing(restored)
            cap_ends!(dropped,s,E.mesh,index,caps[k],restored,guards)
        end
    end
    for i in dropped
        s.ray[i] = false
    end
    for i in pending
        s.ray[i] = true
    end
    return
end
