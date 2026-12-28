# A planar annulus gives a rotation axis even when sampling around
# the rims is nonuniform. A cap finder seeking a single rim misses
# these faces. Check both concentric circles before using their axis.
function annulus_axis(m, planes, tol)
    boundary = [Int[] for _ in planes.vertices]
    for (e,(f,g)) in enumerate(m.neighbors)
        a,b = planes.byface[f],planes.byface[g]
        a == b && continue
        push!(boundary[a],e)
        push!(boundary[b],e)
    end
    best = nothing
    for (i,edges) in enumerate(boundary)
        length(edges) >= 12 || continue
        loops = band_rims(m,edges)
        isnothing(loops) && continue
        a,b = map(r -> band_circle(m,r,tol),loops)
        (isnothing(a) || isnothing(b)) && continue
        norm(a.origin-b.origin) <= 2tol || continue
        min(a.r,b.r)*norm(cross(a.axis,b.axis)) <= 4tol || continue
        abs(a.r-b.r) > 16tol || continue
        rim = a.r > b.r ? a : b
        all(j -> abs(dot(m.points[j]-rim.origin,rim.axis)) <= 2tol,planes.vertices[i]) || continue
        if isnothing(best) || rim.r > best.r
            best = rim
        end
    end
    return best
end

# In the meridian plane require a closed chain of axial and radial
# runs. A single oblique run between two such runs may represent
# a chamfer. When only its two ends are sampled a rounded transition
# is also possible. Never promote the estimated ray to a mark.
const ANNULAR_ELBOW = -8.0
const ANNULAR_BEVEL = -9.0
const ANNULAR_SPAN = -10.0

function annular_corners(P, tol)
    n = length(P)
    bends = Int[]
    for i in eachindex(P)
        a,b,c = P[mod1(i-1,n)],P[i],P[mod1(i+1,n)]
        norm(a-c) > 16tol || return nothing
        h = norm(cross(b-a,c-a))/norm(c-a)
        if h > 8tol
            push!(bends,i)
        elseif h > 2tol || dot(b-a,c-b) <= 0
            return nothing
        end
    end
    k = length(bends)
    k >= 4 || return nothing
    kind = zeros(Int,k)
    legs = Vec3[]
    for (j,i) in enumerate(bends)
        last = j < k ? bends[j+1] : n+bends[1]
        u = P[mod1(last,n)]-P[i]
        push!(legs,u)
        # Require every sample to lie on the whole run in order.
        l = norm(u)
        l > 16tol || return nothing
        before = 0.
        for v in i+1:last-1
            x = P[mod1(v,n)]-P[i]
            norm(cross(x,u)) <= 2tol*l || return nothing
            t = dot(x,u)
            before < t < l*l || return nothing
            before = t
        end
        small,large = minmax(abs(u[1]),abs(u[2]))
        if small <= 2tol
            axis = abs(u[1]) == large ? 1 : 2
            kind[j] = u[axis] > 0 ? axis : -axis
        elseif small <= 8tol
            return nothing
        end
    end
    all(t -> t in kind,(-2,-1,1,2)) || return nothing
    at = zeros(n)
    elbows = 0
    for (j,i) in enumerate(bends)
        a,b = mod1(j-1,k),mod1(j+1,k)
        if iszero(kind[j])
            # The oblique run must progress in the directions of
            # the adjacent runs, including on a ramp between steps.
            kind[a]*kind[b] != 0 || return nothing
            min(dot(legs[j],legs[a]),dot(legs[j],legs[b])) > 0 || return nothing
            at[i] = at[bends[b]] = ANNULAR_BEVEL
        elseif !iszero(kind[a])
            abs(kind[a]) != abs(kind[j]) || return nothing
            at[i] = ANNULAR_ELBOW
            elbows += 1
        end
    end
    return elbows > 0 ? at : nothing
end

function annular_turns!(turn, E, ids, planes, tol)
    m = E.mesh
    length(ids)+length(m.facets) == length(m.edges) || return false
    all(p -> p[2] > 0,m.neighbors) || return false
    rim = annulus_axis(m,planes,tol)
    isnothing(rim) && return false
    axis,center = rim.axis,rim.origin
    Y = zeros(Vec3,length(m.points))
    B = similar(Y)
    for i in ids
        x = m.points[i]-center
        B[i] = SurfaceModels.project(x,axis)
        norm(B[i]) > 32tol || return false
        Y[i] = Vec3(dot(x,axis),norm(B[i]),0.)
    end
    graph = profile_chain(m,Y,ids,axis,center,tol,true; minimum_sites=4)
    isnothing(graph) && return false
    graph.closed || return false
    at = annular_corners(graph.section[graph.order],tol)
    isnothing(at) && return false
    for (i,j) in m.edges
        dot(B[i],B[j]) > cos(E.settings.steepest_turn)*norm(B[i])*norm(B[j]) || return false
    end
    angle = zeros(length(graph.section))
    angle[graph.order] .= at
    for (e,(i,j)) in enumerate(m.edges)
        a,b = graph.label[i],graph.label[j]
        turn[e] = a==b && !iszero(angle[a]) ? angle[a] : ANNULAR_SPAN
    end
    return true
end
