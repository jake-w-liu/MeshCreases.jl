# Candidate section normals come from open rims, a planar cap or an
# arc on the border. The latter can survive a cut in a tube. Only a
# fit to the entire sampled wall can accept one of these normals.
function screw_axes(E, planes, tol)
    m = E.mesh
    X = m.points
    axes = Vec3[]
    plate = argmax(length,planes.vertices)
    if length(plate) >= 6
        o = X[first(plate)]
        x = X[argmax(i -> norm(X[i]-o),plate)]-o
        y = argmax(v -> norm(cross(x,v)), [X[i]-o for i in plate])
        t = normalize(cross(x,y))
        all(i -> abs(dot(X[i]-o,t)) <= tol,plate) && push!(axes,t)
    end
    count(n -> n[2] in (BORDER,GAP),m.neighbors) >= 6 || return axes
    ends = SurfaceModels.cap_pairs(E,nothing,tol)
    if length(ends) == 1
        push!(axes,only(ends)[1].axis)
        return axes
    end
    # Search for six consecutive border points in one plane. Prefer
    # a wide arc to a nearly straight, poorly conditioned sample.
    adj = Dict{Int,Vector{Int}}()
    for (e,(_,g)) in enumerate(m.neighbors)
        g in (BORDER,GAP) || continue
        i,j = m.edges[e]
        push!(get!(Vector{Int},adj,i),j)
        push!(get!(Vector{Int},adj,j),i)
    end
    area, axis = tol^2, zero(Vec3)
    for (i,out) in adj, j in out
        point = MVector{6,Vec3}(undef)
        point[1], point[2] = X[i],X[j]
        a,b = i,j
        # A hole can touch a rim at one point. Stop at that fork
        # and let a different unbranched arc supply the plane.
        complete = true
        for k in 3:6
            if length(adj[b]) != 2
                complete = false
                break
            end
            p,q = adj[b]
            a,b = b,p==a ? q : p
            point[k] = X[b]
        end
        complete || continue
        n = cross(point[3]-point[1],point[6]-point[1])
        norm(n) > area || continue
        t = normalize(n)
        all(x -> abs(dot(t,x-point[1])) <= 2tol, point) || continue
        area, axis = norm(n), t
    end
    iszero(axis) || push!(axes,axis)
    return axes
end

# Check the rise, rotation and connectivity of every row. A cut may
# remove triangles, but each generator must still link the two ends.
function screw_wall(E, ids, t, tol)
    m = E.mesh
    X = m.points
    lo,hi = extrema(i -> dot(X[i],t),ids)
    span = hi-lo
    span > 32tol || return nothing
    h = minimum(i -> (z = dot(X[i],t)-lo; z > 4tol ? z : Inf),ids)
    h > 16tol && 1.5 <= span/h <= length(ids)÷6 || return nothing
    steps = round(Int,span/h)
    h = span/steps
    level = zeros(Int,length(X))
    for i in ids
        z = dot(X[i],t)-lo
        row = round(Int,z/h)
        abs(z-row*h) <= 2tol || return nothing
        level[i] = row
    end
    side = falses(length(m.facets))
    used = falses(length(X))
    for (f,(i,j,k)) in enumerate(m.facets)
        if level[i] == level[j] == level[k]
            level[i] in (0,steps) || return nothing
        else
            side[f] = true
            used[i] = used[j] = used[k] = true
        end
    end
    a = [i for i in ids if used[i] && level[i]==0]
    b = [i for i in ids if used[i] && level[i]==steps]
    n = length(a)
    n >= 6 && length(b) == n && count(used) == n*(steps+1) || return nothing
    o = sum(X[a])/n
    u = normalize(SurfaceModels.project(X[first(a)]-o,t))
    v = cross(t,u)
    sort!(a;by=i -> atan(dot(v,X[i]-o),dot(u,X[i]-o)))
    fit = SurfaceModels.ellipse_model(X[a],t,tol)
    isnothing(fit) && return nothing
    o,u,w,r,B,l = fit
    d = B \ l
    center = o - r*(d[1]*u+d[2]*w)
    # A circle admits arbitrary changes of phase. Require a resolvable
    # change of the elliptical quadratic form from one row to the next.
    anisotropy = norm(B - tr(B)*I/2)/norm(B)
    anisotropy*r > 16tol || return nothing
    U = [SurfaceModels.project(X[i]-center,t) for i in a]
    normal(x) = B*Vec2(dot(x,u),dot(x,w))
    winding = 0.0
    limit = E.settings.steepest_turn
    for k in eachindex(U)
        p,q = normal(U[k]),normal(U[mod1(k+1,n)])
        angle = atan(p[1]*q[2]-p[2]*q[1],dot(p,q))
        abs(angle) < limit || return nothing
        winding += abs(angle)
    end
    abs(winding-2pi) < 1e-8 || return nothing

    forward = [Int[] for _ in X]
    for (i,j) in m.edges
        level[i] == level[j] && continue
        p,q = level[i] < level[j] ? (i,j) : (j,i)
        level[q] == level[p]+1 || return nothing
        push!(forward[p],q)
        length(forward[p]) <= 3 || return nothing
    end
    # Propagate a bijection along actual edges. A diagonal may go to
    # either angular neighbor. No side can skip a column or a row.
    function follows(turn)
        row = copy(a)
        column = zeros(Int,length(X))
        column[row] .= 1:n
        for j in 1:steps
            s,c = sincos(j*turn)
            for i in eachindex(row)
                y = center + (j*h)*t + c*U[i] + s*cross(t,U[i])
                out = forward[row[i]]
                k = findfirst(v -> norm(X[v]-y) <= 2tol, out)
                isnothing(k) && return false
                v = out[k]
                column[v] == 0 || return false
                column[v] = i
                row[i] = v
            end
        end
        for (e,(i,j)) in enumerate(m.edges)
            f,g = m.neighbors[e]
            (side[f] || g>0 && side[g]) || continue
            gap = abs(column[i]-column[j])
            gap <= 1 || gap == n-1 || return false
        end
        return true
    end
    # The first band resolves the number of revolutions. Use the far
    # rim to avoid accumulating a rounding error once per band.
    k = argmax(norm.(U))
    x = U[k]
    angle_to(i) = atan(dot(cross(t,x),X[i]-center),dot(x,X[i]-center))
    for i in forward[a[k]]
        initial = angle_to(i)
        s,c = sincos(steps*initial)
        y = center + (steps*h)*t + c*x + s*cross(t,x)
        final = angle_to(argmin(v -> norm(X[v]-y), b))
        turn = initial + rem2pi(final-steps*initial,RoundNearest)/steps
        abs(turn) < limit && abs(sin(turn))*anisotropy*r > 16tol || continue
        follows(turn) && return (;side,h,turn,center)
    end
    return nothing
end

# A short slot may also fit two nearby borders of one patch. Keep a
# ray on the exposed boundary of a verified sweep, with no new mark.
const CUT_SIDE = -2.0

function screw_turns!(turn,E,ids,planes,tol)
    length(ids) >= 18 || return false
    m = E.mesh
    X = m.points
    for t in screw_axes(E,planes,tol)
        wall = screw_wall(E,ids,t,tol)
        isnothing(wall) && continue
        side = wall.side
        for (e,(f,g)) in enumerate(m.neighbors)
            if g <= 0
                side[f] && (turn[e] = CUT_SIDE)
            elseif side[f] && side[g]
                turn[e] = 0.0
            elseif side[f] != side[g]
                # At a cap the side tangent along the screw is
                # h*t + ω*(t × r). Its cross product with the rim
                # direction gives the chord estimate of the jump.
                i,j = m.edges[e]
                r = (X[i]+X[j])/2-wall.center
                along = normalize(X[j]-X[i])
                turn[e] = atan(wall.h,abs(wall.turn*dot(along,r)))
            end
        end
        return true
    end
    return false
end
