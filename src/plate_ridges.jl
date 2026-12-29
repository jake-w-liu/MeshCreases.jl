# A sample strictly inside a polygon on the exact boundary of a convex
# solid forces a supporting plane through that polygon. Two such planes
# support their common ridge, even if the first few rows of triangles
# near a corner are too short to identify either wall. With measured
# positions a rounded transition is possible. This vote is for rays only.
const PLATE_RIDGE = Int8(4)

# Bound the projection of every stored point by traversing the boxes.
# A box wholly behind this plane needs no individual vertex checks.
function behind_plate(tree, order, X, i, center, normal, tol)
    t = tree[i]
    far = ifelse.(normal .>= 0, t.box.hi, t.box.lo)
    dot(far-center, normal) <= tol && return true
    if iszero(t.left)
        return all(k -> dot(X[order[k]]-center,normal) <= tol, t.lo:t.hi)
    end
    return behind_plate(tree,order,X,t.left,center,normal,tol) &&
           behind_plate(tree,order,X,t.right,center,normal,tol)
end

# Multiple disjoint or doubling-back contacts cannot support one line.
function plate_line(E, sides, n, m, tol)
    isempty(sides) && return nothing
    X = E.mesh.points
    axis = cross(n,m)
    angle = atan(norm(axis),dot(n,m))
    opening = min(angle,pi-angle)
    opening > 0 || return nothing
    axis = normalize(axis)
    ends = Tuple{Int,Int}[]
    for e in sides
        opening > E.settings.certain*E.roundoff[e] || return nothing
        abs(E.mesh.turns[e]-angle) <= E.settings.straight*opening || return nothing
        a,b = E.mesh.edges[e]
        step = dot(X[b]-X[a],axis)
        abs(step) > 2tol || return nothing
        push!(ends, step > 0 ? (a,b) : (b,a))
    end
    sort!(ends; by = t -> dot(X[first(t)],axis))
    all(i -> ends[i-1][2] == ends[i][1], 2:length(ends)) || return nothing
    a = X[first(ends)[1]]
    line = normalize(X[last(ends)[2]]-a)
    all(t -> norm(cross(line,X[t[2]]-a)) <= tol, ends) || return nothing
    return first(ends)[1],last(ends)[2]
end

# A taper can be sampled only on the lines from a tip to a ring of
# corners. Rounding the tip to a cone can then leave every sample
# fixed, even if each plate has interior samples nearer the base.
# Measure progress toward the base across the whole fan. The opposite
# vertex of one incident triangle can be far outside the tested row.
function unsupported_tip!(unsupported,E,planes,normals,apex,runs,tol)
    length(runs)>=3 || return
    m = E.mesh
    X = m.points
    A = X[apex]
    rays = Set{Int}()
    faces = Dict{Int,Vector{Int}}()
    for (b,p,q,_) in runs
        b in rays && return
        push!(rays,b)
        push!(get!(Vector{Int},faces,p),b)
        push!(get!(Vector{Int},faces,q),b)
    end
    all(v -> length(v)==2,values(faces)) || return

    # Cut the fan perpendicular to its oriented area vector. If the
    # outer corners are coplanar this recovers the base normal. They
    # need not be coplanar: stop at the first corner in this direction.
    axis = zero(Vec3)
    span = 0.
    for (p,(a,b)) in faces
        u,v = X[a]-A,X[b]-A
        n = cross(u,v)
        width = max(norm(u),norm(v))
        abs(dot(n,normals[p])) > 4tol*width || return
        axis += dot(n,normals[p])>0 ? n : -n
        span = max(span,width)
    end
    norm(axis)>4tol*span || return
    direction = normalize(axis)
    # The face normals point out of a closed shell. All rays must
    # advance inward. Do not infer a section past a reversal.
    depth(i) = dot(direction, A-X[i])
    start = minimum(depth,rays)
    start > 4tol || return
    for (p,(a,b)) in faces
        u,v = X[a]-A,X[b]-A
        normal = normalize(cross(u,v))
        left,right = normalize(cross(normal,u)),normalize(cross(v,normal))
        base = normalize(cross(normal,v-u))
        for i in planes.vertices[p]
            z = X[i]-A
            s = depth(i)
            # Check the triangle in its own plane, independently of
            # the angle between its far side and the cutting plane.
            s >= -tol && abs(dot(z,normal)) <= tol || return
            dot(z-u,base) >= -tol || return
            distance = min(dot(z,left),dot(z,right))
            distance >= -tol || return
            distance>tol && (start=min(start,s))
        end
    end
    for (_,_,_,run) in runs, e in run
        i,j = m.edges[e]
        max(depth(i),depth(j))+tol<start && push!(unsupported,e)
    end
end

# Require a complete closed shell of independently sampled plates. Check
# every interface before voting. A cylinder with just two rails on each
# strip has no transverse support, even with many samples along the rails.
function plate_ridges!(exterior,unsupported,E,planes,fit,other,unresolved)
    m = E.mesh
    X = m.points
    n = length(planes.vertices)
    n >= 4 && length(X)+length(m.facets)==length(m.edges)+2 || return
    iszero(E.connection.joined) && iszero(E.connection.refused) || return
    eligible(e) = iszero(exterior[e]) && !other[e] && !unresolved[e]
    any(e -> !E.flat[e] && eligible(e), eachindex(m.edges)) || return
    byface = planes.byface
    sides = Dict{Tuple{Int,Int},Vector{Int}}()
    inside = trues(length(X))
    parent = collect(1:n)
    for (e,(f,g)) in enumerate(m.neighbors)
        g > 0 || return
        E.flat[e] && continue
        p,q = minmax(byface[f],byface[g])
        p != q && m.turns[e] > 0 || return
        unite!(parent,p,q)
        push!(get!(Vector{Int},sides,(p,q)),e)
        a,b = m.edges[e]
        inside[a] = inside[b] = false
    end
    all(i -> find_root(parent,i)==1, 1:n) || return

    # Use the total oriented area for a second estimate of the plane
    # normal. A projected fan with a collapsed triangle cannot supply
    # independent support for the plate.
    tol = max(256eps(E.size),4planes.rounding)
    normals = fill(zero(Vec3),n)
    for (f,t) in enumerate(m.facets)
        normals[byface[f]] += area_vector(X,t)
    end
    all(v -> norm(v)>0,normals) || return
    map!(normalize,normals,normals)
    for (f,t) in enumerate(m.facets)
        h = dot(normals[byface[f]],area_vector(X,t))
        h > 0 || return
        if h <= 2tol*longest_side(X,t)
            for v in t
                inside[v] = false
            end
        end
    end
    Fan = Vector{Tuple{Int,Int,Int,Vector{Int}}}
    fans = Dict{Int,Fan}()
    repeated = true
    for ((p,q),run) in sides
        repeated &= length(run) >= 2
        ends = plate_line(E,run,normals[p],normals[q],tol)
        isnothing(ends) && return
        a,b = ends
        push!(get!(Fan,fans,a),(b,p,q,run))
        push!(get!(Fan,fans,b),(a,p,q,run))
    end
    boxes = [PanelBox(v,v) for v in X]
    order = collect(eachindex(X))
    tree = BoxNode[]
    root = split_boxes!(tree,boxes,order,1,length(order))
    for (i,ids) in enumerate(planes.vertices)
        any(v -> inside[v], ids) || return
        center = sum(v -> X[v],ids)/length(ids)
        u = normals[i]
        all(v -> abs(dot(X[v]-center,u)) <= tol,ids) || return
        behind_plate(tree,order,X,root,center,u,tol) || return
    end
    for (a,runs) in fans
        unsupported_tip!(unsupported,E,planes,normals,a,runs,tol)
    end
    # A sample in the interior of a plane can be far below a tip.
    # If the shell has incomplete line sampling, withhold votes on
    # the ridges of each such plane. Other planes can still supply
    # independent support for their common, subdivided line.
    blocked = falses(n)
    if !repeated
        for e in unsupported
            f,g = m.neighbors[e]
            blocked[byface[f]] = blocked[byface[g]] = true
        end
    end
    for ((p,q),run) in sides
        length(run)>=2 && !blocked[p] && !blocked[q] || continue
        for e in run
            if eligible(e) && fit[e] in (:panel,:unresolved,:possible,:quadric)
                exterior[e] = PLATE_RIDGE
            end
        end
    end
    # Suppressing a ray inside a plate needs the complete shell. A
    # sparse boundary can leave an alternative continuation unresolved.
    repeated || return
    for e in eachindex(exterior)
        if eligible(e) && E.flat[e] && !E.creases[e] && fit[e] in (:flat,:unresolved)
            exterior[e] = -PLATE_RIDGE
        end
    end
    return
end
