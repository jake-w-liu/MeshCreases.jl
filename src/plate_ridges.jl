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
    length(sides) >= 2 || return false
    X = E.mesh.points
    axis = cross(n,m)
    angle = atan(norm(axis),dot(n,m))
    opening = min(angle,pi-angle)
    opening > 0 || return false
    axis = normalize(axis)
    ends = Tuple{Int,Int}[]
    for e in sides
        opening > E.settings.certain*E.roundoff[e] || return false
        abs(E.mesh.turns[e]-angle) <= E.settings.straight*opening || return false
        a,b = E.mesh.edges[e]
        step = dot(X[b]-X[a],axis)
        abs(step) > 2tol || return false
        push!(ends, step > 0 ? (a,b) : (b,a))
    end
    sort!(ends; by = t -> dot(X[first(t)],axis))
    all(i -> ends[i-1][2] == ends[i][1], 2:length(ends)) || return false
    a = X[first(ends)[1]]
    line = normalize(X[last(ends)[2]]-a)
    return all(t -> norm(cross(line,X[t[2]]-a)) <= tol, ends)
end

# Require a complete closed shell of independently sampled plates. Check
# every interface before voting. A cylinder with just two rails on each
# strip has no transverse support, even with many samples along the rails.
function plate_ridges!(exterior,E,planes,fit,other,unresolved)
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
    for ((p,q),run) in sides
        plate_line(E,run,normals[p],normals[q],tol) || return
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
    for e in eachindex(exterior)
        eligible(e) || continue
        if E.flat[e]
            # A fit spanning several *other* faces can extrapolate a
            # jump across the interior of a single supported plate.
            if !E.creases[e] && fit[e] in (:flat,:unresolved)
                exterior[e] = -PLATE_RIDGE
            end
        elseif fit[e] in (:panel,:unresolved,:possible,:quadric)
            # A local cone fit near the apex may use just the outer
            # rails, missing the interior samples farther down the face.
            exterior[e] = PLATE_RIDGE
        end
    end
    return
end
