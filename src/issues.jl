# Join incident faces at a vertex only across an edge containing it.
# Each node in this graph represents one corner of a valid input face.
function disconnected_vertices(F, panels, valid)
    parent = collect(1:3length(F))
    first_pair = fill((0,0),length(panels.edges))
    for f in eachindex(F)
        valid[f] || continue
        for k in 1:3
            a,b = k,next_side(k)
            e = panels.sides[f][k]
            if F[f][a] > F[f][b]
                a,b = b,a
            end
            u,v = 3(f-1)+a,3(f-1)+b
            p,q = first_pair[e]
            if iszero(p)
                first_pair[e] = (u,v)
            else
                unite!(parent,p,u)
                unite!(parent,q,v)
            end
        end
    end
    component = zeros(Int,length(panels.vertex))
    split = falses(length(component))
    for f in eachindex(F)
        valid[f] || continue
        for k in 1:3
            v = F[f][k]
            r = find_root(parent,3(f-1)+k)
            split[v] |= component[v] != 0 && component[v] != r
            component[v] = r
        end
    end
    return findall(split)
end

# On integer coordinates compare projected intervals directly. No
# length, unit vector, or floating-point distance enters this test.
function separates(u, P, Q, ::Nothing)
    a,b,c = dot(u,P[1]),dot(u,P[2]),dot(u,P[3])
    d,e,f = dot(u,Q[1]),dot(u,Q[2]),dot(u,Q[3])
    return min(a,b,c)>max(d,e,f) || min(d,e,f)>max(a,b,c)
end

# A strict intersection reaches the relative interior of each face.
# An axis perpendicular to both faces gives a point for each projection.
# Except for this case the open projection intervals must overlap.
function separates(u, P, Q, ::Val{:interior})
    a,b,c = dot(u,P[1]),dot(u,P[2]),dot(u,P[3])
    d,e,f = dot(u,Q[1]),dot(u,Q[2]),dot(u,Q[3])
    a == b == c == d == e == f && return false
    return min(a,b,c)>=max(d,e,f) || min(d,e,f)>=max(a,b,c)
end

function extra_contact(X,a,b; interior=false)
    shared = count(i -> i in b,a)
    shared == 3 && return true
    if shared == 2
        i = findfirst(v -> !(v in b),a)
        j = findfirst(v -> !(v in a),b)
        v = next_side(i)
        return panel_kind(X[a[v]],X[a[next_side(v)]],X[a[i]],X[b[j]]) === :overlap
    end
    p,q,r,s,t,u = integer_frame(X[a[1]],X[a[2]],X[a[3]],X[b[1]],X[b[2]],X[b[3]])
    P,Q = (p,q,r),(s,t,u)
    interior && return possible_contact(P,Q,Val(:interior))
    shared == 0 && return possible_contact(P,Q,nothing)
    # Starting at the common vertex, an intersection beyond that
    # vertex must reach the opposite edge of at least one triangle.
    v = a[findfirst(i -> i in b,a)]
    function opposite(T,f)
        i = next_side(findfirst(==(v),f))
        j = next_side(i)
        return (T[i],T[j],T[j])
    end
    return possible_contact(opposite(P,a),Q,nothing) ||
           possible_contact(P,opposite(Q,b),nothing)
end

"""
    mesh_issues(points, triangles)

Check the stored panels before interpreting a mesh as a conforming
surface. The result contains

- `panels`, the result of [`facet_edges`](@ref). Check `panels.kind`
  for nonmanifold sides (`:junction`) and open boundaries (`:boundary`).
- `degenerate_faces`, the input indices of zero-area triangles.
- `disconnected_vertices`, the representative point numbers at which
  the incident nondegenerate triangles form more than one fan.
- `intersections`, pairs of input triangle numbers whose intersection
  extends beyond a shared vertex or whole shared side. This includes
  duplicates, hanging nodes and contacts between unconnected triangles.
- `interior_intersections`, the subset of those pairs with a common
  point strictly inside both triangles. This includes crossing sheets
  and coplanar overlaps of positive area, including duplicates.

Coordinates are compared after conversion to Float64, with equal vertices
identified. Degenerate triangles are excluded from both the fan and pair
tests. The pair test uses exact predicates on candidate pairs from a
bounding-box tree. Its time and output can be quadratic for overlapping
meshes. It is optional and makes no changes to the input. It does not
check winding, enclosed volume, clearance, or the intended physical shape.
"""
function mesh_issues(points, triangles)
    X,raw = check_mesh(points,triangles)
    valid = falses(length(raw))
    panels = panel_incidence(X,raw,valid)
    F = [map(v -> panels.vertex[v], f) for f in raw]
    split = disconnected_vertices(F,panels,valid)
    hits = Tuple{Int,Int}[]
    interiors = Tuple{Int,Int}[]
    ids = findall(valid)
    box_pairs(X,view(F,ids),0.0) do i,j
        a,b = minmax(ids[i],ids[j])
        extra_contact(X,F[a],F[b]) || return
        push!(hits,(a,b))
        extra_contact(X,F[a],F[b];interior=true) && push!(interiors,(a,b))
    end
    return (;panels, degenerate_faces=findall(!,valid), disconnected_vertices=split,
            intersections=sort!(hits), interior_intersections=sort!(interiors))
end

# As in half_planes, the outer thousandth of a facet is a rim for
# deciding which walls meet. Remove that fraction of each altitude by
# shifting the supporting lines inward. The common denominator cancels.
# mesh_issues still reports every contact, including points on the rim.
function crosses_cores(X,a,b,rounded=false)
    p,q,r,s,t,u = integer_frame(X[a[1]],X[a[2]],X[a[3]],X[b[1]],X[b[2]],X[b[3]])
    core(T) = map(v -> 997v + sum(T),T)
    P,Q = core((p,q,r)),core((s,t,u))
    possible_contact(P,Q,Val(:interior)) && return true
    rounded && any(v -> v in b,a) || return false
    # A common vertex fixes the plane offset. With the normals
    # parallel to within 2^-42 radians, project both
    # cores along a common well-conditioned coordinate direction.
    # Retain strict overlap in this projection. A shared edge or
    # two disjoint patches with a narrow gap do not suffice.
    n,m = cross(q-p,r-p),cross(t-s,u-s)
    h = cross(n,m)
    rhs = dot(n,n)*dot(m,m)
    !iszero(rhs) && (dot(h,h) << 84) <= rhs || return false
    k = argmax(abs.(n.*m))
    project(v) = Base.setindex(v,BigInt(0),k)
    return possible_contact(map(project,P),map(project,Q),Val(:interior))
end

# A closed shell can carry a consistent exterior even at a common
# wall triangulated differently on its two sides. Test each connected
# component of the working mesh separately. Sharing a corner with an
# open sheet does not make a solid open.
function open_panels(b, count)
    m = b.mesh
    open = falses(count)
    all(z -> z[2] > 0, m.neighbors) && return open
    parent = collect(eachindex(m.facets))
    for (f,g) in m.neighbors
        g > 0 && unite!(parent,f,g)
    end
    loose = falses(length(parent))
    for f in eachindex(parent)
        if any(e -> m.neighbors[e][2] <= 0, m.facet_edges[f])
            loose[find_root(parent,f)] = true
        end
    end
    for (f,j) in enumerate(b.connection.facet)
        open[j] |= loose[find_root(parent,f)]
    end
    return open
end

# A repeated panel can differ at any of its corners through roundoff.
# A near copy alone must not switch the neighboring open fan to the
# crossed-wall rule. Retain exact contact reports and check every other
# crossing. The squared displacement limit is 2^-84 times the smaller
# squared minimum altitude. Each matching corner is then unique.
function repeated_panel(X,a,b)
    p,q,r,s,t,u = integer_frame(X[a[1]],X[a[2]],X[a[3]],X[b[1]],X[b[2]],X[b[3]])
    function limit(i,j,k)
        x,y,z = j-i,k-i,k-j
        n = cross(x,y)
        width = max(dot(x,x),dot(y,y),dot(z,z))
        return div(dot(n,n),width) >> 84
    end
    bound = min(limit(p,q,r),limit(s,t,u))
    near(v,w) = dot(v-w,v-w) <= bound
    return all(v -> any(w -> near(v,w),(s,t,u)),(p,q,r))
end

# Only inspect panels already implicated by the contact search.
function crossed_vertices(X,F,contact)
    crossed = falses(length(X))
    ids = findall(contact)
    box_pairs(X,view(F,ids),0.0) do i,j
        a,b = F[ids[i]],F[ids[j]]
        all(v -> crossed[v],a) && all(v -> crossed[v],b) && return
        crosses_cores(X,a,b,true) || return
        repeated_panel(X,a,b) && return
        for v in (a...,b...)
            crossed[v] = true
        end
    end
    return crossed
end
