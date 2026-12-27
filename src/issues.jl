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

function extra_contact(X,a,b)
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
    ids = findall(valid)
    box_pairs(X,view(F,ids),0.0) do i,j
        a,b = minmax(ids[i],ids[j])
        extra_contact(X,F[a],F[b]) && push!(hits,(a,b))
    end
    return (;panels, degenerate_faces=findall(!,valid), disconnected_vertices=split,
            intersections=sort!(hits))
end
