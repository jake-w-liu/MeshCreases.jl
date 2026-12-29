# Spatial search for component grouping and intersections away from
# shared sides. A box is closed, so touching panels are candidates too.
struct PanelBox
    lo::Vec3
    hi::Vec3
end
function panel_box(X, f, gap)
    a, b, c = X[f[1]], X[f[2]], X[f[3]]
    lo, hi = min.(a,b,c), max.(a,b,c)
    # The padded distance can be finite when the unscaled span overflows.
    span = maximum(hi-lo)
    pad = isfinite(span) ? gap * span : maximum(gap*hi - gap*lo)
    return PanelBox(lo .- pad, hi .+ pad)
end
overlaps(a::PanelBox, b::PanelBox) = all(a.lo .<= b.hi) && all(b.lo .<= a.hi)
enclose(a::PanelBox, b::PanelBox) = PanelBox(min.(a.lo,b.lo),max.(a.hi,b.hi))

struct BoxNode
    box::PanelBox
    lo::Int
    hi::Int
    left::Int
    right::Int
end
function split_boxes!(tree, boxes, order, lo, hi)
    hull = boxes[order[lo]]
    for i in lo+1:hi
        hull = enclose(hull, boxes[order[i]])
    end
    left = right = 0
    if hi-lo >= 6
        mid = (lo+hi)÷2
        axis = argmax(hull.hi-hull.lo)
        # Split by lower limit. Finite input can still produce infinite
        # *padded* boxes. No midpoint subtraction is needed.
        partialsort!(view(order, lo:hi), mid-lo+1; by=i -> boxes[i].lo[axis])
        left = split_boxes!(tree, boxes, order, lo, mid)
        right = split_boxes!(tree, boxes, order, mid+1, hi)
    end
    push!(tree, BoxNode(hull, lo, hi, left, right))
    return length(tree)
end
function box_pairs!(visit, tree, boxes, order, i, j)
    a, b = tree[i], tree[j]
    overlaps(a.box, b.box) || return
    if i == j && !iszero(a.left)
        box_pairs!(visit, tree, boxes, order, a.left, a.left)
        box_pairs!(visit, tree, boxes, order, a.right, a.right)
        box_pairs!(visit, tree, boxes, order, a.left, a.right)
    elseif iszero(a.left) && iszero(b.left)
        for k in a.lo:a.hi, l in (i == j ? k+1 : b.lo):b.hi
            f, g = order[k], order[l]
            overlaps(boxes[f], boxes[g]) && visit(f, g)
        end
    elseif a.hi-a.lo >= b.hi-b.lo
        box_pairs!(visit, tree, boxes, order, a.left, j)
        box_pairs!(visit, tree, boxes, order, a.right, j)
    else
        box_pairs!(visit, tree, boxes, order, i, b.left)
        box_pairs!(visit, tree, boxes, order, i, b.right)
    end
    return nothing
end
function box_pairs(visit, X, F, gap)
    isempty(F) && return
    boxes = [panel_box(X, f, gap) for f in F]
    order = collect(eachindex(F))
    tree = BoxNode[]
    root = split_boxes!(tree, boxes, order, 1, length(F))
    box_pairs!(visit, tree, boxes, order, root, root)
end

# Use the separating axes of the two triangles. Edge-normal axes cover
# the coplanar case. A zero axis supplies no separating information.
@inline function separates(u, P, Q, tol)
    a, b, c = dot(u,P[1]), dot(u,P[2]), dot(u,P[3])
    d, e, f = dot(u,Q[1]), dot(u,Q[2]), dot(u,Q[3])
    return max(min(a,b,c)-max(d,e,f), min(d,e,f)-max(a,b,c)) > tol*norm(u)
end
function possible_contact(P, Q, tol)
    u = (P[2]-P[1], P[3]-P[2], P[1]-P[3])
    v = (Q[2]-Q[1], Q[3]-Q[2], Q[1]-Q[3])
    if tol isa AbstractFloat
        # The box search pads each panel by a fraction of its span.
        # Use the same combined distance on separating axes. A fixed
        # distance in a power-of-two frame changes with the input units.
        # Keep room for rounding both projections far from the origin.
        radius = tol * (largest_coordinate(u) + largest_coordinate(v))
        tol = max(radius, 8eps() * max(largest_coordinate(P), largest_coordinate(Q)))
    end
    n, m = cross(u[1],u[2]), cross(v[1],v[2])
    (separates(n,P,Q,tol) || separates(m,P,Q,tol)) && return false
    for i in 1:3
        separates(cross(n,u[i]),P,Q,tol) && return false
        separates(cross(m,v[i]),P,Q,tol) && return false
        # One argument can be just the opposite edge. Its own
        # normal then vanishes. Use the other face for the in-plane axis.
        iszero(n) && separates(cross(m,u[i]),P,Q,tol) && return false
        iszero(m) && separates(cross(n,v[i]),P,Q,tol) && return false
        for j in 1:3
            separates(cross(u[i],v[j]),P,Q,tol) && return false
        end
    end
    return true
end

function contact_faces(X, F, tol,
                       same_side=(a,b,c,d) -> panel_kind(X[a],X[b],X[c],X[d]) === :overlap)
    contact = falses(length(F))
    function opposite(t, v)
        k = next_side(findfirst(==(v), t))
        a, b = X[t[k]], X[t[next_side(k)]]
        return (a,b,b)
    end
    box_pairs(X,F,tol) do i,j
        contact[i] && contact[j] && return
        a,b = F[i],F[j]
        shared = count(v -> v in b, a)
        shared == 3 && return
        if shared == 2
            # A coplanar overlap can cross the other sides very near a
            # corner, even when all four side midpoints are unobstructed.
            k = findfirst(v -> !(v in b), a)
            d = b[findfirst(v -> !(v in a), b)]
            same_side(a[next_side(k)],a[next_side(next_side(k))],a[k],d) || return
        else
            P,Q = map(v -> X[v],a),map(v -> X[v],b)
            if iszero(shared)
                possible_contact(P,Q,tol) || return
            else
                # When the apex is shared, any additional intersection must
                # reach the opposite side of at least one triangle.
                v = a[findfirst(k -> k in b, a)]
                (possible_contact(opposite(a,v),Q,tol) ||
                 possible_contact(P,opposite(b,v),tol)) || return
            end
        end
        contact[i] = contact[j] = true
    end
    return contact
end

# In a normal section through a shared side, two solids in contact
# contribute two coincident rays for their internal wall. The other two
# rays must be antiparallel for their *exterior* to be a single plane.
# Keep the physical mark undecided. A repeated or two-sided sheet can
# have the same incidence even without solid material on both sides.
function flat_contacts(X, F, panels, valid_faces, support)
    corners = Dict{Int,Vector{Int}}()
    for (j,sides) in enumerate(panels.sides), k in 1:3
        i = sides[k]
        valid_faces[j] && i > 0 && support[i] === :junction || continue
        c = F[j][next_side(next_side(k))]
        push!(get!(Vector{Int},corners,i),c)
    end
    flat = Int[]
    for (i,arms) in corners
        length(arms) == 4 || continue
        # A thin panel can lose its transverse direction to cancellation
        # in a floating-point cross product. Compare the original hinges.
        p,q = panels.edges[i]
        hinge(a,b) = panel_hinge(X[p],X[q],X[arms[a]],X[arms[b]])
        # Require a unique coincidence. Four distinct arms, or a
        # duplicated fold, do not determine an exterior continuation.
        coincidences = 0
        opposite = false
        for a in 1:3, b in a+1:4
            kind, turn = hinge(a,b)
            kind === :overlap || turn >= pi-TIE || continue
            coincidences += 1
            c,d = filter(k -> k != a && k != b, (1,2,3,4))
            opposite = last(hinge(c,d)) <= TIE
        end
        coincidences == 1 && opposite && push!(flat,i)
    end
    return sort!(flat)
end
