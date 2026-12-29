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
@inline function projection_gap(u, P, Q)
    a, b, c = dot(u,P[1]), dot(u,P[2]), dot(u,P[3])
    d, e, f = dot(u,Q[1]), dot(u,Q[2]), dot(u,Q[3])
    return max(min(a,b,c)-max(d,e,f), min(d,e,f)-max(a,b,c))
end

@inline function separates(u, P, Q, tol::AbstractFloat)
    r = norm(u)
    isfinite(r) && r >= floatmin(Float64) || return false
    threshold = tol*r
    return threshold >= floatmin(Float64) && projection_gap(u,P,Q) > threshold
end

# The two projections and the squared axis length are integers in
# the same coordinate frame. Compare distances without a square root.
function separates(u, P, Q, radius2::Rational{BigInt})
    gap = projection_gap(u,P,Q)
    return gap > 0 && gap^2 * denominator(radius2) > dot(u,u) * numerator(radius2)
end

panel_vectors(P) = (P[2]-P[1], P[3]-P[2], P[1]-P[3])

function possible_contact(P, Q, tol)
    return contact_axes(P,Q,panel_vectors(P),panel_vectors(Q),tol)
end

function possible_contact(P, Q, tol::AbstractFloat)
    u, v = panel_vectors(P), panel_vectors(Q)
    extent = max(largest_coordinate(P),largest_coordinate(Q))
    iszero(extent) && return true
    # The box search pads both panels, each by a fraction of its span.
    # Keep the allowance for rounding projections away from the origin.
    radius = max(tol*(largest_coordinate(u)+largest_coordinate(v)),8eps()*extent)
    # A wide gap on any computed axis proves separation. Allow for the
    # two three-term dot products (each below 4 eps * extent * norm)
    # and rounding the threshold. A cross product of nearly parallel
    # edges can lose its direction and conceal a gap on the true axis.
    guard = 16eps()*extent + 8eps()*radius
    contact_axes(P,Q,u,v,radius+guard) || return false
    return exact_panel_contact(P,Q,tol)
end

function exact_panel_contact(P, Q, tol)
    a,b,c,d,e,f = integer_frame(P...,Q...)
    A,B = (a,b,c),(d,e,f)
    u,v = panel_vectors(A),panel_vectors(B)
    span = largest_coordinate(u)+largest_coordinate(v)
    extent = max(largest_coordinate(A),largest_coordinate(B))
    radius = max(Rational{BigInt}(tol)*span,Rational{BigInt}(8eps())*extent)
    return contact_axes(A,B,u,v,radius^2)
end

function contact_axes(P,Q,u,v,tol)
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

# When two independently sampled patches meet, a rounding error at
# the border can make their panels cross in either direction. Check
# the original panels outside a narrow band of the matching feature.
# In barycentric coordinates the cut is at a fraction sqrt(eps())
# of the way from the matching vertices to the opposite vertices.
# A cut parallel to the matching edge leaves a triangle. A cut at
# a matching vertex leaves a quadrilateral, tested in two pieces.
function contact_beyond_border(P,Q,a,b,tol)
    shared = map(v -> v in b,a)
    n = count(shared)
    n in (1,2) || return true
    i = findfirst(==(n==1),shared)
    j = next_side(i)
    u,v,w = P[i],P[j],P[next_side(j)]
    cut(x,y) = x + sqrt(eps())*(y-x)
    if n == 2
        return possible_contact((u,cut(v,u),cut(w,u)),Q,tol)
    end
    p,q = cut(u,v),cut(u,w)
    return possible_contact((p,v,w),Q,tol) || possible_contact((p,w,q),Q,tol)
end

# A common point of the two projected triangles can be followed
# away from the apex to an opposite side. The separation normal to
# that side's plane is at most sin(angle) times the other triangle's
# diameter. Projection along the dominant coordinate of the normals
# costs at most another sqrt(3) up to roundoff. The diameter is at
# most sqrt(3) times the largest coordinate span. Round the factor
# up to four and allow for the local frame and both dot products.
function near_opposite(P,Q)
    u,v = panel_vectors(P),panel_vectors(Q)
    extent = max(largest_coordinate(P),largest_coordinate(Q))
    guard = 4ARM_ROUNDOFF*largest_coordinate(v) + 32eps()*extent
    return contact_axes(P,Q,u,v,guard)
end

function contact_faces(X, F, tol,
                       same_side=(a,b,c,d) -> panel_kind(X[a],X[b],X[c],X[d]) === :overlap;
                       matched=nothing, source=X)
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
                direct = possible_contact(P,Q,tol)
            else
                # Any intersection beyond the common apex must reach
                # the opposite side of at least one triangle.
                v = a[findfirst(k -> k in b, a)]
                direct = possible_contact(opposite(a,v),Q,tol) ||
                         possible_contact(P,opposite(b,v),tol)
            end
            if direct && !isnothing(matched)
                x,y = matched[i],matched[j]
                if count(v -> v in y,x) > shared
                    direct = contact_beyond_border(P,Q,x,y,tol) ||
                             contact_beyond_border(Q,P,y,x,tol)
                end
            end
            if !direct
                shared == 1 || return
                # Projection of the reduced triangles can overlap even
                # when both opposite sides miss the 3D contact band.
                # Test that case against the original vertex positions.
                # The wider filter alone must never create a contact.
                (near_opposite(opposite(a,v),Q) || near_opposite(opposite(b,v),P)) || return
                crosses_cores(source,a,b,true) && !repeated_panel(source,a,b) || return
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
