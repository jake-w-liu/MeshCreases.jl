# A pair of adjacent strips can be swept from a smooth section, or
# joined with a crease at their common rail. Seek a transverse sample
# that distinguishes these explanations. A loft can have skew rails,
# so its two triangular panels need not even lie in one plane.
function outer_rail(X, ids, origin, axis, tol)
    # Fit the opposite rail in 3D. A width parametrized by distance
    # along the first rail becomes singular for a transverse loft.
    isempty(ids) && return false
    distance(v) = norm(cross(X[v]-origin,axis))
    on_axis(v) = distance(v) <= tol
    # The first vertex of a plate depends on numbering. Start at its
    # greatest transverse extent and break equal distances by position.
    seed = argmax(v -> (distance(v),Tuple(X[v])),ids)
    on_axis(seed) && return false
    farthest(x) = X[argmax(v -> (on_axis(v) ? -1.0 : norm(X[v]-x),Tuple(X[v])),ids)]
    a = farthest(X[seed])
    b = farthest(a)
    l = norm(b-a)
    l <= tol && return true
    u = (b-a)/l
    return all(v -> on_axis(v) || norm(cross(X[v]-a,u)) <= tol,ids)
end

# A lightly twisted quadrilateral can be split by the flatness test.
# Require a small diagonal turn and an opposite rail continuing in the
# direction of e. The four corners admit a bilinear panel even though
# the two triangles do not have the same normal.
function loft_cell(E, planes, e, f)
    m = E.mesh
    X = m.points
    length(planes.vertices[planes.byface[f]]) <= 4 || return false
    s = side_of(m,f,e)
    a,b,c = m.facets[f][s],m.facets[f][next_side(s)],m.facets[f][next_side(next_side(s))]
    axis = X[b]-X[a]
    for h in m.facet_edges[f]
        h != e && is_inner(m,h) || continue
        abs(m.turns[h]) <= E.settings.straight*abs(m.turns[e]) || continue
        g = other_facet(m,h,f)
        length(planes.vertices[planes.byface[g]]) <= 4 || continue
        d = m.facets[g][next_side(next_side(side_of(m,g,h)))]
        u = a in m.edges[h] ? X[c]-X[d] : X[d]-X[c]
        # u - axis is the mixed derivative of the bilinear patch.
        # Require the change along the transverse direction to be
        # small compared with the lengths of the two rails.
        norm(u-axis) <= E.settings.straight*max(norm(u),norm(axis)) && return true
    end
    return false
end

function unresolved_rulings(E, planes, alternative)
    m = E.mesh
    mask = falses(length(m.edges))
    limit = ALLOWANCE*E.settings.steepest_turn
    # Two plane strips alone suffice, even with no parallel rims.
    # A lone pair of triangles needs an independent continuation.
    ends = Dict{Int,Vector{Int}}()
    for (e,(a,b)) in enumerate(m.edges)
        is_inner(m,e) && !E.flat[e] && abs(m.turns[e]) <= limit || continue
        f,g = m.neighbors[e]
        # A resolved turn inside a single nominally planar component
        # exposes an inconsistent subdivision. A chain of poorly
        # conditioned triangles may have joined the two sides.
        mask[e] = alternative[e] || planes.byface[f] == planes.byface[g] ||
                  (loft_cell(E,planes,e,f) && loft_cell(E,planes,e,g))
        for v in (a,b)
            push!(get!(Vector{Int},ends,v),e)
        end
    end
    # Use a baseline through both segments, never the
    # direction of a very short division of a rail. Check the samples
    # of both adjacent plates before withholding an earlier mark.
    X = m.points
    tol = max(128eps(E.size),8planes.rounding)
    for (v,edges) in ends, e in edges
        mask[e] && continue
        a,b = m.edges[e]
        x = X[a == v ? b : a]
        for h in edges
            h == e && continue
            c,d = m.edges[h]
            y = X[c == v ? d : c]
            dot(x-X[v],y-X[v]) < 0 || continue
            l = norm(y-x)
            l > 4tol || continue
            axis = (y-x)/l
            norm(cross(X[v]-x,axis)) <= tol || continue
            if all(f -> outer_rail(X,planes.vertices[planes.byface[f]],x,axis,tol),
                   m.neighbors[e])
                mask[e] = true
                break
            end
        end
    end
    return mask
end
