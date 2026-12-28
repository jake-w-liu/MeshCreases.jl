# A corrugated open sheet can have only one chord between each pair
# of folds. Independent fits along its long edges can miss one end of
# a shallow fold. Check the whole set of parallel lines instead.
const CORRUGATED_TURN = -11.0

function corrugated_turns!(turn,E,ids,center,tol)
    m = E.mesh
    length(ids)>=12 && any(n -> n[2]==0,m.neighbors) || return false
    X = m.points
    peak = maximum(e -> is_inner(m,e) ? abs(m.turns[e]) : 0.,eachindex(m.edges))
    peak>0 || return false
    axes = zero(SMatrix{3,3,Float64,9})
    links = Int[]
    for (e,(i,j)) in enumerate(m.edges)
        is_inner(m,e) || continue
        a = abs(m.turns[e])
        a<=E.settings.straight*peak && continue
        a>=peak/2 || return false
        d = X[i]-X[j]
        axes += d*d'
        push!(links,e)
    end
    length(links)>=4 || return false
    vals,V = eigen(Symmetric(Matrix(axes)))
    vals[2] < E.settings.straight^2 * vals[3] || return false
    axis = Vec3(V[:,3])
    Y = zeros(Vec3,length(X))
    for i in ids
        Y[i] = SurfaceModels.project(X[i]-center,axis)
    end
    # Measure the drift along individual fold lines, including the
    # displacement that a survey can introduce across each triangle.
    noise = tol
    for e in links
        i,j = m.edges[e]
        noise = max(noise,2norm(Y[i]-Y[j]))
    end
    graph = profile_chain(m,Y,ids,axis,center,noise,false)
    (isnothing(graph) || graph.closed) && return false
    order,_,P,label = graph
    n = length(order)
    lengths = zeros(Int,length(P))
    for i in ids
        lengths[label[i]] += 1
    end
    all(k->lengths[k]>=2,order) || return false

    # Even and odd stations must lie on two distinct parallel lines.
    # Use both end-to-end displacements so reversal changes only sign.
    L = P[order[end]]-P[order[2]]
    U = P[order[end-1]]-P[order[1]]
    norm(L+U)>16noise || return false
    along = normalize(L+U)
    normal = cross(axis,along)
    S = P[order]
    all(q->dot(q,along)>16noise,diff(S)) || return false
    h = [dot(q,normal) for q in S]
    heights = [sum(t)/length(t) for t in (h[1:2:end],h[2:2:end])]
    abs(heights[1]-heights[2])>16noise || return false
    all(i->abs(h[i]-heights[mod1(i,2)])<=4noise,1:n) || return false

    # The open end lines are free borders. Each interior line must
    # contain a measured turn on every link. A smooth periodic wall
    # through the same samples remains possible. Select only rays.
    for k in order[2:end-1]
        lengths[k] -= 1
    end
    for e in links
        i,j = m.edges[e]
        k = label[i]
        k==label[j] && k!=order[1] && k!=order[end] || return false
        lengths[k] -= 1
    end
    all(k->iszero(lengths[k]),order[2:end-1]) || return false
    turn[links] .= CORRUGATED_TURN
    return true
end
