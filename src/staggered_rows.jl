# A sample inside each cell tests the predicted continuation of
# two swept quadratic arcs. It can reject a full straight chamfer.
# A shorter chamfer remains possible, so reconsider only rays.
#
# Each triangle of a centered quadrilateral has exactly one interior
# vertex of degree four. Removing those vertices leaves a rectangular
# graph. Distances to two corners give the integer coordinates of the
# graph vertices without choosing a direction in space.
function sheet_distances(m,incident,center,corner)
    d = fill(-1,length(incident))
    d[corner] = 0
    queue = [corner]
    for i in queue
        for e in incident[i]
            j = sum(m.edges[e])-i
            (center[j] || d[j]>=0) && continue
            d[j] = d[i]+1
            push!(queue,j)
        end
    end
    return d
end

function centered_cells(m)
    n,f = length(m.points),length(m.facets)
    f>=56 && iszero(f%4) && length(m.edges)==n+f-1 || return nothing
    # A p by q sheet has pq centers and 2(p+q) free sides.
    span = n-f÷2-1
    span>=9 && span^2>=f || return nothing
    count(pair->last(pair)==BORDER,m.neighbors)==2span || return nothing
    any(pair->last(pair)<0,m.neighbors) && return nothing
    incident = SurfaceModels.incident(m)
    center = BitVector([length(row)==4 && all(e->is_inner(m,e),row) for row in incident])
    4count(center)==f || return nothing
    all(t->count(v->center[v],t)==1,m.facets) || return nothing
    degree(v) = count(e->!center[sum(m.edges[e])-v],incident[v])
    corners = findall(v->!center[v] && degree(v)==2,eachindex(incident))
    length(corners)==4 || return nothing
    a = first(corners)
    d = sheet_distances(m,incident,center,a)
    b,c,z = sort(corners[2:4],by=v->d[v])
    p,q = d[b],d[c]
    p>=2 && q>=7 && p+q==span==d[z] && 4p*q==f || return nothing
    h = sheet_distances(m,incident,center,b)
    position = fill((0,0),n)
    rows = zeros(Int,p+1,q+1)
    for v in eachindex(center)
        center[v] && continue
        s = d[v]+p-h[v]
        iseven(s) || return nothing
        x,y = s÷2,d[v]-s÷2
        0<=x<=p && 0<=y<=q && rows[x+1,y+1]==0 || return nothing
        rows[x+1,y+1] = v
        position[v] = x,y
    end
    all(!iszero,rows) || return nothing
    for (a,b) in m.edges
        (center[a] || center[b]) && continue
        x,y = position[a]
        u,v = position[b]
        abs(x-u)+abs(y-v)==1 || return nothing
    end
    inside = zeros(Int,p,q)
    for v in findall(center)
        neighbors = map(e->position[sum(m.edges[e])-v],incident[v])
        x,u = extrema(first,neighbors)
        y,w = extrema(last,neighbors)
        u==x+1 && w==y+1 && inside[u,w]==0 && allunique(neighbors) || return nothing
        inside[u,w] = v
    end
    all(!iszero,inside) || return nothing
    return (; rows,inside,position,center)
end

# Set the origin of each quadratic at the end nearest the gap.
# Interpolate three sites, then test every site including those
# that were left out. Parameter t increases across the gap.
function end_parabola(C,i,step,n)
    r = n÷2
    v = C[i]
    d = (C[i+step*n]-v)/n
    a = (d-(C[i+step*r]-v)/r)/(n-r)
    return (v,step*(d-n*a),a)
end
section_at(P,t) = P[1]+t*(P[2]+t*P[3])

# The third difference of a quadratic vanishes. Across a single
# gap three consecutive stencils cross the gap. The outer stencils
# measure how far either branch misses the first site on the other.
function crossing_branches(C,axis,tol)
    m = length(C)-1
    m>=7 || return nothing
    third(i) = norm((C[i+3]-C[i])-3*(C[i+2]-C[i+1]))
    hits = findall(i->third(i)>8tol,1:m-2)
    length(hits)>=2 || return nothing
    k = last(hits)
    k-first(hits)==2 && 4<=k<=m-3 || return nothing
    min(third(k-2),third(k))>64tol || return nothing
    L,R = end_parabola(C,k,-1,k-1),end_parabola(C,k+1,1,m-k)
    # After projection onto the change in the gap vector, its
    # quadratic is c + (1-a)t + a*t^2. A positive derivative and
    # opposite endpoint signs isolate a root. Test all coordinates
    # at the root as well as separation from the center sample.
    d = L[1]-section_at(R,-1)
    h = section_at(L,1)-R[1]-d
    scale = norm(h)
    scale>64tol || return nothing
    u = h/scale
    a = dot(L[3]-R[3],u)/scale
    c = dot(d,u)/scale
    slope = scale*(1-abs(a))
    -1<c<0 && slope>64tol || return nothing
    b = 1-a
    disc = b*b-4a*c
    disc>0 || return nothing
    t = -2c/(b+sqrt(disc))
    min(t,1-t,abs(t-.5))*slope>16tol || return nothing
    norm(section_at(L,t)-section_at(R,t-1))<=8tol || return nothing
    # The projected curve must advance, including at both one-sided
    # tangents. A purely longitudinal change cannot make a fold.
    across = C[end]-C[1]
    across -= dot(across,axis)*axis
    norm(across)>64tol || return nothing
    direction = normalize(across)
    derivative(P,x) = P[2]+(2x)*P[3]
    l,r = derivative(L,t),derivative(R,t-1)
    for v in (derivative(L,1-k),l,r,derivative(R,m-k))
        dot(v,direction)>64tol || return nothing
    end
    p,q = cross(axis,l),cross(axis,r)
    abs(dot(axis,cross(p,q)))>64tol*(norm(p)+norm(q)) || return nothing
    return (; L,R,k,t)
end

function staggered_pair(X,rows,inside,tol)
    m,n = size(inside)
    m>=7 || return nothing
    origin = X[rows[1,1]]
    step = (X[rows[1,end]]-origin)/n
    norm(step)>64tol || return nothing
    C = [X[rows[i,1]]-origin for i in 1:m+1]
    axis = normalize(step)
    fit = crossing_branches(C,axis,tol)
    isnothing(fit) && return nothing
    (; L,R,k,t) = fit
    # Test the centers independently. A rounded measurement of
    # the straight panel through the two rows must be incompatible.
    normal = cross(axis,C[k+1]-C[k])
    norm(normal)>64tol || return nothing
    normal = normalize(normal)
    for i in 1:m+1
        x = i-k
        point = x<=0 ? section_at(L,x) : section_at(R,x-1)
        for j in 0:n
            norm((X[rows[i,j+1]]-origin)-(point+j*step))<=tol || return nothing
        end
        i>m && break
        xmid = x+.5
        mid = xmid<t ? section_at(L,xmid) : section_at(R,xmid-1)
        for j in 1:n
            z = X[inside[i,j]]-origin
            norm(z-(mid+(j-.5)*step))<=tol || return nothing
            i==k && abs(dot(normal,z-C[k]))<=16tol && return nothing
        end
    end
    # The fitted discontinuity lies between two sampled generators.
    # The same crossing cell contributes to the turn on both. A switch
    # in local curvature fits can shift the guess to the farther side.
    # Positions in the grid are zero-based.
    return (k-1,k)
end

function staggered_edges(E)
    m = E.mesh
    length(E.parts)==length(m.edges) || return BitSet()
    iszero(E.connection.joined) && iszero(E.connection.refused) || return BitSet()
    cells = centered_cells(m)
    isnothing(cells) && return BitSet()
    (; rows,inside,position,center) = cells
    tol = max(8E.resolution,256eps(E.size))
    a = staggered_pair(m.points,rows,inside,tol)
    b = staggered_pair(m.points,transpose(rows),transpose(inside),tol)
    xor(isnothing(a),isnothing(b)) || return BitSet()
    selected = BitSet()
    for (e,(i,j)) in enumerate(m.edges)
        (center[i] || center[j]) && continue
        x,y = position[i]
        u,v = position[j]
        if (x==u && !isnothing(a) && x in a) || (y==v && !isnothing(b) && y in b)
            is_inner(m,e) || return BitSet()
            push!(selected,e)
        end
    end
    return selected
end
