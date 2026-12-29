# The two sides of an internal contact can use different diagonals.
# Follow the outer pair across a four-face rim. Candidate internal
# lines have two coincident pairs of arms, as does a duplicated fold.
# Suppress a guess only after checking enclosure by a separate skin.
function enclosed_joints(X, F, panels, reason, flat=Int[], exposed=Int[], crossed=nothing)
    :junction in panels.kind || return Int[]
    nf, ne = length(F), length(panels.edges)
    shell = collect(1:nf)
    component = copy(shell)
    firstface = zeros(Int,ne)
    joints = Dict{Int,Vector{Tuple{Int,Int}}}()
    for (j,t) in enumerate(F), k in 1:3
        e = panels.sides[j][k]
        iszero(e) && continue
        other = firstface[e]
        if iszero(other)
            firstface[e] = j
        else
            unite!(component,j,other)
            panels.kind[e] in (:seam,:crease) && unite!(shell,j,other)
        end
        if panels.kind[e] === :junction
            v = t[next_side(next_side(k))]
            push!(get!(joints,e,Tuple{Int,Int}[]),(j,v))
        end
    end
    seeds = Int[]
    rims = Int[]
    planar = Int[]
    targets = Dict{Int,Vector{Int}}()
    # At a rim two matching arms leave two distinct exterior panels.
    # Join these panels but retain the ray estimate for their bend.
    for (e,arms) in joints
        length(arms)==4 || continue
        a,b = panels.edges[e]
        paired = zeros(Int,4)
        straight = 0
        for k in 1:3, l in k+1:4
            kind,angle = panel_hinge(X[a],X[b],X[arms[k][2]],X[arms[l][2]])
            straight += angle <= TIE
            kind === :overlap || angle >= pi-TIE || continue
            paired[k]+=1
            paired[l]+=1
        end
        if count(iszero,paired)==2
            i,j = findall(iszero,paired)
            u,v = arms[i][1],arms[j][1]
            unite!(shell,u,v)
            push!(seeds,u)
            push!(rims,e)
        elseif all(==(1),paired)
            straight == 4 && push!(planar,e)
            root = find_root(component,firstface[e])
            push!(get!(targets,root,Int[]),e)
        end
    end
    if isempty(seeds)
        sort!(append!(flat,planar))
        return Int[]
    end
    outer = Set(find_root(shell,j) for j in seeds)
    # Opposite diagonal choices on the contact leave two faces at
    # each diagonal. Inspect only sides already unresolved at a joint.
    for e in eachindex(firstface)
        reason[e] === :joint && panels.kind[e] in (:seam,:crease) || continue
        j = firstface[e]
        find_root(shell,j) in outer && continue
        root = find_root(component,j)
        push!(get!(targets,root,Int[]),e)
    end
    if !isempty(flat)
        exposed_rims!(exposed,flat,panels,shell,seeds,rims,outer,crossed)
    end
    skin = Dict{Int,Vector{Int}}()
    for j in eachindex(F)
        root = find_root(component,j)
        haskey(targets,root) && find_root(shell,j) in outer || continue
        push!(get!(skin,root,Int[]),j)
    end
    hidden = Int[]
    for (root,faces) in skin
        check_enclosure!(hidden,X,F,panels,faces,targets[root])
    end
    append!(flat,setdiff(planar,hidden))
    sort!(flat)
    return sort!(hidden)
end

# The outside of the contact can be flat even when light reaches
# its other side through an aperture. Follow the two exterior arms.
# A closed rim on an open skin needs a ray at the internal bend.
# The same caution applies at a crossed open fan.
function exposed_rims!(exposed,flat,panels,shell,seeds,rims,outer,crossed)
    degree = zeros(Int,length(panels.vertex))
    link = collect(eachindex(degree))
    for i in rims
        u,v = panels.edges[i]
        degree[u] += 1
        degree[v] += 1
        unite!(link,u,v)
    end
    endpoints = Set(find_root(link,i) for i in eachindex(degree) if degree[i]==1)
    count = Dict{Tuple{Int,Int},Int}()
    for j in eachindex(shell)
        s = find_root(shell,j)
        s in outer || continue
        for e in panels.sides[j]
            count[(s,e)] = get(count,(s,e),0)+1
        end
    end
    loose = Set(s for ((s,e),n) in count if n!=2 || e==0 ||
                panels.kind[e] in (:degenerate,:overlap,:boundary))
    isempty(loose) && return
    eligible = Set(flat)
    for (e,j) in zip(rims,seeds)
        e in eligible && find_root(shell,j) in loose || continue
        a,_ = panels.edges[e]
        if !(find_root(link,a) in endpoints) || (!isnothing(crossed) && crossed[e])
            push!(exposed,e)
        end
    end
    sort!(exposed)
    setdiff!(flat,exposed)
end

# The open interval lies inside when its midpoint has odd crossing
# parity and it misses every triangle of the closed skin.
# This test uses the input sides. It requires neither a consistent
# winding nor a convex body nor matching diagonals.
function check_enclosure!(hidden,X,F,panels,faces,targets)
    counts = Dict{Int,Int}()
    for j in faces, e in panels.sides[j]
        e>0 && panels.kind[e] in (:seam,:crease,:junction) || return
        counts[e] = get(counts,e,0)+1
    end
    all(==(2),values(counts)) || return
    boxes = [panel_box(X,F[j],0.0) for j in faces]
    order = collect(eachindex(faces))
    tree = BoxNode[]
    root = split_boxes!(tree,boxes,order,1,length(order))
    stack = Int[]
    for e in targets
        haskey(counts,e) && continue
        i,j = panels.edges[e]
        # Include the entire interval and the positive x ray from
        # its midpoint. A closed box retains ties for the exact test.
        low,high = min.(X[i],X[j]),max.(X[i],X[j])
        region = PanelBox(low, Base.setindex(high,Inf,1))
        empty!(stack)
        push!(stack,root)
        odd = blocked = false
        while !isempty(stack)
            node = tree[pop!(stack)]
            overlaps(node.box,region) || continue
            if node.left!=0
                push!(stack,node.left,node.right)
                continue
            end
            for l in node.lo:node.hi
                k = order[l]
                overlaps(boxes[k],region) || continue
                u,v,w = F[faces[k]]
                hit = enclosure_hit(X[i],X[j],X[u],X[v],X[w])
                if hit === :touch
                    blocked = true
                    break
                end
                odd = xor(odd,hit === :crossing)
            end
            blocked && break
        end
        odd && !blocked && push!(hidden,e)
    end
end

# Clip the segment to the three inward half-planes of a triangle.
# A single interior point counts as contact. An endpoint alone does not.
function coplanar_contact(a,b,p,q,r,n)
    lo,hi = 0,1
    for (u,v) in ((p,q),(q,r),(r,p))
        h = cross(n,v-u)
        x,y = dot(h,a-u),dot(h,b-u)
        if x<0
            y<0 && return false
            lo = max(lo,x//(x-y))
        elseif y<0
            hi = min(hi,x//(x-y))
        end
    end
    return lo<=hi && lo<1 && hi>0
end

# The sign of dot(n,(1,t,t^2)) for all sufficiently small positive t.
# A nonzero normal never gives a tie, even at a vertex of the skin.
function ray_sign(n)
    for x in n
        iszero(x) || return x>0 ? 1 : -1
    end
    return 0
end

function enclosure_hit(A,B,U,V,W)
    a,b,p,q,r = integer_frame(A,B,U,V,W)
    n = cross(q-p,r-p)
    x,y = dot(n,p-a),dot(n,p-b)
    if iszero(x) && iszero(y)
        return coplanar_contact(a,b,p,q,r,n) ? :touch : :outside
    end
    if x<0<y || y<0<x
        u = b-a
        i = dot(u,cross(p-a,q-a))
        j = dot(u,cross(q-a,r-a))
        k = dot(u,cross(r-a,p-a))
        (min(i,j,k)>=0 || max(i,j,k)<=0) && return :touch
    end
    # The ray starts at the midpoint. Its plane intersection must
    # be forward and inside all three projected triangle sides.
    sign = ray_sign(n)
    sign*(x+y)>0 || return :outside
    m = a+b
    P,Q,R = 2p-m,2q-m,2r-m
    return ray_sign(cross(P,Q))==ray_sign(cross(Q,R))==ray_sign(cross(R,P))==sign ?
        :crossing : :outside
end
