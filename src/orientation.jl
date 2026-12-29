# A changing twist can have zero jump at the center of a strip.
# For a rotary strip seek a direction T perpendicular to the section
# chord D. T must depend affinely on the center C, lie on a circle
# about the origin, and go around it once. The singular vector of
# the equations D' * A * [C;1] = 0 gives all T up to one scale.
function rotary_strip(P,tol)
    n = length(P) ÷ 2
    n >= 12 || return
    C = [(P[i]+P[i+n])/2 for i in 1:n]
    D = [(P[i+n]-P[i])/2 for i in 1:n]
    width = minimum(norm,D)
    width > 100tol || return
    noise = tol/width
    G = normalize.(D)
    origin = sum(C)/n
    A = [j == 4 ? 1.0 : (C[i][j]-origin[j])/width for i in 1:n, j in 1:4]
    # Drop unobserved dimensions of a planar center polygon.
    F = svd(A)
    r = count(>(sqrt(n)*noise),F.S)
    r >= 3 || return
    Z = [F.U[i,k]*G[i][j] for i in 1:n, j in 1:3, k in 1:r]
    B = svd(reshape(Z,n,3r))
    B.S[end] <= noise && B.S[end-1] > max(8B.S[end],128eps()) || return
    M = reshape(B.Vt[end,:],3,r)
    # Orthogonality alone can amplify rounding when two fits are
    # close. Refine the affine map with the unit-circle constraint.
    # The derivative of squared length over two is the vector itself.
    # Recheck the plane, every radius and every angle separately.
    T = F.U[:,1:r] * M'
    if B.S[end-1] <= 8noise || maximum(i -> abs(n*sum(abs2,view(T,i,:))-1),1:n) > noise ||
       last(svdvals(M)) > noise
        for pass in 1:4
            Q = [F.U[i,k]*sqrt(n)*T[i,j] for i in 1:n, j in 1:3, k in 1:r]
            H = vcat(reshape(Z,n,3r),reshape(Q,n,3r))
            fit = svd(H)
            fit.S[end] > 8noise || return
            rhs = zeros(2n)
            for i in 1:n
                rhs[i+n] = (1+n*sum(abs2,view(T,i,:)))/(2sqrt(n))
            end
            next = reshape(fit \ rhs,3,r)
            change = norm(next-M)
            M = next
            T = F.U[:,1:r] * M'
            change <= noise^2 && break
        end
    end
    U = svd(M)
    U.S[3] <= noise && U.S[2] > 8noise || return
    axis = Vec3(U.U[:,3])
    R = Vec3[]
    for i in 1:n
        t = sqrt(n)*Vec3(T[i,:])
        abs(norm(t)-1) <= 4noise && abs(dot(t,G[i])) <= 4noise || return
        push!(R,normalize(cross(axis,t)))
    end
    return rotation_rates(G,D,R,axis,noise)
end

# Without an affine center curve, the chords alone can still describe
# a rotation. Fit an axis and a smooth angle phi around it. At station
# i the chord must lie in the plane of the axis and the radius R(phi).
# A few Fourier terms allow nonuniform sampling. The starting plane
# comes from the centers. Acceptance uses every chord and the rank of
# the equations, including those near the poles of this coordinate chart.
function chord_rotation(P,tol)
    n = length(P) ÷ 2
    n >= 12 || return
    C = [(P[i]+P[i+n])/2 for i in 1:n]
    D = [(P[i+n]-P[i])/2 for i in 1:n]
    width = minimum(norm,D)
    width > 100tol || return
    noise = tol/width
    G = normalize.(D)
    origin = sum(C)/n
    F = svd([C[i][j]-origin[j] for i in 1:n,j in 1:3])
    F.S[2] > max(2F.S[3],sqrt(n)*tol) || return
    u = Vec3(F.Vt[1,:])
    v = Vec3(F.Vt[2,:])
    # Choose the sense and the angle of the first radius. Squaring
    # the projected chord removes the unknown sign of its projection.
    t = [2pi*(i-1)/n for i in 1:n]
    Z = [complex(dot(u,g),dot(v,g))^2 for g in G]
    forward = sum(Z .* cis.(-2t))
    back = sum(Z .* cis.(2t))
    abs(abs(back)-abs(forward)) > 8noise*n || return
    if abs(back) > abs(forward)
        v = -v
        forward = conj(back)
    end
    init = t .+ angle(forward)/2
    for degree in 0:min(4,(n-6)÷2)
        W = [isodd(k) ? cos((k÷2)*t[i]) : sin((k÷2)*t[i])
             for i in 1:n, k in 1:2degree+1]
        a,b = u,v
        phi = copy(init)
        H = zeros(n,2degree+3)
        residual = zeros(n)
        R = Vector{Vec3}(undef,n)
        for iteration in 1:10
            axis = normalize(cross(a,b))
            for i in 1:n
                sn,cs = sincos(phi[i])
                R[i] = cs*a+sn*b
                g = G[i]
                residual[i] = dot(g,cs*b-sn*a)
                # Tilt the two basis vectors towards the axis.
                H[i,1] = -sn*dot(g,axis)
                H[i,2] =  cs*dot(g,axis)
                for j in axes(W,2)
                    H[i,2+j] = -dot(g,R[i])*W[i,j]
                end
            end
            fit = svd(H)
            fit.S[end] > 8noise*sqrt(n) || break
            if maximum(abs,residual) <= 4noise
                frame = rotation_rates(G,D,R,axis,noise)
                isnothing(frame) || return frame
                break
            end
            x = -(fit \ residual)
            norm(x) < 1 || break
            a = normalize(a+x[1]*axis)
            b = b+x[2]*axis
            b = normalize(b-dot(a,b)*a)
            phi .+= W*view(x,3:length(x))
        end
    end
end

function rotation_rates(G,D,R,axis,noise)
    n = length(G)
    step = zeros(n)
    slope = zeros(n)
    pitch(i) = Vec2(dot(R[i],G[i]),dot(axis,G[i]))
    for i in 1:n
        j = mod1(i+1,n)
        step[i] = atan(dot(axis,cross(R[i],R[j])),dot(R[i],R[j]))
        8noise < abs(step[i]) < pi/2 && step[i]*step[1] > 0 || return
        p,q = pitch(i),i == n ? -pitch(j) : pitch(j)
        dot(p,q) > 0 || return
        slope[i] = atan(p[1]*q[2]-p[2]*q[1],dot(p,q))/abs(step[i])
    end
    abs(abs(sum(step))-2pi) < TIE*n || return
    return (;G,D,R,axis,slope,h=abs.(step),noise)
end

# The two one-sided pitch rates can both change with the radius
# of the stencil. Test the change of each estimate and also the
# change of their signed difference. A common drift cancels there.
function pitch_jump(i,frame)
    (;h,slope,noise) = frame
    n = length(h)
    function rates(side)
        x = zeros(4)
        y = zeros(4)
        estimates = zeros(4)
        gain = 0.0
        for r in 1:4
            k = mod1(i+(side == 1 ? r-1 : -r),n)
            x[r] = h[k]+(r>1 ? x[r-1] : 0.0)
            y[r] = h[k]*slope[k]+(r>1 ? y[r-1] : 0.0)
            total = 0.0
            for j in 1:r
                w = 1/x[j]
                for l in 1:r
                    l == j || (w *= x[l]/(x[l]-x[j]))
                end
                estimates[r] += w*y[j]
                total += abs(w)
            end
            gain = max(gain,total)
        end
        return estimates,2noise*gain
    end
    a,ea = rates(-1)
    b,eb = rates(1)
    drift(x) = sum(j -> abs(x[j]-x[j-1]),2:4)
    delta = abs(a[4]-b[4])
    bound = max(ALLOWANCE*max(drift(a),drift(b)),SIMILAR*drift(a-b))
    return delta > bound+ea+eb ? (delta,(a[4]+b[4])/2) : nothing
end

# Derivative in the unwrapped angle of the frame. With three
# neighbors on each side the trigonometric cardinal polynomials
# are products of six half-angle sines. Differentiate them at the
# middle sample. Pair each velocity with a rounding estimate.
function center_velocity(P,i,h,tol)
    n = length(h)
    center(j) = (P[mod1(j,n)] + P[mod1(j,n)+n])/2
    z = zeros(6)
    for j in 1:3
        z[j] = (j==1 ? 0.0 : z[j-1])-h[mod1(i-j,n)]
        z[j+3] = (j==1 ? 0.0 : z[j+2])+h[mod1(i+j-1,n)]
    end
    v = zero(Vec3)
    gain = 0.0
    for j in 1:6
        w = 0.5/sin(z[j]/2)
        for k in 1:6
            j==k || (w *= sin(z[k]/2)/sin((z[k]-z[j])/2))
        end
        v += w*(center(i+(j<=3 ? -j : j-3))-center(i))
        gain += abs(w)
    end
    return v,2tol*gain
end

# Resolve an isolated change in pitch against the neighboring rates.
# Its contribution to the velocity is opposite at the two endpoints.
# Compare the two limiting normal directions there, with the measured
# transverse velocity held fixed. This only supplies a ray hypothesis.
function pitch_turn!(jumps,P,tol)
    frame = try
        guess = rotary_strip(P,tol)
        isnothing(guess) ? chord_rotation(P,tol) : guess
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return
    end
    isnothing(frame) && return
    (;G,D,R,axis,h) = frame
    n = length(G)
    for i in 1:n
        l = mod1(i-1,n)
        rates = pitch_jump(i,frame)
        isnothing(rates) && continue
        change,mean_rate = rates
        w = dot(D[i],R[i])*axis-dot(D[i],axis)*R[i]
        delta = cross(G[i],change*w/2)
        v,err = center_velocity(P,i,h,tol)
        # The change of half-width is parallel to G and drops out
        # of the normal. The radius and pitch have separate rates.
        tangent = cross(axis,R[i])
        sense = sign(dot(tangent,R[mod1(i+1,n)]))
        rotation = (sense*dot(D[i],R[i]))*tangent + mean_rate*w
        for side in (-1,1)
            normal = cross(G[i],v+side*rotation)
            norm(normal) > norm(delta)+max(err,8tol/min(h[l],h[i])) || continue
            a,b = normal-delta,normal+delta
            jumps[i] = max(jumps[i],atan(norm(cross(a,b)),dot(a,b)))
        end
    end
end

# Identify a single outer circuit only if it has more sides than
# all other circuits together. An opening that touches the rim or
# branches at a vertex cannot supply an independent section.
function strip_outline(rim)
    all(v -> length(v)==2,values(rim)) || return
    seen = Set{Int}()
    for start in keys(rim)
        start in seen && continue
        cycle = Int[]
        u,v = 0,start
        while !(v in seen)
            push!(cycle,v)
            push!(seen,v)
            a,b = rim[v]
            u,v = v,a==u ? b : a
        end
        v==start || return
        2length(cycle)>length(rim) && return cycle
    end
    return nothing
end

# Ends of a section on a ruled Möbius strip are half a circuit apart.
# Require an unbroken chain of observed sides between every pair.
# A hole can expose a side of this chain, but no chain may cross it.
# Every observed triangle must span exactly two consecutive chains.
function strip_stations(m, faces, edges, tol, straight)
    X = m.points
    rim = Dict{Int,Vector{Int}}()
    for e in edges
        m.neighbors[e][2] in (BORDER,GAP) || continue
        a,b = m.edges[e]
        push!(get!(Vector{Int},rim,a),b)
        push!(get!(Vector{Int},rim,b),a)
    end
    cycle = strip_outline(rim)
    isnothing(cycle) && return
    # Four neighbors on either side, with no sample used twice.
    n,r = divrem(length(cycle),2)
    n >= 9 && r == 0 || return
    outer = Set(cycle)
    links = Dict{Int,Vector{Tuple{Int,Int}}}()
    for e in edges
        a,b = m.edges[e]
        if a in outer && m.neighbors[e][2] in (BORDER,GAP)
            m.neighbors[e][2]==GAP && return
            continue
        end
        push!(get!(Vector{Tuple{Int,Int}},links,a),(b,e))
        push!(get!(Vector{Tuple{Int,Int}},links,b),(a,e))
    end
    station = Dict{Int,Int}()
    rails = Dict{Int,Int}()
    offsets = zeros(Vec3,n)
    for k in 1:n
        a,b = cycle[k],cycle[k+n]
        w = X[b]-X[a]
        span = norm(w)
        span > 8tol || return
        axis = w/span
        # Permit one gently bent transverse profile.
        # The maximum slope of 4*t*(1-t)*sag is 4*norm(sag)/span.
        span_tol = min(2straight,0.125)*span
        chain = Int[]
        coordinate(t) = dot(X[t]-X[a],axis)
        function aligned(t,z)
            t == a || t == b || 4tol < z < span-4tol || return false
            r = z/span
            return norm(cross(X[t]-X[a],axis)) <= tol+span_tol*r*(1-r)
        end
        v,x = a,0.0
        while true
            haskey(station,v) && return
            station[v] = k
            v == b && break
            v == a || push!(chain,v)
            haskey(links,v) || return
            to = edge = 0
            y = x
            for (t,e) in links[v]
                z = coordinate(t)
                z > x+4tol && aligned(t,z) || continue
                iszero(to) || return
                to,edge,y = t,e,z
            end
            iszero(to) && return
            # Starting at the other end must give the same chain.
            for (t,e) in links[to]
                e == edge && continue
                z = coordinate(t)
                z < y-4tol && aligned(t,z) && return
            end
            rails[edge] = k
            v,x = to,y
        end
        # A quadratic sampled at equal parameter steps need not be
        # uniform after projection onto the chord.
        isempty(chain) && continue
        # Fit all offsets, so neither end of the chain has priority.
        function quadratic(uniform)
            num = zero(Vec3)
            den = 0.0
            for (i,u) in enumerate(chain)
                t = uniform ? i/(length(chain)+1) : coordinate(u)/span
                weight = 4t*(1-t)
                num += weight*(X[u]-X[a]-t*w)
                den += weight^2
            end
            height = num/den
            4norm(height) <= span_tol+4tol || return false
            for (i,u) in enumerate(chain)
                t = uniform ? i/(length(chain)+1) : coordinate(u)/span
                norm(X[u]-X[a]-t*w-4t*(1-t)*height) <= 4tol || return false
            end
            offsets[k] = height
            return true
        end
        quadratic(true) || quadratic(false) || return
    end
    length(station) == length(links) || return
    for f in faces
        t = map(v -> get(station,v,0),m.facets[f])
        i,j = extrema(t)
        i > 0 && (j-i == 1 || (i==1 && j==n)) || return
        count(e -> haskey(rails,e),m.facet_edges[f]) == 1 || return
    end
    return X[cycle],rails,offsets,length(cycle)<length(rim)
end

# Fit each one-sided tangent with polynomials of degrees one through
# four in the distance along the center polygon. The derivative at
# the origin uses Lagrange weights. Compare the jump
# of the two normals with all changes as the stencil grows. This is
# a stability estimate for a ray, not a bound on the unknown surface.
function strip_jump(P,offsets,k,tol)
    n = length(P) ÷ 2
    center(i) = (P[mod1(i,n)]+P[mod1(i,n)+n])/2
    # Both ends can remain smooth while the interior bows abruptly.
    # Evaluate the fitted sections and their transverse derivatives
    # at the same material fraction on the two sides of the station.
    sample(i,t,bent) = center(i) + t*(P[mod1(i+n,2n)]-P[mod1(i,2n)]) +
                  (bent ? (1-4t^2)*offsets[mod1(i,n)] : zero(Vec3))
    between(x,y) = atan(norm(cross(x,y)),dot(x,y))
    function tangent(side,t,bent)
        z = zeros(4)
        p = sample(k,t,bent)
        axis = normalize(P[k+n]-P[k]-(bent ? 8t*offsets[k] : zero(Vec3)))
        prev = zero(Vec3)
        drift = radius = 0.0
        for r in 1:4
            h = norm(center(k+r*side)-center(k+(r-1)*side))
            h > 8tol || return
            z[r] = h + (r == 1 ? 0.0 : z[r-1])
            v = zero(Vec3)
            gain = 0.0
            for i in 1:r
                w = side/z[i]
                for j in 1:r
                    i == j || (w *= z[j]/(z[j]-z[i]))
                end
                v += w*(sample(k+side*i,t,bent)-p)
                gain += abs(w)
            end
            normal = cross(axis,v)
            mag = norm(normal)
            mag > 4tol*gain && isfinite(mag) || return
            r > 1 && (drift += between(prev,normal))
            radius = max(radius,2tol*gain/mag)
            prev = normal
        end
        return prev,drift+radius
    end
    jump = 0.0
    # Separate the motion shared by the rims from that of the
    # fitted profile. A varying bow can mask a common hinge.
    for bent in (false,true), t in (0.0,-0.25,0.25)
        a,b = tangent(-1,t,bent),tangent(1,t,bent)
        (isnothing(a) || isnothing(b)) && return
        turn = between(a[1],b[1])
        turn > ALLOWANCE*(a[2]+b[2]) && (jump = max(jump,turn))
    end
    return jump
end

# A nonorientable component has no global choice of face normals.
# Give each triangle both orientations. Each directed side then
# has one oppositely directed mate across an ordinary internal edge.
function lifted_patch(m,faces)
    parent = collect(1:(6*length(faces)))
    point_id = similar(parent)
    tags = Vector{Triangle}(undef,2*length(faces))
    # A key consists of an edge number and the sense in the first
    # incident triangle. It remains unique through a change of sheet.
    directed = Dict{Tuple{Int,Bool},Int}()
    edge_ids = Int[]
    owner = Int[]
    adjacent = NTuple{2,Int}[]
    for (j,f) in enumerate(faces), flip in (false,true)
        k = 2j-1+flip
        a,b,c = m.facets[f]
        t = flip ? (a,c,b) : (a,b,c)
        point_id[3k-2] = t[1]
        point_id[3k-1] = t[2]
        point_id[3k] = t[3]
        tags[k] = ntuple(3) do i
            e = m.facet_edges[f][flip ? 4-i : i]
            u,v = t[i],t[next_side(i)]
            same = m.edges[e]==(u,v)
            @assert same || m.edges[e]==(v,u)
            key = (e,xor(same,m.neighbors[e][1]!=f))
            first = 3(k-1)+i
            id = get!(directed,key,length(owner)+1)
            if id > length(owner)
                push!(owner,first)
                push!(adjacent,(k,BORDER))
                push!(edge_ids,e)
            else
                prev = owner[id]
                g,h = adjacent[id]
                @assert h==BORDER
                after = 3(g-1)+next_side(prev-3(g-1))
                last = 3(k-1)+next_side(i)
                @assert point_id[prev]==point_id[last] && point_id[after]==point_id[first]
                unite!(parent,prev,last)
                unite!(parent,after,first)
                adjacent[id]=(g,k)
            end
            id
        end
    end
    index = zeros(Int,length(parent))
    coords = Vec3[]
    for slot in eachindex(parent)
        id = find_root(parent,slot)
        if index[id]==0
            push!(coords,m.points[point_id[id]])
            index[id] = length(coords)
        end
        index[slot] = index[id]
    end
    triangles = [ntuple(i->index[3(k-1)+i],3) for k in eachindex(tags)]
    edges = map(owner) do first
        g = cld(first,3)
        i = first-3(g-1)
        t = triangles[g]
        (t[i],t[next_side(i)])
    end
    return Surface(coords,triangles,edges,adjacent,tags),edge_ids
end

# The original side numbers and incidence classes remain unchanged.
# On a nonorientable component there is no distinguished inside.
# Use the locally consistent normals for the ray estimate alone.
function nonorientable_turns!(fit,angle,E)
    m = E.mesh
    any(a -> a[2] == TWISTED,m.neighbors) || return
    parent = collect(eachindex(m.facets))
    # The orientation traversal retains a spanning tree. Its conflicts
    # always join two faces already in the same tree.
    for (f,g) in m.neighbors
        g > 0 && unite!(parent,f,g)
    end
    groups = Dict(find_root(parent,f)=>Int[] for (f,g) in m.neighbors if g==TWISTED)
    for (f,ids) in enumerate(m.facet_edges)
        p = find_root(parent,f)
        haskey(groups,p) || continue
        # Test every incidence, including all arms of a junction.
        if any(e -> m.neighbors[e][2] == JUNCTION || E.partial_contact[e],ids)
            delete!(groups,p)
        else
            push!(groups[p],f)
        end
    end
    tol = max(4E.resolution,128eps(E.size))
    for faces in values(groups)
        edges = unique!(Int[e for f in faces for e in m.facet_edges[f]])
        # A gap or a hole limits the neighborhood like an open side.
        # Preserve its ray choice and examine the regular interior
        # without extending a strip through the missing data.
        interrupted = any(e -> m.neighbors[e][2]==HOLE,edges)
        ribbon = interrupted ? nothing : strip_stations(m,faces,edges,tol,E.settings.straight)
        observed = nothing
        if !isnothing(ribbon)
            P,rails,offsets,perforated = ribbon
            jumps = [strip_jump(P,offsets,k,tol) for k in 1:(length(P)÷2)]
            if !any(isnothing,jumps)
                pitch_turn!(jumps,P,tol)
                if perforated
                    observed = (rails,jumps)
                else
                    for e in edges
                        m.neighbors[e][2] == BORDER && continue
                        fit[e] = :strip
                        angle[e] = haskey(rails,e) ? jumps[rails[e]] : 0.0
                    end
                    continue
                end
            end
        end
        # On an unstructured sheet follow the first rows across the
        # orientation cut in both senses. Keep a turn explained by
        # neither side, and compare the weaker estimate to the wavelength.
        u,ids = lifted_patch(m,faces)
        inner = findall(e -> is_inner(u,e),eachindex(ids))
        walls = first_rows(u,inner,E.settings)
        for i in inner
            e = ids[i]
            turn = walls.stops[i] ? abs(u.turns[i]) : 0.0
            angle[e] = fit[e] === :lifted ? min(angle[e],turn) : turn
            fit[e] = :lifted
        end
        # Keep the local two-sided tests around every opening. A
        # sampled section may reveal a weaker fold missed by either
        # first row. Only raise its estimate on existing inner sides.
        if !isnothing(observed)
            rails,jumps = observed
            for (e,k) in rails
                fit[e] === :lifted || continue
                angle[e] = max(angle[e],jumps[k])
            end
        end
    end
end
