# A surface swept along a line or around an axis has a one-dimensional
# quotient. Find it from mesh edges, without assuming that there are end
# caps, that the profile is convex, or that it is a function of z.
function profile_chain(m, Y, ids, axis, center, tol, radial; minimum_sites=6)
    parent = collect(eachindex(Y))
    for (i,j) in m.edges
        norm(Y[i]-Y[j]) <= 2tol && unite!(parent,i,j)
    end
    label = zeros(Int,length(Y))
    fibers = Vector{Int}[]
    for i in ids
        j = find_root(parent,i)
        if label[j] == 0
            push!(fibers,Int[])
            label[j] = length(fibers)
        end
        label[i] = label[j]
        push!(fibers[label[j]],i)
    end
    nf = length(fibers)
    nf >= minimum_sites || return nothing
    section = [sum(i -> Y[i],f)/length(f) for f in fibers]
    all(i -> norm(Y[i]-section[label[i]]) <= 2tol, ids) || return nothing
    # Some meshing programs divide a quadrilateral into four triangles
    # meeting at a new sample. Those isolated samples are useful for
    # fitting a section but are not themselves rings of mesh edges.
    middle = BitVector(length(fibers[k]) == 1 && !(radial && section[k][2] <= 2tol)
                       for k in eachindex(fibers))
    links = [Int[] for _ in fibers]
    between = Dict{Tuple{Int,Int},Vector{Int}}()
    degree = zeros(Int,length(Y))
    sweep = zeros(nf)
    for (i,j) in m.edges
        a,b = label[i],label[j]
        if middle[a] || middle[b]
            middle[a] && middle[b] && return nothing
            h,k = middle[a] ? (a,b) : (b,a)
            length(links[h]) < 4 || return nothing
            push!(links[h],k)
        elseif a == b
            degree[i] += 1
            degree[j] += 1
            if radial
                x = SurfaceModels.project(m.points[i]-center,axis)
                y = SurfaceModels.project(m.points[j]-center,axis)
                sweep[a] += atan(norm(cross(x,y)),dot(x,y))
            else
                sweep[a] += abs(dot(m.points[i]-m.points[j],axis))
            end
        elseif !(b in links[a])
            norm(section[a]-section[b]) > 16tol || return nothing
            push!(links[a],b)
            push!(links[b],a)
            max(length(links[a]), length(links[b])) <= 2 || return nothing
        end
    end
    for (i,j,k) in m.facets
        a,b,c = label[i],label[j],label[k]
        (middle[a] || middle[b] || middle[c]) && continue
        (a==b) + (b==c) + (c==a) == 1 || return nothing
    end
    for (a,fiber) in enumerate(fibers)
        if middle[a]
            length(links[a]) >= 3 || return nothing
            ends = unique!(links[a])
            length(ends)==2 || return nothing
            i,j = minmax(ends...)
            j in links[i] || return nothing
            push!(get!(Vector{Int},between,(i,j)),a)
        elseif radial
            if section[a][2] <= 2tol
                length(fiber) == 1 && length(links[a]) == 1 || return nothing
            else
                length(fiber) >= 6 && all(i -> degree[i]==2,fiber) || return nothing
                abs(sweep[a]-2pi) <= 1e-8 || return nothing
            end
        else
            # Require a single unbranched chain that does not backtrack.
            length(fiber) >= 2 && count(i -> degree[i]==1,fiber)==2 || return nothing
            all(i -> 1 <= degree[i] <= 2,fiber) || return nothing
            lo,hi = extrema(i -> dot(m.points[i]-center,axis),fiber)
            abs(sweep[a]-(hi-lo)) <= 2tol || return nothing
        end
    end
    for ((i,j),samples) in between
        if radial
            length(samples) >= 6 || return nothing
        end
        u = sum(k -> section[k], samples)/length(samples)
        all(k -> norm(section[k]-u) <= 2tol,samples) || return nothing
        a,b = u-section[i],section[j]-u
        min(norm(a),norm(b)) > 16tol && dot(a,b)>0 || return nothing
        section[first(samples)] = u
        for k in samples
            label[only(fibers[k])] = first(samples)
        end
    end
    main = findall(!,middle)
    length(main) >= 4 || return nothing
    first_end = findfirst(k -> length(links[k])==1,main)
    closed = isnothing(first_end)
    start = closed ? first(main) : main[first_end]
    order = Int[]
    last,k = 0,start
    for _ in eachindex(main)
        push!(order,k)
        next = findfirst(!=(last),links[k])
        isnothing(next) && break
        last,k = k,links[k][next]
        candidates = get(between,minmax(last,k),nothing)
        isnothing(candidates) || push!(order,first(candidates))
        k == start && break
    end
    length(order)==length(main)+length(between) && length(order) >= minimum_sites || return nothing
    return (; order,closed,section,label)
end

function profile_tangent(P, normal, tol, limit)
    length(P) >= 3 || return zero(Vec3)
    if length(P) >= 5
        direction,support = SurfaceModels.enddirection(P,normal,tol,limit)
        support > 0 && return direction
        length(P) >= 7 || return zero(Vec3)
        # An extended elliptical lip can meet a circular or conical
        # wall. Require an overdetermined ellipse and a consistent
        # direction of traversal throughout the observed arc.
        ellipse = SurfaceModels.ellipse_model(P,normal,tol)
        isnothing(ellipse) && return zero(Vec3)
        o,u,w,r,B,l = ellipse
        start = zero(Vec3)
        orientation = 0.0
        for i in eachindex(P)
            x = P[i]-o
            g = B*Vec2(dot(x,u)/r,dot(x,w)/r)+l
            tangent = normalize(g[2]*u-g[1]*w)
            if i == 1
                orientation = sign(dot(tangent,P[2]-P[1]))
                start = orientation*tangent
            end
            tangent *= orientation
            i == 1 || dot(tangent,P[i]-P[i-1]) > 0 || return zero(Vec3)
            i == length(P) || dot(tangent,P[i+1]-P[i]) > 0 || return zero(Vec3)
        end
        return start
    end
    fit = SurfaceModels.primitive(P[1:3],normal,tol)
    if fit.kind == 1
        return SurfaceModels.tangent(fit,P[1],P[2])
    elseif length(P)==4 && SurfaceModels.arc(P,normal,tol,limit)
        return SurfaceModels.tangent(SurfaceModels.primitive(P,normal,tol),P[1],P[2])
    end
    return zero(Vec3)
end

# A line may meet a conic between samples, and may itself turn on
# reaching the first sample past the contact. Fitting through that
# station can manufacture or lose the corner. Fit the conic on six
# other samples. In coordinates along and normal to the measured line
# it has equation u^2 + a*u + b + v*(c+d*u+e*v)=0. A tangent v=m*u
# through the measured station requires a double root in u. Require
# a unique contact point in the gap, with overdetermined fits and
# roundoff-level residuals. This gives only a ray hypothesis.
function contact_turn(line,arc,normal,scale,tol,limit,rivals=nothing)
    length(line)>=4 && length(arc)>=7 || return NaN
    point=first(line)
    width=norm(last(arc)-point)
    width>100tol || return NaN
    norm(point-line[2])>tol || return NaN
    u=normalize(point-line[2])
    v=cross(normal,u)
    noise=512eps(scale)/width
    all(i->dot(line[i-1]-line[i],u)>tol &&
           abs(dot(line[i]-point,v))<=noise*width,3:4) || return NaN
    x=[dot(q-point,u)/width for q in arc[2:7]]
    y=[dot(q-point,v)/width for q in arc[2:7]]
    first(x)>0 && minimum(diff(x))>0 || return NaN
    # If the first conic sample still lies on the incoming line, a
    # corner at that sample and a tangent reached earlier can agree on
    # every measured point. Do not introduce an extra corner here.
    radius=max(tol/width,noise)
    on_line=abs(first(y))<=radius
    maximum(abs,y)>radius || return NaN
    A=hcat(ones(6),x,y,x.*y,y.^2)
    cond(A)<1e6 || return NaN
    z=A\(-x.^2)
    b,a,c,d,e=z
    # The conic can already pass through the station. Bound the
    # linear and quadratic terms throughout its tolerance disk.
    # A gap is resolved only if the constant term dominates both.
    abs(b)>radius*hypot(a,c)+radius^2*(1+abs(d)+abs(e)) || return NaN
    dy=c.+d.*x.+2 .* e .* y
    minimum(dy)*maximum(dy)>0 || return NaN
    maximum(abs,(A*z+x.^2)./dy)<=noise || return NaN
    # On the chosen branch, the derivative in v cannot vanish
    # between the point of contact and the final conic sample.
    C=c^2-4b*e
    D=a*c-2b*d
    F=a^2-4b
    delta=D^2-C*F
    C>noise && delta>noise*(1+D^2+abs(C*F)) || return NaN
    q=-D-copysign(sqrt(delta),D)
    angle=NaN
    for m in (q/C,F/q)
        h=1+d*m+e*m^2
        abs(h)>sqrt(eps()) || continue
        t=-(a+c*m)/(2h)
        0<t<first(x) || continue
        (c+d*t+2*e*m*t)*first(dy)>0 || continue
        if d^2>4*e
            s=clamp((2a*e-c*d)/(d^2-4*e),t,last(x))
            (c+d*s)^2-4*e*(s^2+a*s+b)>noise || continue
        end
        if on_line
            if !isnothing(rivals)
                mask,i,j=rivals
                mask[i]=mask[j]=true
            end
            return NaN
        end
        isnan(angle) || return NaN
        angle=abs(atan(m))
    end
    angle<limit || return NaN
    angle<=8noise/first(x) && return 0.0
    return angle>16tol/(width*first(x)) ? angle : NaN
end

# A conic through three collinear samples can be a pair of lines.
# Never let the order of the two trials resolve competing contacts.
function unique_contact(a,b)
    isfinite(a)==isfinite(b) && return NaN
    return isfinite(a) ? a : b
end

# An edge joining distinct levels of a verified revolution crosses a
# band. Section turns on ring edges themselves are always nonnegative.
const CROSS_BAND = -1.0

# Confirm a translated strip of four-triangle cells. Each fan center
# is a sample of the same transverse section at every repeat. Its
# spokes need not be flat, but none lies on a translation of a corner.
# Check the complete incidences, axial levels and transverse order.
function translated_fans(m,ids,graph,axis,tol)
    order,closed,P,label=graph
    width=length(order)
    !closed && isodd(width) && width>=9 || return false
    rails=(width+1)÷2
    rows=(length(ids)-rails)÷width
    rows>=3 && length(ids)==width*rows+rails &&
        length(m.facets)==4rows*(rails-1) || return false
    first=P[order[1]]
    along=P[order[end]]-first
    norm(along)>16tol || return false
    u=normalize(along)
    all(i->dot(P[order[i+1]]-P[order[i]],u)>16tol,1:width-1) || return false
    # A flat grid with equal raised centers can agree just as well
    # with the sweep in the other direction.
    maximum(i->norm(cross(P[order[i]]-first,u)),3:2:width-2)>16tol || return false
    at(i)=dot(m.points[i],axis)
    ends(k)=sort!([at(i) for i in ids if label[i]==k])
    a,b=ends(order[1]),ends(order[end])
    length(a)==length(b)==rows+1 || return false
    levels=(a+b)/2
    minimum(diff(levels))>16tol || return false
    place=zeros(Int,length(P))
    for (j,k) in enumerate(order)
        place[k]=j
    end
    column(i)=place[label[i]]
    index=zeros(Int,length(m.points))
    seen=falses(width,rows+1)
    for i in ids
        t=at(i)
        j=column(i)
        iszero(j) && return false
        if isodd(j)
            r=searchsortedfirst(levels,t-2tol)
            r<=rows+1 && abs(levels[r]-t)<=2tol || return false
        else
            r=searchsortedlast(levels,t)
            1<=r<=rows && min(t-levels[r],levels[r+1]-t)>2tol || return false
        end
        seen[j,r] && return false
        seen[j,r]=true
        index[i]=r
    end
    # The two corner vertices span one of the four sides. Reject a
    # duplicated side even if the total number of triangles is right.
    mask=zeros(UInt8,rails-1,rows)
    for f in m.facets
        k=findfirst(i->iseven(column(i)),f)
        isnothing(k) && return false
        c,a,b=f[k],f[mod1(k+1,3)],f[mod1(k+2,3)]
        j,r=column(c),index[c]
        abs(column(a)-j)==abs(column(b)-j)==1 || return false
        x,y=index[a]-r,index[b]-r
        x in (0,1) && y in (0,1) || return false
        (x==y) ⊻ (column(a)==column(b)) || return false
        bit=x==y ? x : column(a)<j ? 2 : 3
        mask[j÷2,r] |= 0x01 << bit
    end
    return all(==(0x0f),mask)
end

# A fan center may lie exactly on the tangent continuation across
# a rail while its other endpoint does not. Fit a quadratic through
# each rail, center and next rail, in the same section coordinates.
# A resolved jump is a rival to a seam mark, never a ray proposal.
function fan_competitors!(rivals,graph,axis,tol,certain)
    order,_,P,_=graph
    x=normalize(P[order[end]]-P[order[1]])
    y=cross(axis,x)
    function slope(u,v)
        h,l=dot(u,x),dot(v,x)
        # h and l have the same sign, with |l|>|h|>16tol.
        s=((l/h)*dot(u,y)-(h/l)*dot(v,y))/(l-h)
        # Sum of absolute weights of the three ordinates, allowing
        # a displacement in the abscissa at the measured slope.
        loss=2tol*abs(l/h/(l-h))*(1+abs(s))
        return s,loss
    end
    for i in 3:2:length(order)-2
        k=order[i]
        a,b=P[order[i-1]]-P[k],P[order[i+1]]-P[k]
        norm(cross(a,b))<=2tol*(norm(a)+norm(b)) || continue
        left,e=slope(a,P[order[i-2]]-P[k])
        right,f=slope(b,P[order[i+2]]-P[k])
        abs(left-right)>certain*(e+f) && (rivals[k]=true)
    end
end

function profile_angles!(turn, E, ids, axis, center, tol, radial, unit, unresolved)
    m = E.mesh
    Y = zeros(Vec3,length(m.points))
    for i in ids
        x = m.points[i]-center
        u = SurfaceModels.project(x,axis)
        Y[i] = radial ? Vec3(dot(x,axis),norm(u),0.0) : u
    end
    graph = profile_chain(m,Y,ids,axis,center,tol,radial)
    isnothing(graph) && return false
    order,closed,P,label = graph
    normal = radial ? Vec3(0,0,1) : axis
    n = length(order)
    angles = fill(NaN,length(P))
    check_hinge = falses(length(P))
    rivals = falses(length(P))
    arc=false
    contacts=Pair{Int,Float64}[]
    for (i,k) in enumerate(order)
        function samples(sign)
            return [P[order[mod1(j,n)]] for j in i:sign:(i+min(n-1,6)*sign) if closed || 1<=j<=n]
        end
        left,right = samples(-1),samples(1)
        if !radial && !closed && min(length(left),length(right))>=4
            first_contact=contact_turn(left,right,normal,E.size,tol,E.settings.straight,
                                       (rivals,k,order[i+1]))
            last_contact=contact_turn(right,left,normal,E.size,tol,E.settings.straight,
                                       (rivals,k,order[i-1]))
            contact=unique_contact(first_contact,last_contact)
            isfinite(contact) && push!(contacts,k=>contact)
        end
        # For an elliptical arc the small singular value separating
        # ellipses from circles can itself be smaller than the position
        # allowance. Test the measured coordinates first. Use the full
        # allowance for the final screen on angular resolution.
        function tangent_at(points)
            tight = sqrt(eps())*E.size
            u = profile_tangent(points,normal,tight,E.settings.steepest_turn)
            if iszero(u) && tol>tight
                return profile_tangent(points,normal,tol,E.settings.steepest_turn)
            end
            return u
        end
        a = tangent_at(left)
        b = tangent_at(right)
        (iszero(a) || iszero(b)) && continue
        # Screen out jumps indistinguishable from chord-direction error.
        theta = atan(norm(cross(a,b)),-dot(a,b))
        if !radial && !closed
            # Two independently supported tangent directions, one on
            # a curved arc, take precedence over an approximate graph.
            arc |= max(norm(cross(a,left[2]-left[1])),norm(cross(b,right[2]-right[1])))>16tol
        end
        chord(A) = min(norm(A[2]-A[1]),norm(A[3]-A[2]))
        error = 8tol/min(chord(left),chord(right))
        # Two independently straight stretches can expose a shallow
        # ridge far below the nominal mesh resolution. Keep that ray
        # hypothesis separate from the decision about the wall.
        line_tol = 16eps(E.size)
        straight(A) = length(A) >= 4 && SurfaceModels.primitive(A[1:4],normal,line_tol).kind == 1
        # Angular noise also reflects the spacing of the original
        # coordinates before centering, especially far from the origin.
        resolved = straight(left) && straight(right) &&
                   theta > 8max(unit,eps(E.size))/min(norm(left[4]-left[1]),norm(right[4]-right[1]))
        if theta > 2error || resolved
            angles[k] = theta
            check_hinge[k] = theta <= 2error
        elseif theta < error
            angles[k] = 0.0
        end
    end
    if !radial && !closed
        # A remote, smooth arc need not invalidate a section check on
        # isolated close returns. Never move an established tangent,
        # add any ray on arc evidence, or contradict a resolved turn.
        sparse=false
        if arc && 9<=n<=min(E.settings.view_facets,Settings().view_facets) &&
           any(isfinite,angles)
            steps=norm.(diff(P[order]))
            sparse=minimum(steps)*E.settings.uneven<upper_median(steps)
        end
        proposal=(!arc || sparse) ? supported_profile(P[order],axis,E,tol) : nothing
        function consistent(j)
            t=angles[order[j]]
            return !isfinite(t) || !isfinite(proposal[j]) || (iszero(t)==iszero(proposal[j]))
        end
        if !isnothing(proposal) && (!arc || all(consistent,eachindex(order)))
            for j in 2:(n-1)
                isfinite(angles[order[j]]) && continue
                isfinite(proposal[j]) || continue
                arc && !iszero(proposal[j]) && continue
                angles[order[j]]=proposal[j]
                check_hinge[order[j]]=false
            end
        end
    end
    for (k,t) in contacts
        isfinite(angles[k]) && angles[k]>=E.settings.straight && continue
        angles[k]=t
        check_hinge[k]=false
    end
    sampled = radial && any(isfinite,angles)
    translated = !radial && any(isfinite,angles) && translated_fans(m,ids,graph,axis,tol)
    translated && fan_competitors!(rivals,graph,axis,tol,E.settings.certain)
    # A tangent fit can cross several short ramps before finding
    # enough points. If it succeeds anywhere, the local section
    # would also prevent the later station test from running.
    radial && !closed && stepped_section!(angles,check_hinge,P,order,tol)
    for (e,(i,j)) in enumerate(m.edges)
        if label[i] == label[j]
            k = label[i]
            unresolved[e] |= rivals[k]
            # In a thin section, roundoff in the average of a whole
            # ring can mimic a tiny jump. Only retain that weak ray
            # when the directly measured hinge confirms its size.
            angle = angles[k]
            if check_hinge[k] && abs(abs(m.turns[e])-angle) > E.settings.straight*angle
                continue
            end
            turn[e] = angle
        elseif translated && is_inner(m,e) && abs(m.turns[e])+TIE<E.settings.steepest_turn
            turn[e] = CROSS_BAND
        elseif sampled
            # This chord crosses a band. A meridian of a sampled
            # revolution does not add a corner to its section.
            x = SurfaceModels.project(m.points[i]-center,axis)
            y = SurfaceModels.project(m.points[j]-center,axis)
            if dot(x,y) > cos(E.settings.steepest_turn)*norm(x)*norm(y)
                turn[e] = CROSS_BAND
            end
        end
    end
    return true
end

include("screw.jl")
include("annuli.jl")
include("corrugation.jl")

function profile_turns(E,normals,unit,planes,unresolved,varying=nothing,source=nothing,power=0)
    m = E.mesh
    turn = fill(NaN,length(m.edges))
    length(m.points) >= 12 && all(n -> n[2]>=0 || n[2]==GAP,m.neighbors) || return turn
    mask = falses(length(m.points))
    for (i,j,k) in m.facets
        mask[i] = mask[j] = mask[k] = true
    end
    ids = findall(mask)
    X = m.points
    center = sum(i -> X[i],ids)/length(ids)
    tol = max(4E.resolution, sqrt(eps())*E.size)
    annular_turns!(turn,E,ids,planes,tol) && return turn
    screw_turns!(turn,E,ids,planes,min(tol,8eps(Float32)*E.size)) && return turn
    if any(n -> n[2]==GAP,m.neighbors)
        joined_rims!(turn,E,source,power)
        return turn
    end
    # For a translation each facet contains the axis direction. For a
    # revolution the second moments in its perpendicular plane agree.
    N = sum(n -> n*n',normals)/length(normals)
    v,V = eigen(Symmetric(Matrix(N)))
    if v[1] < 1e-6v[3] && v[2] > 1e-6v[3]
        corrugated_turns!(turn,E,ids,center,tol) && return turn
        profile_angles!(turn,E,ids,Vec3(V[:,1]),center,tol,false,unit,unresolved) && return turn
    end
    C = sum(i -> (X[i]-center)*(X[i]-center)',ids)/length(ids)
    w,W = eigen(Symmetric(Matrix(C)))
    a,b = w[2]-w[1],w[3]-w[2]
    if min(a,b) < 1e-5w[3] && max(a,b) > 1e-5w[3]
        profile_angles!(turn,E,ids,Vec3(W[:,a < b ? 3 : 1]),center,tol,true,unit,unresolved) && return turn
    end
    # A sample added at the center of a curved cell tips the side
    # normals out of the plane normal to a translation. In a symmetric
    # sweep the direction is still a principal axis of the vertices.
    if any(x -> x[2]==0,m.neighbors)
        # A very shallow roof can project to a line in either direction
        # within the nominal allowance. Try the axis actually contained
        # in the faces first so a measurable fold cannot disappear.
        mismatch(k) = maximum(n -> abs(dot(n,Vec3(W[:,k]))),normals)
        for k in sort!([1,2,3];by=mismatch)
            t = Vec3(W[:,k])
            parallel = count(m.edges) do (i,j)
                norm(SurfaceModels.project(X[i]-X[j],t)) <= 2tol
            end
            parallel >= 4 || continue
            profile_angles!(turn,E,ids,t,center,tol,false,unit,unresolved) && return turn
        end
    end
    radial_corners!(turn,E,planes,tol,varying)
    return turn
end

# A line or circle through a sample v = 0 has equation
# n⋅v = b ||v||². For a smooth radius as a function of height,
# b can vary smoothly along the axis. Project out the squared
# chord and successive powers of the normalized axial coordinate
# multiplied by it. A remaining linear term measures the tangent.
function radial_tangent(z,r,band,z0,r0,tol)
    far = filter(i->abs(z[i]-z0)>4tol,band)
    length(far)>=6 || return nothing
    s = z[far] .- z0
    y = r[far] .- r0
    x = sort(abs.(s))
    width=last(x)
    width>100tol || return nothing
    maximum(diff(pushfirst!(x,0.)))+4tol < width/3 || return nothing
    # Points sampled around the same ring give only one independent
    # height. Do not count them as extra data for a flexible fit.
    positions=0
    last_z=0.
    for height in x
        if height-last_z>4tol
            last_z=height
            positions+=1
        end
    end
    x = s/width
    y /= width
    l = x.^2 .+ y.^2
    function estimate(A)
        F=qr(A)
        minimum(abs,diag(F.R))>sqrt(eps())*norm(l) || return nothing
        Q=Matrix(F.Q)
        q=x-Q*(Q'*x)
        tangent=Vec2(dot(q,x),dot(q,y))
        scale=norm(tangent)
        budget=tol*sum(abs,q)/width
        scale>budget && tangent[1]>budget || return nothing
        return Q,tangent/scale,asin(budget/scale)
    end
    basis=reshape(l,:,1)
    for i in 1:6
        positions>=2i+4 || return nothing
        current=estimate(basis)
        isnothing(current) && return nothing
        Q,direction,error=current
        gap=direction[1]*y-direction[2]*x
        fit=Q*(Q'*gap)
        if maximum(abs,gap-fit)<=tol/width
            # Reject a sampled vertical tangent or a change of branch.
            all(k->2y[k]*fit[k]<direction[1]*l[k],eachindex(l)) || return nothing
            # Slightly perturbed rings can supply many heights but
            # little independent information on the tangent. Allow
            # both the next odd and the next even term in the chord
            # coefficient. For any such fit with the same residual
            # limit, the projection q annihilates the enlarged basis.
            # Thus the sine of the tangent error is at most budget/scale.
            # The first component test excludes the opposite direction.
            extra=basis[:,end].*x
            check=estimate(hcat(basis,extra,extra.*x))
            isnothing(check) && return nothing
            _,probe,margin=check
            return atan(direction[2],direction[1]),error,atan(probe[2],probe[1]),margin
        end
        i<6 && (basis=hcat(basis,basis[:,end].*x))
    end
    return nothing
end

function radial_corners!(turn,E,planes,tol,varying=nothing)
    pairs=SurfaceModels.cap_pairs(E,planes,tol)
    length(pairs)==1 || return
    A,B=only(pairs)
    q=SurfaceModels.radial_samples(E,planes,A,B,tol)
    isnothing(q) && return
    (; levels, rings, id, I, z, r) = q
    length(levels)>=3 && any(i->id[i]==0,I) || return
    heights=z[I]
    bends=zeros(length(levels))
    for k in 2:length(levels)-1
        z0 = levels[k]
        r0 = sum(r[rings[k]])/length(rings[k])
        lo=searchsortedfirst(heights,levels[k-1]-2tol)
        hi=searchsortedlast(heights,levels[k+1]+2tol)
        left=I[lo:searchsortedfirst(heights,z0)-1]
        right=I[searchsortedlast(heights,z0)+1:hi]
        a=radial_tangent(z,r,left,z0,r0,tol)
        b=radial_tangent(z,r,right,z0,r0,tol)
        (isnothing(a) || isnothing(b)) && continue
        jump=a[1]-b[1]
        abs(jump)>E.settings.certain*(a[2]+b[2]) || continue
        # The enlarged fits must retain the same signed jump.
        sign(jump)*(a[3]-b[3])>a[4]+b[4] && (bends[k]=abs(jump))
    end
    if !any(>(0),bends)
        isnothing(varying) && return
        meridian_shoulder(heights,r[I],levels,tol) || return
        # A smooth alternative can oppose a guess on the lateral
        # wall. Preserve both rims and every resolved jump.
        for (e,(i,j)) in enumerate(E.mesh.edges)
            q.side[i] && q.side[j] && is_inner(E.mesh,e) || continue
            id[i]==id[j] && id[i] in (1,length(levels)) && continue
            abs(E.mesh.turns[e])+TIE<E.settings.steepest_turn && (varying[e]=true)
        end
        return
    end
    for (e,(i,j)) in enumerate(E.mesh.edges)
        id[i]==id[j]>0 && bends[id[i]]>0 && (turn[e]=bends[id[i]])
    end
end

# A rotationally symmetric shoulder need not be in the one-sided
# tangent family. Use the actual axial positions across the *entire*
# profile. A quadratic and a single localized bend or oscillation have
# six parameters. Require at least nine separately sampled heights,
# a positive radius between samples and both RMS and max residual tests.
function meridian_shoulder(z,r,levels,tol)
    span=last(z)-first(z)
    span>100tol || return false
    s=(z .- first(z))/span
    h=maximum(diff(s))
    h>0 && 7h<1-TIE || return false
    B=hcat((1 .-s).^2,2s.*(1 .-s),s.^2)
    cond(B)<1e4 || return false
    F=qr(B)
    Q=Matrix(F.Q)
    y=r-Q*(Q'*r)
    budget=sqrt(length(r))*tol/2
    profile_error(y)>budget || return false
    # Each localized bend g lies in [0,1]. If the fitted amplitude
    # is a, the Bernstein coefficients of the remaining quadratic
    # H*(r-a*g) differ from H*r by at most |a|*norm(H,Inf) entrywise.
    # Reserve |a| for the bend itself, including a negative amplitude.
    H=F.R\Q'
    bound=(minimum(H*r)-100tol)/(1+opnorm(H,Inf))
    if bound>0
        x=1 .+ s/h
        centers=1 .+ (levels[2:end-1] .- first(z))/(span*h)
        for kind in 1:4
            bend_residual(Q,y,centers,x,last(x),kind;amplitude=bound)<=budget && return true
        end
    end
    # A smooth harmonic may also look like several narrow ridges.
    # Insist on at least four axial samples per period, even over the
    # largest gap. A single common wave must explain every radius.
    x=2s .-1
    err,f=oscillation_fit(x,r,B)
    err<=budget && 2f*h<pi/2 || return false
    A=hcat(B,sin.(f*x),cos.(f*x))
    cond(A)<1e4 || return false
    c=A\r
    return minimum(c[1:3])-hypot(c[4],c[5])>100tol && profile_error(r-A*c)<=budget
end
