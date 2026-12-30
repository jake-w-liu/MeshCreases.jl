# On a shallow sheet a second surface can dispute a mark. Two
# separate fits revise the ray guesses and never supply a mark.
module SheetModels

using LinearAlgebra, StaticArrays
using ..MeshCreases: SurfaceModels, is_inner, area_vector, height_over, TIE, ALLOWANCE,
                     CreaseSelection, ProfileSelection, working_wave

struct Chart
    input::Vector{Int}  # input side for each mesh edge
    competitor::Union{Nothing,NTuple{2,Float64}}
    line::BitSet       # single supported fold in mesh indices, if any
end

# Adjacent segments may meet only at their shared endpoint. For
# disjoint segments require a strict separating axis. All projections
# are in coordinates scaled by the radius of the sample cloud.
function simple_border(X,cycle)
    b = length(cycle)
    b>=6 || return false
    p = [SVector(X[i][1],X[i][2]) for i in cycle]
    next(i) = i==b ? 1 : i+1
    cross2(u,v) = u[1]*v[2]-u[2]*v[1]
    function separates(a,c,d,e)
        v = c-a
        h,k = cross2(v,d-a),cross2(v,e-a)
        return min(h,k)>TIE || max(h,k)< -TIE
    end
    for i in 1:b
        a,c = p[i],p[next(i)]
        u,v = c-a,p[next(next(i))]-c
        norm(u)>TIE || return false
        dot(u,v)>0 || abs(cross2(u,v))>TIE || return false
        for j in i+2:b
            i==1 && j==b && continue
            d,e = p[j],p[next(j)]
            any(k -> max(a[k],c[k])+TIE<min(d[k],e[k]) ||
                     max(d[k],e[k])+TIE<min(a[k],c[k]), 1:2) && continue
            separates(a,c,d,e) || separates(d,e,a,c) || return false
        end
    end
    return true
end

# One oriented disk. Check the link of every vertex by walking from
# face to face around that vertex. A split fan, repeated side, unused
# point, hole or nonmanifold edge invalidates the entire chart.
function connected_fans(m)
    v = length(m.points)
    incident = zeros(Int,v)
    seed = zeros(Int,v)
    for (i,f) in enumerate(m.facets), a in f
        incident[a] += 1
        seed[a] = i
    end
    visited = zeros(Int,length(m.facets))
    stack = Int[]
    for a in eachindex(incident)
        iszero(incident[a]) && return false
        push!(stack,seed[a])
        while !isempty(stack)
            i = pop!(stack)
            visited[i]==a && continue
            visited[i] = a
            incident[a] -= 1
            for e in m.facet_edges[i]
                a in m.edges[e] || continue
                f,g = m.neighbors[e]
                g>0 && push!(stack,i==f ? g : f)
            end
        end
        iszero(incident[a]) || return false
    end
    return true
end

function chart(m)
    points = m.points
    length(points)>=30 || return nothing
    length(points)+length(m.facets)==length(m.edges)+1 || return nothing
    any(p -> p[2]<0,m.neighbors) && return nothing
    rim = findall(p -> iszero(p[2]),m.neighbors)
    isempty(rim) && return nothing
    center = sum(points)/length(points)
    radius = maximum(p -> norm(p-center),points)
    radius>0 && isfinite(radius) || return nothing
    X = [(p-center)/radius for p in points]
    M = sum(p -> p*p',X)
    e = eigen(Symmetric(Matrix(M)))
    e.values[2]>sqrt(eps(Float64))*e.values[3] || return nothing
    e.values[1]<.05^2*e.values[2] || return nothing
    n = SVector{3,Float64}(e.vectors[:,1])
    orientation = sign(dot(n,area_vector(X,first(m.facets))))
    for tri in m.facets
        w = area_vector(X,tri)
        orientation*dot(n,w)>max(TIE,cospi(1/6)*norm(w)) || return nothing
    end
    # Every triangle projects with the same orientation. With a simple
    # projected boundary the winding number inside is one, so no two
    # open triangles can overlap.
    R = SMatrix{3,3,Float64}(e.vectors[:,3:-1:1]')
    Y = [R*p for p in X]
    cycle = SurfaceModels.simplecycle(m.edges[rim])
    simple_border(Y,cycle) && connected_fans(m) || return nothing
    return Y,radius
end

# Construct a C² graph through every sample. Start on a plane
# halfway between the extreme heights. At sample i add a bump
# (zᵢ - mid) * max(1 - (distance/r)^2, 0)^3. Its maximum slope is
# (6/√5)(4/5)^2 * |zᵢ - mid| / r < 2δ/r. Its Hessian has norm at
# most 6δ/r². Disjoint supports keep both bounds for the full graph.
# The distance and curvature limits below are in mesh units.
function smooth_competitor(m,X,radius,steepest)
    lo,hi = extrema(p -> p[3],X)
    delta = (hi-lo)/2 + TIE
    distance(p,q) = hypot(p[1]-q[1],p[2]-q[2])
    h = minimum(e -> distance(X[e[1]],X[e[2]]),m.edges)
    r = h/2 - TIE
    2delta < r*tan(min(pi/4,steepest/2)) || return nothing
    # Check projected spacing also between vertices that do not
    # share an edge. Cells have side h. All pairs closer than 2r
    # have to occur in the same cell or adjacent cells.
    boxes = Dict{NTuple{2,Int},Vector{Int}}()
    cell(v) = floor(Int,v/h)
    for (i,p) in enumerate(X)
        a,b = cell(p[1]),cell(p[2])
        for u in a-1:a+1, v in b-1:b+1
            ids = get(boxes,(u,v),nothing)
            isnothing(ids) && continue
            all(j -> distance(p,X[j])>2r+TIE,ids) || return nothing
        end
        push!(get!(() -> Int[],boxes,(a,b)),i)
    end
    # Inside each triangle the graph height lies between mid and
    # at most one sample height. Bound the difference from the panel
    # by comparing these endpoints with all three triangle heights.
    # For long skinny triangles the full height range is also safe.
    displacement = delta
    for tri in m.facets
        a,b,c = map(i -> X[i],tri)
        # Use a circular bound. The two in-plane eigenvectors can
        # rotate freely when their eigenvalues coincide.
        center = (a+b+c)/3
        reach = max(distance(center,a),distance(center,b),distance(center,c))+r+TIE
        if reach>=7h
            displacement = 2delta
            break
        end
        cells(k) = cell(center[k]-reach):cell(center[k]+reach)
        for u in cells(1), v in cells(2)
            ids = get(boxes,(u,v),nothing)
            isnothing(ids) && continue
            for i in ids
                distance(center,X[i])<=reach || continue
                t = X[i][3]
                displacement = max(displacement,abs(t-a[3]),abs(t-b[3]),abs(t-c[3]))
            end
        end
    end
    return ((displacement+TIE)*radius,6delta/(r^2*radius))
end

function connectivity(m)
    adjacent = [Int[] for _ in m.points]
    boundary = falses(length(m.points))
    index = Dict{NTuple{2,Int},Int}()
    for (k,(i,j)) in enumerate(m.edges)
        index[minmax(i,j)] = k
        if is_inner(m,k)
            push!(adjacent[i],j)
            push!(adjacent[j],i)
        else
            boundary[i] = boundary[j] = true
        end
    end
    length(index)==length(m.edges) || return nothing
    return (;index,adjacent,boundary,m)
end

# Follow an interior line only when its continuation is unique in
# both directions. Stop at the first border or ambiguous vertex.
function paths(X,topology)
    (;adjacent,boundary) = topology
    proj(p) = SVector(p[1],p[2])
    directions = Dict{Tuple{Int,Int},Int}()
    for (j,ids) in enumerate(adjacent)
        (boundary[j] || length(ids)>96) && continue
        d = [normalize(proj(X[k]-X[j])) for k in ids]
        for (k,i) in enumerate(ids)
            next = 0
            for l in eachindex(d)
                if dot(d[k],d[l]) < -cos(.05)-TIE
                    if next!=0
                        next=0
                        break
                    end
                    next=ids[l]
                end
            end
            next!=0 && (directions[(i,j)]=next)
        end
    end
    proposals = Vector{Int}[]
    visited = zeros(Int,length(X))
    serial = 0
    for start in findall(boundary), second in adjacent[start]
        serial += 1
        visited[start] = visited[second] = serial
        line = [start,second]
        while !boundary[last(line)]
            i,j = line[end-1],line[end]
            k = get(directions,(i,j),0)
            k!=0 && get(directions,(k,j),0)==i && visited[k]!=serial || break
            visited[k] = serial
            push!(line,k)
        end
        length(line)>=7 && boundary[last(line)] && last(line)>start && push!(proposals,line)
    end
    return proposals
end

function local_chart(X,topology,line)
    x0 = sum(i -> X[i],line)/length(line)
    v = [SVector(p[1]-x0[1],p[2]-x0[2]) for p in X]
    M = sum(i -> v[i]*v[i]',line)
    e = eigen(Symmetric(Matrix(M)))
    e.values[1]<.05^2*e.values[2] || return nothing
    along = SVector{2,Float64}(e.vectors[:,2])
    across = SVector(-along[2],along[1])
    s = [dot(p,along) for p in v]
    x = [dot(p,across) for p in v]
    distances = diff(s[line])
    all(>(0.),distances) || all(<(0.),distances) || return nothing
    span = abs(s[first(line)]-s[last(line)])
    spread = maximum(abs,x[line])
    spread*(length(line)-1)<.05span || return nothing
    outside = trues(length(X))
    outside[line] .= false
    minimum(abs, x[outside])>2spread || return nothing
    # Apart from the line itself, no side may cross it.
    for (a,b) in keys(topology.index)
        outside[a] && outside[b] && x[a]*x[b]<0 && return nothing
    end
    offsets = Float64[]
    for (i,j) in zip(line,@view(line[2:end]))
        m = topology.m
        edge = topology.index[minmax(i,j)]
        u,w = map(f -> x[sum(m.facets[f])-i-j],m.neighbors[edge])
        u*w<0 || return nothing
        push!(offsets,abs(u),abs(w))
    end
    sort!(offsets)
    h = (offsets[length(line)-1]+offsets[length(line)])/2
    h>TIE && span>4h || return nothing
    x ./= h
    s ./= h
    minimum((count(>(1.5),x),count(<(-1.5),x)))>=15 || return nothing
    z = [p[3]/h for p in X]
    return (;s,x,z,outside)
end

# Scale all columns before factoring. A missing or poorly conditioned
# fit cannot support a choice, including when it is a competing model.
function regression(A,b)
    m,n = size(A)
    m>=n+3 || return nothing
    d = [norm(col) for col in eachcol(A)]
    minimum(d)>0 && all(isfinite,d) || return nothing
    q = qr(A./d')
    R = q.R
    sig = svdvals(R)
    last(sig)>TIE*first(sig) || return nothing
    coef = (q\b)./d
    resid = norm(A*coef-b)
    all(isfinite,coef) && isfinite(resid) || return nothing
    return (;coef,resid,R,d)
end

# Estimate the intersection from either side with the entire
# candidate line held out. Its uncertainty, in spacing units,
# must fit in the same cell as the observed line.
function locates(data,H,jump)
    (;x,z,outside) = data
    design = hcat(H,sign.(x)/2)[outside,:]
    fit = regression(design,z[outside])
    isnothing(fit) && return false
    u,t = fit.coef[end-1:end]
    abs(u-jump)<abs(jump)/3 || return false
    center = -t/u
    gradient = zeros(length(fit.coef))
    gradient[end-1] = -center/u
    gradient[end] = -1/u
    sigma = fit.resid / sqrt(size(design,1)-size(design,2))
    uncertainty = sigma*norm(fit.R'\(gradient./fit.d))
    return abs(center)+2uncertainty+maximum(abs,x[.!outside])<minimum(abs,x[outside])/2-TIE
end

# A narrower, smooth turn can fit between the two rows nearest
# the line. In a resolved graph it lifts the center heights in
# the direction of the signed jump. Compare this displacement
# with the unexplained scatter after allowing an offset.
function favors_shoulder(data,B,H,full,slack)
    (;x,z,outside) = data
    j = last(full.coef)
    lift = Float64.(.!outside)
    fit = regression(hcat(H,lift),z)
    isnothing(fit) && return true
    freedom = length(z)-size(H,2)-1
    margin = 4/freedom
    rss = full.resid^2
    if j*last(fit.coef)>0 && rss>(1+margin)*fit.resid^2+slack^2
        return true
    end
    # Transverse curvature can cancel that displacement in an affine
    # fit. Require independent support for both curvature and lift.
    if size(B,2)==3
        T = hcat(H,x.^2)
        curved = regression(T,z)
        joint = regression(hcat(T,lift),z)
        (isnothing(curved) || isnothing(joint)) && return true
        threshold = (1+4/(freedom-1))*joint.resid^2+slack^2
        if joint.coef[end-2]*joint.coef[end]>0 &&
           min(curved.resid^2,fit.resid^2)>threshold
            return true
        end
    end
    for width in (.5,1.)
        alt = regression(hcat(B,shoulder.(x,width)),z)
        (isnothing(alt) || rss>(1+margin)*alt.resid^2+slack^2) && return true
    end
    return false
end

shoulder(t,w) = abs(t)>=w ? abs(t)/2 : w*(3+6*(t/w)^2-(t/w)^4)/16

function supports(data,quad)
    (;s,x,z) = data
    B = quad ? hcat(ones(length(x)),x,s,x.^2,x.*s,s.^2) : hcat(ones(length(x)),x,s)
    H = hcat(B,abs.(x)/2)
    full = regression(H,z)
    isnothing(full) && return false
    jump = last(full.coef)
    err = full.resid
    slack = sqrt(length(x))*TIE
    err+slack<sqrt(length(x))*abs(jump) && abs(jump)<.5 || return false
    locates(data,H,jump) || return false
    function persists(fit)
        return !isnothing(fit) && abs(last(fit.coef)-jump)<abs(jump)/3
    end
    region = TIE*max(maximum(abs,s),1.)
    for mask in (abs.(x).>1.5+TIE,abs.(x).<4.5-TIE,s.< -region,s.>region)
        persists(regression(H[mask,:],z[mask])) || return false
    end
    # Check against both an ordinary bend and a rounded shoulder.
    # With a quadratic background require the same jump even when
    # the smooth part is allowed two further orders.
    C = hcat([s.^i .* x.^(j-i) for j in 0:4 for i in 0:j]...)
    favors_shoulder(data,B,H,full,slack) && return false
    for candidate in (C[:,1:6],C,hcat(B,shoulder.(x,2.)))
        alt = regression(candidate,z)
        !isnothing(alt) && alt.resid>err+slack || return false
    end
    return !quad || persists(regression(hcat(C,abs.(x)/2),z))
end

# Keep only a unique supported path. Bound the work on dense grids.
# If the full set would exceed the budget, consider no lines at all.
function fold(X,topology)
    result = BitSet()
    candidates = paths(X,topology)
    length(candidates)>div(1<<20,length(X)) && return result
    for line in candidates
        data = local_chart(X,topology,line)
        isnothing(data) && continue
        (supports(data,false) || supports(data,true)) || continue
        isempty(result) || return BitSet()
        for (a,b) in zip(line,Iterators.drop(line,1))
            push!(result,topology.index[minmax(a,b)])
        end
    end
    return result
end

function sheet_data(E)
    m = E.mesh
    n = length(m.edges)
    n==length(E.parts)==length(E.edges) || return nothing
    isempty(E.gap_pairs) && !any(E.partial_contact) && all(isnan,E.joints) || return nothing
    frame = chart(m)
    isnothing(frame) && return nothing
    input = zeros(Int,n)
    for (i,k) in E.parts
        iszero(input[k]) || return nothing
        input[k] = i
    end
    allunique(input) || return nothing
    X,radius = frame
    competitor = smooth_competitor(m,X,radius,E.settings.steepest_turn)
    return (;input,X,competitor)
end

function prepare(E,mapping)
    length(mapping)==length(E.mesh.edges) || return nothing
    data = sheet_data(E)
    isnothing(data) && return nothing
    allunique(first,mapping) && allunique(last,mapping) || return nothing
    topology = connectivity(E.mesh)
    isnothing(topology) && return nothing
    return Chart(data.input,data.competitor,fold(data.X,topology))
end

marked(s::CreaseSelection,i) = s.proven[i] && s.label[i]===:crease
marked(s::ProfileSelection,i) = s.decision[i]===:crease
# The two singular values of the derivative of the normal in an
# orthonormal tangent frame are the absolute principal curvatures.
# Both reach 6|a|/r² at the center of a radial bump. Compare their
# combined change to that of a cylinder of radius one wavelength.
# Also report the less restrictive check on each curvature.
function comparison(E,wave,competitor)
    isnothing(competitor) && return nothing
    distance,curvature = competitor
    height = distance/wave
    principal = curvature*wave
    combined = sqrt(2.)*principal
    near = distance < E.settings.tolerance*wave/ALLOWANCE
    return (;height,principal,combined,
            directional = near && principal < 1/ALLOWANCE,
            automatic = near && combined < 1/ALLOWANCE)
end

function dispute!(s,E,wave,data)
    test = comparison(E,wave,data.competitor)
    (isnothing(test) || !test.automatic) && return
    for (k,i) in enumerate(data.input)
        is_inner(E.mesh,k) && marked(s,i) || continue
        if s isa CreaseSelection
            s.proven[i] = false
        else
            s.decision[i] = :undecided
        end
        s.reason[i] = :facets
    end
    return nothing
end

# Apply the same ambiguity test to the local and profile APIs.
# They have no assembly-level ray adjustments.
function check_sheet(s,E,wavelength)
    any(p -> is_inner(E.mesh,p[2]) && marked(s,p[1]),E.parts) || return s
    data = sheet_data(E)
    isnothing(data) || dispute!(s,E,working_wave(E,wavelength),data)
    return s
end

# Return a local coordinate system with x normal to the edge and
# a point cloud covering two complete rings of vertices. Do not cross
# a junction or move to the back of a wall.
function shoulder_samples(E, adjacent, edge)
    m = E.mesh
    is_inner(m,edge) || return nothing
    a,b = m.edges[edge]
    f,g = m.neighbors[edge]
    normal(i) = normalize(area_vector(m.points,m.facets[i]))
    p,q = m.points[a],m.points[b]
    u = normalize(q-p)
    n = normalize(normal(f)+normal(g))
    v = cross(n,u)
    span = sqrt(height_over(m,f,edge))*sqrt(height_over(m,g,edge))
    len = norm(q-p)
    len/E.settings.uneven < span < len*E.settings.uneven || return nothing
    ids = [a,b]
    first = 1
    limit = cos(E.settings.steepest_turn/2)
    for _ in 1:2
        last = length(ids)
        for i in first:last
            j = ids[i]
            for e in adjacent[j]
                s,t = m.neighbors[e]
                t>=0 && dot(normal(s),n)>limit && (t==0 || dot(normal(t),n)>limit) || return nothing
                k = sum(m.edges[e])-j
                k in ids || push!(ids,k)
                length(ids)<=96 || return nothing
            end
        end
        first = last+1
    end
    length(ids)>=12 || return nothing
    center = (p+q)/2
    samples = Matrix{Float64}(undef,length(ids),3)
    for (i,k) in enumerate(ids)
        d = (m.points[k]-center)/span
        samples[i,1] = i<=2 ? 0. : dot(d,v)
        samples[i,2] = dot(d,u)
        samples[i,3] = i<=2 ? 0. : dot(d,n)
    end
    maximum(abs,samples)<=16 && all(isfinite,samples) || return nothing
    return samples
end

# Project out the affine part of a thin-plate spline. On that
# complement the radial kernel is positive definite. Score the same
# heights against several shape functions in the same bending norm.
function shoulder_fit(samples)
    n = size(samples,1)
    x,y,z = eachcol(samples)
    r = sort(x.^2+y.^2)
    area = pi*(r[(n+1)÷2]+r[1+n÷2])/n
    0 < area < Inf || return nothing
    K = Matrix{Float64}(undef,n,n)
    for i in 1:n
        K[i,i] = (log(2.)/12)*area
        for j in 1:i-1
            s = (x[i]-x[j])^2+(y[i]-y[j])^2
            s>TIE*area || return nothing
            K[i,j] = K[j,i] = 0.5s*log(s)
        end
    end
    trend = hcat(ones(n),x,y)
    qr0 = qr(trend)
    minimum(abs,diag(qr0.R))>sqrt(TIE)*norm(trend) || return nothing
    Q = (qr0.Q*Matrix{Float64}(I,n,n))[:,4:n]
    L = cholesky(Symmetric(Q'*K*Q);check=false)
    issuccess(L) || return nothing
    # Convolve |x|/2 with 3(1-t²)/4 for |t|<=1 in units of the radius.
    B = hcat(z,abs.(x)/2,shoulder.(x,1.),x.^2,y.^2,x.*y)
    H = L.L\(Q'*B)
    all(isfinite,H) || return nothing
    response = H[:,1]
    base = sum(abs2,response)
    base>1e-20 || return nothing
    function error(columns)
        design = H[:,columns]
        G = qr(design)
        minimum(abs,diag(G.R))>sqrt(TIE)*norm(design) || return NaN
        res = G.Q'*response
        return sum(abs2,view(res,length(columns)+1:length(res)))
    end
    sharp = error(2:2)
    soft = error(3:3)
    quad = error(4:6)
    both = error(2:3)
    all(isfinite,(sharp,soft,quad,both)) || return nothing
    return (;n,base,sharp,soft,quad,both)
end

function smoother_wall(p)
    isnothing(p) && return false
    tol = TIE*p.base
    floor = 4*max(p.both,TIE*p.base)
    return p.soft+tol<p.quad && (p.n-5)*(p.sharp-p.both)>floor+tol &&
           (p.n-5)*(p.soft-p.both)<floor-tol
end

# An isolated vote against a continuing ridge is insufficient. Require
# support from another local shoulder along that ridge. Compare the
# original choices, so that edge order cannot change the result.
function supported_drop(k,m,adjacent,remove,s,input,cosine)
    aligned = false
    for i in m.edges[k]
        direction(e) = normalize(m.points[sum(m.edges[e])-i]-m.points[i])
        d = direction(k)
        for e in adjacent[i]
            (e==k || !is_inner(m,e) || !s.ray[input[e]]) && continue
            dot(d,direction(e)) < -cosine || continue
            e in remove && return true
            aligned = true
        end
    end
    return !aligned
end

function adjust!(s,group,analysis,wave)
    sheet = group.sheet
    isnothing(sheet) && return
    E = group.profile.base
    m = E.mesh
    isempty(group.reaches) || return
    # No transfer across an assembly cut or a partial contact.
    for (edge,_) in group.mapping
        analysis.reason[edge]===:none && !analysis.crossed[edge] &&
            !haskey(analysis.rims,edge) || return
    end
    input = sheet.input
    function eligible(k)
        i = input[k]
        return s.decision[i]===:undecided && s.reason[i] in (:weak,:hidden,:facets) &&
            !s.ruling[i] && !group.alternative[k] && !group.generators[k] &&
            !group.corners[k] && !group.varying[k] && !(k in group.staggered) &&
            !isfinite(group.sections[k]) && iszero(group.exterior[k])
    end
    if wave<E.size
        # The fit describes one complete line. Never use fragments of
        # this model if a conflicting observation blocks part of it.
        add = all(k -> s.ray[input[k]] || eligible(k),sheet.line)
        adjacent = nothing
        remove = BitSet()
        for (k,i) in enumerate(input)
            s.ray[i] && !(k in sheet.line) && eligible(k) &&
                group.fit[k]===:unresolved && !group.traced[k] && !E.flat[k] || continue
            isnothing(adjacent) && (adjacent=SurfaceModels.incident(m))
            samples = shoulder_samples(E,adjacent,k)
            isnothing(samples) && continue
            smoother_wall(shoulder_fit(samples)) && push!(remove,k)
        end
        cosine = cos(E.settings.steepest_turn/2)
        drops = [k for k in remove if supported_drop(k,m,adjacent,remove,s,input,cosine)]
        for k in drops
            s.ray[input[k]] = false
        end
        if add
            for k in sheet.line
                s.ray[input[k]] = true
            end
        end
    end
    # A second surface with the same samples and admissible slopes
    # refutes uniqueness. Keep the ray choice, including a strong one.
    dispute!(s,E,wave,sheet)
    return nothing
end

end

"""
    sheet_alternative(evidence::Evidence, wavelength)

Compare a shallow open sheet to a smooth graph through its vertices.
Return `nothing` when the construction is unavailable. The dimensionless
bounds `height`, `principal` and `combined` give the displacement divided
by the wavelength, and the wavelength times the largest absolute
principal curvature and the Frobenius norm of the derivative of the
unit normal, respectively.

Both comparisons require the displacement test. `directional` compares
each principal curvature to the curvature of a cylinder of radius one
wavelength. `automatic` compares their root sum of squares to the same
quantity. Only the latter can withhold a mark in `decide`. When only
the first passes, the graph can still dispute a crease under the
radius condition alone. Neither test certifies the generating surface
or the ray field.
"""
function sheet_alternative(evidence::Evidence,wavelength::Real)
    wave = working_wave(evidence,check_wavelength(wavelength))
    data = SheetModels.sheet_data(evidence)
    isnothing(data) && return nothing
    return SheetModels.comparison(evidence,wave,data.competitor)
end
