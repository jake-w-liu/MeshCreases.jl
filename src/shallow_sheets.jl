# On a shallow sheet a second surface can dispute a mark.
# Separate fits revise the ray guesses and never supply a mark.
module SheetModels

using LinearAlgebra, StaticArrays
using ..MeshCreases: SurfaceModels, is_inner, area_vector, height_over, TIE, ALLOWANCE,
                     CreaseSelection, ProfileSelection, working_wave, fitted_fold, residual_jump, GAP,
                     Surface, used_indices, integer_coordinates, BoxNode, panel_box, split_boxes!

struct Chart
    input::Vector{Int}  # input side for each mesh edge
    competitor::Union{Nothing,NTuple{2,Float64}}
    tangents::Union{Nothing,NTuple{2,Float64}}
    spacing::Float64  # spacing certified for the convolution model
    ambiguous::BitSet  # a measured turn, a joint or a complete track
    line::BitSet       # supported fold edges in mesh indices, if any
    rounded::Vector{BitSet}
    twists::Vector{BitSet}
    curves::Vector{Vector{Int}}
    disturbed::BitSet  # measured turns and rows containing a turn
    disputed::BitSet   # rows or arms that can hide a crease
    reversals::BitSet  # disputed seams at reversals and gaps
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

const FIT_SAMPLES = 30

function chart(m,minpoints=FIT_SAMPLES; check_rows=false)
    points = m.points
    length(points)>=minpoints || return nothing
    length(points)+length(m.facets)==length(m.edges)+1 || return nothing
    # A reentrant border can put two open sides close enough to
    # suggest a gap. A simple disk on the original triangles still
    # permits a row to dispute an interior seam. Do not cross the
    # gap, use these sides to fit rays or move either boundary.
    gaps = any(p -> p[2]==GAP,m.neighbors)
    any(p -> p[2]<0 && !(check_rows && p[2]==GAP),m.neighbors) && return nothing
    rim = findall(p -> p[2]<=0,m.neighbors)
    isempty(rim) && return nothing
    center = sum(points)/length(points)
    radius = maximum(p -> norm(p-center),points)
    radius>0 && isfinite(radius) || return nothing
    X = [(p-center)/radius for p in points]
    M = sum(p -> p*p',X)
    e = eigen(Symmetric(Matrix(M)))
    e.values[2]>sqrt(eps(Float64))*e.values[3] || return nothing
    shallow = !gaps && e.values[1]<.05^2*e.values[2]
    shallow || check_rows || return nothing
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
    return check_rows ? (Y,radius,shallow) : (Y,radius)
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

include("sheet_tangents.jl")
include("sheet_convolution.jl")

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
function paths(X,topology,minpoints=7,alignment=cos(.05); disputed=nothing)
    (;adjacent,boundary) = topology
    proj(p) = SVector(p[1],p[2])
    directions = Dict{Tuple{Int,Int},Int}()
    for (j,ids) in enumerate(adjacent)
        (boundary[j] || length(ids)>96) && continue
        d = [normalize(proj(X[k]-X[j])) for k in ids]
        for (k,i) in enumerate(ids)
            next = 0
            for l in eachindex(d)
                if dot(d[k],d[l]) < -alignment-TIE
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
    function advance(i,j)
        k = get(directions,(i,j),0)
        return k!=0 && get(directions,(k,j),0)==i ? k : 0
    end
    function walk(start,second,serial)
        visited[start] = visited[second] = serial
        line = [start,second]
        while !boundary[last(line)]
            k = advance(line[end-1],line[end])
            k==0 && break
            visited[k]==serial && return Int[]
            visited[k] = serial
            push!(line,k)
        end
        return line
    end
    serial = 0
    stops = Dict{Int,Vector{Vector{Int}}}()
    tails = Dict{Int,Vector{Vector{Int}}}()
    interior = Dict{Int,Vector{Vector{Int}}}()
    for start in findall(boundary), second in adjacent[start]
        serial += 1
        line = walk(start,second,serial)
        isempty(line) && continue
        if boundary[last(line)]
            length(line)>=minpoints && last(line)>start && push!(proposals,line)
        elseif !isnothing(disputed) && length(line)>=4 && length(adjacent[last(line)])<=96
            push!(get!(() -> Vector{Int}[],stops,last(line)),line)
        end
        # A diagonal can be a unique continuation for just one
        # interval beyond a bend. Retain the prefix for a possible
        # meeting with a second interior span.
        if !isnothing(disputed) && length(line)>=5
            prefix = line[1:end-1]
            push!(get!(() -> Vector{Int}[],tails,last(prefix)),prefix)
            if !boundary[last(line)] && length(adjacent[last(line)])<=96
                push!(get!(() -> Vector{Int}[],interior,last(prefix)),prefix)
            end
        end
    end
    # Two straight arms may reach a common interior vertex. They
    # can also meet the two ends of one more straight span.
    # At a single bend, permit the extra interval on either arm
    # or both, provided it ends in the interior. Dropping a final
    # step to the rim here would let two regular through rows
    # imitate a bend at a crossing just inside the border.
    for (v,prefixes) in interior
        meet!(disputed,topology,prefixes,prefixes,nothing)
        haskey(stops,v) && meet!(disputed,topology,prefixes,stops[v],nothing)
    end
    for (v,arms) in stops
        meet!(disputed,topology,arms,arms,nothing)
        for w in adjacent[v]
            boundary[w] && continue
            iszero(advance(w,v)) || continue
            serial += 1
            line = walk(v,w,serial)
            length(line)>=4 || continue
            u = last(line)
            (boundary[u] || length(adjacent[u])>96) && continue
            # Anchor at least one arm at a stop. Try both directions
            # of the interior span when both ends have stops.
            if v<u && haskey(stops,u)
                meet!(disputed,topology,arms,stops[u],line)
            end
            if haskey(tails,u)
                meet!(disputed,topology,arms,tails[u],line)
            end
        end
    end
    return proposals
end

# The two arms and the optional bridge form a single simple path.
# Intervals with no other sampled turn may still hide a short fold.
# No jump magnitude or ray choice transfers between the arms.
function meet!(target,topology,left,right,bridge)
    for a in left, b in right
        if isnothing(bridge)
            left===right && a[1]>=b[1] && continue
            isdisjoint(@view(a[1:end-1]),@view(b[1:end-1])) || continue
        else
            isdisjoint(a,b) && isdisjoint(a,@view(bridge[2:end])) &&
                isdisjoint(b,@view(bridge[1:end-1])) || continue
            mark_path!(target,topology,bridge)
        end
        mark_path!(target,topology,a)
        mark_path!(target,topology,b)
    end
    return nothing
end

function local_chart(X,topology,line,curved=false)
    x0 = sum(i -> X[i],line)/length(line)
    v = [SVector(p[1]-x0[1],p[2]-x0[2]) for p in X]
    M = sum(i -> v[i]*v[i]',line)
    e = eigen(Symmetric(Matrix(M)))
    e.values[1]<(curved ? .5 : .05)^2*e.values[2] || return nothing
    along = SVector{2,Float64}(e.vectors[:,2])
    across = SVector(-along[2],along[1])
    s = [dot(p,along) for p in v]
    x = [dot(p,across) for p in v]
    distances = diff(s[line])
    all(>(0.),distances) || all(<(0.),distances) || return nothing
    span = abs(s[first(line)]-s[last(line)])
    curved && !bend!(x,s,line,span) && return nothing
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
    return (;s,x,z,outside,h)
end

# The two tangent axes of a nearly round sheet can rotate freely.
# Treat all monomials of a given degree as one block. Weighting
# x^i y^(k-i) by sqrt(binomial(k,i)) makes the row inner product
# (x*x′ + y*y′)^k. Its singular values are independent of the axes.
# Use a common RMS column norm after weighting. A fit in fixed
# coordinates along a single path keeps separate column scales.
function fit_scales(A,degree)
    d = [norm(col) for col in eachcol(A)]
    for k in 1:degree
        first = 1+k*(k+1)÷2
        pooled = sqrt(sum(i->binomial(k,i)*d[first+i]^2,0:k)/(k+1))
        for i in 0:k
            d[first+i] = pooled/sqrt(binomial(k,i))
        end
    end
    return d
end

# A missing or poorly conditioned fit cannot support a choice,
# including when it is a competing model.
function regression(A,b,degree=0)
    m,n = size(A)
    m>=n+3 || return nothing
    d = fit_scales(A,degree)
    minimum(d)>0 && all(isfinite,d) || return nothing
    q = qr(A./d')
    R = q.R
    sig = svdvals(R)
    last(sig)>TIE*first(sig) || return nothing
    coef = (q\b)./d
    resid = norm(A*coef-b)
    all(isfinite,coef) && isfinite(resid) || return nothing
    return (;coef,resid,R,d,degree)
end

# Estimate the intersection from either side with the entire
# candidate line held out. Its uncertainty, in spacing units,
# must fit in the same cell as the observed line.
function locates(data,H,jump,margin=0.,degree=0)
    (;x,z,outside) = data
    design = hcat(H,sign.(x)/2)[outside,:]
    fit = regression(design,z[outside],degree)
    isnothing(fit) && return false
    u,t = fit.coef[end-1:end]
    abs(u-jump)<abs(jump)/3 || return false
    center = -t/u
    gradient = zeros(length(fit.coef))
    gradient[end-1] = -center/u
    gradient[end] = -1/u
    sigma = fit.resid / sqrt(size(design,1)-size(design,2))
    uncertainty = sigma*norm(fit.R'\(gradient./fit.d))
    return abs(center)+2uncertainty+margin+maximum(abs,x[.!outside])<minimum(abs,x[outside])/2-TIE
end

# A narrower, smooth turn can fit between the two rows nearest
# the line. In a resolved graph it lifts the center heights in
# the direction of the signed jump. Compare this displacement
# with the unexplained scatter after allowing an offset.
function favors_shoulder(data,B,H,full,slack; check_width=false)
    (;x,z,outside) = data
    j = last(full.coef)
    lift = Float64.(.!outside)
    fit = regression(hcat(H,lift),z,full.degree)
    isnothing(fit) && return true
    freedom = length(z)-size(H,2)-1
    if check_width
        # A rounded transition of half-width w has center offset
        # 3w/16 times its slope jump. Allow scatter on both the jump
        # and the offset. The whole transition, including uncertainty
        # in its center, must lie in the same transverse cell.
        function margin_of(k)
            e = zeros(length(fit.coef))
            e[k] = inv(fit.d[k])
            return 2fit.resid*norm(fit.R'\e)/sqrt(freedom)
        end
        k = length(fit.coef)
        lower = abs(fit.coef[k-1])-margin_of(k-1)
        lower>0 && j*fit.coef[k-1]>0 || return true
        radius = (16/3)*(abs(fit.coef[k])+margin_of(k))/lower
        locates(data,H,j,radius,full.degree) || return true
    end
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
        alt = regression(hcat(B,shoulder.(x,width)),z,full.degree)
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

# Fit every path in a common quartic chart. A weak slope estimate
# can be a side effect of fitting another line at a nearby angle.
# Screen the coefficients together, removing weak ones in batches.
# The residual scale is a diagnostic, not a guarantee of independent errors.
function path_scores(B,z,P,active)
    A = hcat(B,P[:,active])
    s = regression(A,z,4)
    isnothing(s) && return nothing
    sigma = s.resid/sqrt(length(z)-size(A,2))
    scores = Float64[]
    for j in eachindex(active)
        k = size(B,2)+j
        unit = zeros(size(A,2))
        unit[k] = inv(s.d[k])
        deviation = sigma*norm(s.R'\unit)
        push!(scores,abs(s.coef[k])/max(deviation,TIE))
    end
    return scores
end

function screen_paths(B,z,P)
    active = collect(axes(P,2))
    margin = sqrt(2log(length(z)*length(active)))
    while length(active)>=2
        scores = path_scores(B,z,P,active)
        isnothing(scores) && return Int[]
        keep = active[scores.>margin]
        length(keep)==length(active) && return keep
        active = keep
    end
    return Int[]
end

# The constant jump can hide a gap in a fold. Allow its magnitude
# to vary quadratically along the line. Check the two ends and the
# stationary point if the fitted jump changes appreciably.
function sustained(data,H,s,slack)
    (;x,z,outside) = data
    a,b = extrema(view(data.s,.!outside))
    b>a || return false
    t = (2 .* data.s .- (a+b))./(b-a)
    u = H[:,end].*t
    fit = regression(hcat(H,u,u.*t),z,s.degree)
    isnothing(fit) && return false
    n = length(z)-length(fit.coef)
    s.resid^2 <= (1+8/n)*fit.resid^2+slack^2 && return true
    A,B,C = fit.coef[end-2:end]
    stable(v) = abs((A+v*(B+v*C))/last(s.coef)-1)<1/3
    return stable(-1.) && stable(1.) && (abs(B)>=2abs(C) || stable(-B/(2C)))
end

function supports_among(charts,active,i,background,hinges)
    data = charts[i].data
    (;s,x,z) = data
    # Use the units of the transverse spacing on this line.
    other = filter(!=(i),active)
    B = hcat(background,hinges[:,other])
    H = hcat(B,abs.(x)/2)
    full = regression(H,z,4)
    isnothing(full) && return false
    jump = last(full.coef)
    slack = sqrt(length(x))*TIE
    full.resid+slack<sqrt(length(x))*abs(jump) && abs(jump)<.5 || return false
    sustained(data,H,full,slack) || return false
    region = TIE*max(maximum(abs,s),1.)
    for mask in (abs.(x).>1.5+TIE,abs.(x).<4.5-TIE,s.< -region,s.>region)
        # The distance to a line outside this window is affine
        # and already represented by the smooth part of the model.
        keep = filter(other) do j
            d = view(charts[j].data.x,mask)
            any(<(-TIE),d) && any(>(TIE),d)
        end
        A = hcat(background[mask,:],hinges[mask,keep],abs.(x[mask])/2)
        fit = regression(A,z[mask],4)
        !isnothing(fit) && abs(last(fit.coef)-jump)<abs(jump)/3 || return false
    end
    favors_shoulder(data,B,H,full,slack; check_width=true) && return false
    wide = regression(hcat(B,shoulder.(x,2.)),z,4)
    return !isnothing(wide) && wide.resid>full.resid+slack
end

function together!(result,rounded,X,charts,topology)
    n = length(X)
    m = length(charts)
    # Bound the number of repeated factorizations on long paths.
    iszero(m) && return
    x,y,z = ntuple(j -> [v[j] for v in X],3)
    B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
    ids = Int[]
    H = branches = nothing
    if m>=2 && m^3<=div(1<<20,n)
        H = Matrix{Float64}(undef,n,m)
        for j in 1:m
            u = charts[j].data.x
            H[:,j] .= abs.(u)./(2maximum(abs,u))
        end
        ids = screen_paths(B,z,H)
        isempty(ids) || (branches = extrapolate(charts,ids,B,z))
        for (j,i) in enumerate(ids)
            supports_among(charts,ids,i,B,H) || continue
            interrupted(branches,j,z) && continue
            mark_path!(result,topology,charts[i].line)
        end
    end
    smooth = resolve_shoulders(charts,ids,B,H,z,branches)
    for i in smooth
        line = BitSet()
        mark_path!(line,topology,charts[i].line)
        # A sharp fit that used the center samples can absorb a
        # neighboring shoulder. Give priority to the fit that
        # predicted both transverse branches with all paths omitted.
        setdiff!(result,line)
        push!(rounded,line)
    end
end

# A smooth shoulder can also excite weak coefficients on the rows
# next to it. Holding all these rows out can leave too few samples
# between them to estimate the offsets. Try smaller sets, removing
# tied scores together. A removed row must contribute no significant
# improvement to the fit on the retained training points.
function resolve_shoulders(charts,ids,B,H,z,branches)
    active = ids
    while length(active)>=2
        others = setdiff(ids,active)
        isempty(others) || (branches = extrapolate(charts,active,B,z))
        votes = rounded_paths(branches,z,H,others)
        isnothing(votes) || return votes
        scores = path_scores(B,z,H,active)
        isnothing(scores) && return Int[]
        active = active[scores .> minimum(scores)*(1+sqrt(TIE))]
    end
    # A change in the smooth background can masquerade as a
    # shift of the center. Require the lower degree fit too.
    smooth = Int[]
    for i in (isempty(ids) ? eachindex(charts) : active)
        low = rounded_paths(extrapolate(charts,[i],B[:,1:6],z; degree=2),z)
        (isnothing(low) || isempty(low)) && continue
        high = rounded_paths(extrapolate(charts,[i],B,z),z,H,setdiff(ids,[i]))
        isnothing(high) || isempty(high) || push!(smooth,i)
    end
    return smooth
end

# Extrapolate both branches to each path without using any path
# samples. An unknown offset of a sharp fold moves the intersection.
# A rounded shoulder must rise above both branches in the direction
# of the jump. Estimate its width away from the crossings, then check
# the common fit at every omitted point, including the crossings.
function extrapolate(charts,ids,B,z; degree=4)
    size(B,2)==(degree+1)*(degree+2)÷2 || throw(DimensionMismatch("incomplete sheet polynomial"))
    n,m = length(z),length(ids)
    D = Matrix{Float64}(undef,n,m)
    counts = zeros(Int,n)
    for (i,j) in enumerate(ids)
        data = charts[j].data
        D[:,i] .= data.h .* data.x
        counts[charts[j].line] .+= 1
    end
    train = iszero.(counts)
    A = hcat(B,abs.(D)/2,sign.(D)/2)
    fit = regression(A[train,:],z[train],degree)
    isnothing(fit) && return nothing
    p = length(fit.coef)
    sigma = fit.resid/sqrt(count(train)-p)
    weights = fit.R'\Diagonal(inv.(fit.d))
    margin = sqrt(2log(n*length(charts)))
    # On a held-out row the sign of a tiny distance can change
    # under a rotation. Predict the background first. Include the
    # uncertainty of either extrapolated branch by the triangle
    # inequality, also at intersections of several paths.
    extra = zeros(n)
    for (i,j) in enumerate(ids)
        k = size(B,2)+i
        for t in charts[j].line
            A[t,k] = A[t,k+m] = 0.
            extra[t] += norm(D[t,i]*weights[:,k]+weights[:,k+m])/2
        end
    end
    prediction = A*fit.coef
    scatter = maximum(abs,z[train]-prediction[train])
    limit = zeros(n)
    for i in findall(!,train)
        se = sigma*hypot(1.,norm(weights*view(A,i,:))+extra[i])
        limit[i] = max(scatter,margin*se)+TIE
    end
    function path(i,j)
        (;line,data) = charts[j]
        inner = filter(k -> counts[k]==1,line)
        length(inner)>=5 || return nothing
        left,right = extrema(view(data.s,inner))
        left<0<right || return nothing
        k = size(B,2)+i
        jump,step = fit.coef[k],fit.coef[k+m]
        se = sigma*norm(view(weights,:,k))
        margin*max(TIE,se)<abs(jump)<.5 || return nothing
        offset = step/jump
        uncertainty = (sigma/abs(jump))*norm(weights[:,k+m]-offset*weights[:,k])
        x = view(D,:,i)
        abs(offset)+2uncertainty+maximum(abs,x[line]) < minimum(abs,x[data.outside])/2-TIE || return nothing
        return (;j,line,data,inner,k,x,jump,step,offset)
    end
    rows = [path(i,j) for (i,j) in enumerate(ids)]
    # Even an exact intersection of straight folds can give a
    # slightly curved path after projection into the common plane.
    # Translating a hinge by d changes its height by at most |Jd|/2.
    drift = sum(abs(fit.coef[size(B,2)+i])*maximum(abs,view(D,charts[j].line,i))/2
                for (i,j) in enumerate(ids))
    return (;rows,fit,train,A,prediction,limit,sigma,margin,weights,drift)
end

# An interruption need only lift part of a row. Test all windows
# of power-of-two length and the whole row. Omit the crossings,
# where two unknown lifts can reinforce or cancel each other.
function interrupted(branches,i,z)
    isnothing(branches) && return false
    (;rows,prediction,A,weights,sigma,drift) = branches
    isnothing(rows[i]) && return false
    (;inner,k,x,jump,step) = rows[i]
    n,m = length(inner),length(rows)
    widths = [1]
    while last(widths)<=n÷2
        push!(widths,2last(widths))
    end
    last(widths)==n || push!(widths,n)
    windows = sum(w -> n+1-w,widths)
    margin = sqrt(2log(m*windows))
    # Accumulate the discrepancy above the higher branch (below
    # the lower one for a negative jump), and the sensitivities of
    # the predicted background and of the two branch coefficients.
    r = zeros(n+1)
    spread = zeros(n+1)
    p = size(weights,1)
    sums = zeros(p,n+1)
    jump_error = norm(view(weights,:,k))/2
    for (t,u) in enumerate(inner)
        delta = sign(jump)*(z[u]-prediction[u])-abs(jump*x[u]+step)/2
        r[t+1] = r[t]+delta-(TIE+drift)
        spread[t+1] = spread[t]+abs(x[u])*jump_error
        sums[:,t+1] .= view(sums,:,t) .+ weights*view(A,u,:)
    end
    for w in widths, a in 1:n+1-w
        b = a+w
        lift = r[b]-r[a]
        lift>0 || continue
        # The sum of the unknown branch signs lies in [-w,w].
        # Convexity bounds the norm by its two endpoint values.
        lo = hi = 0.
        for h in 1:p
            v = sums[h,b]-sums[h,a]
            d = w*weights[h,k+m]/2
            lo += (v-d)^2
            hi += (v+d)^2
        end
        bound = sqrt(max(lo,hi))+(spread[b]-spread[a])
        lift>margin*sigma*hypot(sqrt(w),bound) && return true
    end
    return false
end

function rounded_paths(branches,z,H=nothing,others=Int[])
    isnothing(branches) && return nothing
    (;rows,train,A,fit,prediction,margin,limit) = branches
    any(isnothing,rows) && return nothing
    predicted = copy(prediction)
    rounded = Int[]
    for (;j,line,data,inner,x,jump,step,offset) in rows
        lift(t) = sign(jump)*(z[t]-prediction[t])
        above(t) = lift(t)>abs(jump*x[t]+step)/2+limit[t]
        width = 0.
        if all(above,inner)
            bound = minimum(t -> abs(t+offset),x[data.outside])-TIE
            height = sum(lift,inner)/(length(inner)*abs(jump))
            width = shoulder_width(x[inner].+offset,height,bound)
            isnothing(width) && return nothing
            push!(rounded,j)
        end
        for t in line
            predicted[t] += jump*shoulder(x[t]+offset,width)
        end
    end
    for i in findall(!,train)
        abs(z[i]-predicted[i])<=limit[i] || return nothing
    end
    # If the residual is at the numerical floor, even an exact
    # fit cannot improve it enough to overturn the reduced model.
    if !isempty(others) && fit.resid^2>count(train)*TIE^2
        extended = regression(hcat(A[train,:],H[train,others]),z[train],fit.degree)
        isnothing(extended) && return nothing
        freedom = count(train)-length(extended.coef)
        allowance = 1+length(others)*margin^2/freedom
        fit.resid^2<=allowance*extended.resid^2+count(train)*TIE^2 || return nothing
    end
    return rounded
end

# Off-center samples of a rounded shoulder are higher than its
# center. The mean lift increases with width for all distances in
# the rounded part. Both ends of the bracket must respect the split
# between the held-out samples and the two extrapolated branches.
function shoulder_width(t,mean_lift,bound)
    lo,hi = maximum(abs,t),bound
    lo<hi || return nothing
    fitted(w) = sum(u -> shoulder(u,w),t)/length(t)
    fitted(lo)<mean_lift<fitted(hi) || return nothing
    while true
        mid = (lo+hi)/2
        lo<mid<hi || return mid
        if fitted(mid)<=mean_lift
            lo = mid
        else
            hi = mid
        end
    end
end

function mark_path!(target,topology,line)
    for (a,b) in zip(line,Iterators.drop(line,1))
        push!(target,topology.index[minmax(a,b)])
    end
end

# A twist may have no turn at its center. The measured turn is
# signed consistently over this disk. Reversing the winding negates
# both ends together, so only their relative sign matters.
function end_turn(E,k,v,m=E.mesh)
    function turn(e)
        angle = m.turns[e]
        is_inner(m,e) && !E.flat[e] &&
            abs(angle)<E.settings.steepest_turn-TIE || return 0.
        return sign(angle)
    end
    E.flat[k] || return turn(k)
    # Both opposite vertices can be on the zero-slope station.
    # Look one triangle farther on each side of this end. Demand
    # agreement of the two measured turns before using either.
    function flank(f)
        for e in m.facet_edges[f]
            e!=k && v in m.edges[e] && return turn(e)
        end
        return 0.
    end
    f,g = m.neighbors[k]
    a,b = flank(f),flank(g)
    return a==b ? a : 0.
end

# A sign change alone occurs even on an oscillating smooth wall.
# For an affine reversal seek a monotone sequence within the angular
# resolution intervals. After orienting it downwards, the smallest
# upper endpoint so far bounds every later reading.
function coherent_turns(E,line,index,orientation)
    ceiling = Inf
    for (a,b) in zip(line,Iterators.drop(line,1))
        k = index[minmax(a,b)]
        x = orientation*E.mesh.turns[k]
        error = E.roundoff[k]
        isfinite(error) && x-error<=ceiling || return false
        ceiling = min(ceiling,x+error)
    end
    return true
end

function reversed_paths!(result,E,topology,candidates)
    for line in candidates
        a,b = first(line),last(line)
        i = topology.index[minmax(a,line[2])]
        j = topology.index[minmax(b,line[end-1])]
        orientation = end_turn(E,i,a,topology.m)
        orientation*end_turn(E,j,b,topology.m)<0 || continue
        coherent_turns(E,line,topology.index,orientation) || continue
        mark_path!(result,topology,line)
    end
end

# The fitted jump can dwindle below the mesh resolution and grow
# again. A smooth gap and a fold through that gap can then agree
# on every measured triangle. Look for three consecutive resolved
# pieces on each side, all with the same jump sign. Only dispute
# seams between them. This test never adds a ray.
function interrupted_paths!(result,E,X,topology)
    count(E.creases)>=6 || return
    # Allow a bend of up to half the angle between the side and
    # diagonal of a square. Both directions must have one successor.
    for line in paths(X,topology,8,cospi(1/8))
        links = [topology.index[minmax(i,j)] for (i,j) in zip(line,Iterators.drop(line,1))]
        for orientation in (-1,1)
            last = 0
            run = 0
            for (t,k) in pairs(links)
                present = fitted_fold(E,k) && orientation*E.excess[k]>0
                run = present ? run+1 : 0
                run>=3 || continue
                if last>0
                    for i in last+1:t-3
                        fitted_fold(E,links[i]) || push!(result,links[i])
                    end
                end
                last = t
            end
        end
    end
end

function path_charts(X,topology,candidates=paths(X,topology))
    charts = NamedTuple[]
    length(candidates)>div(1<<20,length(X)) && return charts
    for line in candidates
        data = local_chart(X,topology,line)
        isnothing(data) || push!(charts,(;line,data))
    end
    return charts
end

# Keep a unique line from the original test. On the same chart
# also check for folds that can only be resolved together.
function fold(X,topology,charts=path_charts(X,topology),rounded=BitSet[])
    result = BitSet()
    for (;line,data) in charts
        (supports(data,false) || supports(data,true)) || continue
        if !isempty(result)
            empty!(result)
            break
        end
        mark_path!(result,topology,line)
    end
    together!(result,rounded,X,charts,topology)
    return result
end

include("twisted_folds.jl")
include("held_rows.jl")

# Joining sides preserves the input vertex numbers. Only vertices
# still incident to a facet enter the disk test and the graph fits.
# Keep the face and edge indices of the evidence unchanged.
function incident_surface(m)
    ids = used_indices(m.points,m.facets)
    isnothing(ids) && return m
    index = zeros(Int,length(m.points))
    index[ids] = eachindex(ids)
    faces = [(index[i],index[j],index[k]) for (i,j,k) in m.facets]
    edges = [(index[i],index[j]) for (i,j) in m.edges]
    return Surface(m.points[ids],faces,edges,m.neighbors,m.facet_edges,
                   m.side_lengths,m.heights,m.feet,m.turns)
end

function sheet_data(E,minpoints=FIT_SAMPLES; check_rows=false,mesh=incident_surface(E.mesh))
    m = mesh
    n = length(m.edges)
    n==length(E.parts)==length(E.edges) || return nothing
    any(E.partial_contact) && return nothing
    !check_rows && !isempty(E.gap_pairs) && return nothing
    for k in eachindex(E.joints)
        isnan(E.joints[k]) || (check_rows && m.neighbors[k][2]==GAP) || return nothing
    end
    frame = chart(m,minpoints;check_rows)
    isnothing(frame) && return nothing
    input = zeros(Int,n)
    for (i,k) in E.parts
        iszero(input[k]) || return nothing
        input[k] = i
    end
    allunique(input) || return nothing
    X,radius = frame
    return (;input,X,radius,mesh,shallow=!check_rows || frame[3])
end

function prepare(E,mapping=nothing,original=nothing)
    if !isnothing(mapping)
        length(mapping)==length(E.mesh.edges) || return nothing
        allunique(first,mapping) && allunique(last,mapping) || return nothing
    end
    turns = E.mesh.turns
    mixed = any(>(TIE),turns) && any(<(-TIE),turns)
    # Assembly groups already have a separate source vertex map.
    mesh = isnothing(mapping) ? incident_surface(E.mesh) : E.mesh
    small = length(mesh.points)<FIT_SAMPLES
    small && !mixed && return nothing
    data = sheet_data(E,5;mesh,check_rows=isnothing(mapping) && !small)
    isnothing(data) && return nothing
    topology = connectivity(mesh)
    isnothing(topology) && return nothing
    (;input,X,radius) = data
    disputed = BitSet()
    candidates = paths(X,topology,mixed && data.shallow ? 3 : 7;disputed=small ? nothing : disputed)
    reversals = BitSet()
    data.shallow && interrupted_paths!(reversals,E,X,topology)
    if mixed && data.shallow
        reversed_paths!(reversals,E,topology,candidates)
        filter!(line -> length(line)>=7,candidates)
    end
    disturbed = small ? BitSet() :
        track_evidence!(disputed,E,X,topology,candidates,isnothing(mapping))
    if small || !data.shallow
        isempty(reversals) && isempty(disputed) && return nothing
        return Chart(input,nothing,nothing,0.,BitSet(),BitSet(),BitSet[],BitSet[],Vector{Int}[],
                     disturbed,disputed,reversals)
    end
    steepest = E.settings.steepest_turn
    competitor = smooth_competitor(mesh,X,radius,steepest)
    jets = tangent_data(mesh,X)
    tangents = tangent_competitor(mesh,X,radius,steepest,jets)
    # A narrow groove can follow a continuous line of samples and
    # vanish before reaching the nearest samples on either side.
    # This also covers a short flat part of a measured fold.
    charts = path_charts(X,topology,candidates)
    ambiguous = slope_support(E,X,mesh)
    for c in charts
        mark_path!(ambiguous,topology,c.line)
    end
    rounded = BitSet[]
    line = isnothing(mapping) ? BitSet() : fold(X,topology,charts,rounded)
    twists = isnothing(mapping) ? BitSet[] : twisting_paths(X,topology,charts,rounded)
    # A fitted twist also contradicts a seam. The fit can
    # survive scatter that reverses some of the measured turns.
    for track in twists
        union!(reversals,track)
    end
    curves = isnothing(mapping) ? Vector{Int}[] : curved_paths(E,X,topology,candidates,rounded)
    isnothing(original) || add_shoulders!(rounded,X,charts,topology,line,twists,curves,original,radius)
    spacing = graph_spacing(mesh,X,radius,jets)
    return Chart(input,competitor,tangents,spacing,ambiguous,line,rounded,twists,curves,
                 disturbed,disputed,reversals)
end

marked(s::CreaseSelection,i) = s.proven[i] && s.label[i]===:crease
marked(s::ProfileSelection,i) = s.decision[i]===:crease
seam(s::CreaseSelection,i) = s.proven[i] && s.label[i]===:seam
seam(s::ProfileSelection,i) = s.decision[i]===:seam
# The two singular values of the derivative of the normal in an
# orthonormal tangent frame are the absolute principal curvatures.
# On a radial bump both reach 6|a|/r² at the center. Compare their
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
    extra = comparison(E,wave,data.tangents)
    smooth = any(t -> !isnothing(t) && t.automatic,(test,extra))
    withdraw!(s,E,data,smooth)
end

function withdraw!(s,E,data,smooth; tracks=false)
    seams = tracks ? data.disputed : data.reversals
    ambiguous = tracks ? data.disturbed : data.ambiguous
    smooth || !isempty(seams) || return
    for (k,i) in enumerate(data.input)
        is_inner(E.mesh,k) || continue
        # A crease between curved walls can give even zero turn at
        # a junction. Keep the binary guess separate from the mark.
        smooth && marked(s,i) ||
            ((k in seams || (smooth && k in ambiguous)) && seam(s,i)) || continue
        # In the local interface retain the more specific explanation
        # for an already unresolved crease dropped at this wavelength.
        tracks && s isa CreaseSelection && seam(s,i) && fitted_fold(E,k) && continue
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
    any(p -> is_inner(E.mesh,p[2]) && (marked(s,p[1]) || seam(s,p[1])),E.parts) || return s
    data = prepare(E)
    if !isnothing(data)
        wave = working_wave(E,wavelength)
        dispute!(s,E,wave,data)
        review_tracks!(s,E,wave,data)
    end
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
    length(m.points)<FIT_SAMPLES && return dispute!(s,E,wave,sheet)
    input = sheet.input
    function eligible(k,adding=false)
        i = input[k]
        reason = s.reason[i]
        allowed = reason in (:weak,:hidden,:facets) || (adding && reason===:errors)
        return s.decision[i]===:undecided && allowed &&
            !s.ruling[i] && !group.alternative[k] && !group.generators[k] &&
            !group.corners[k] && !group.varying[k] && !(k in group.staggered) &&
            !isfinite(group.sections[k]) && iszero(group.exterior[k])
    end
    if wave<E.size
        # An uncertain local bend estimate still permits a ray
        # supported by the complete sheet. Never transfer part of
        # the fit across a conflict. Keep every physical label.
        add = all(k -> s.ray[input[k]] || eligible(k,true),sheet.line)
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
        for track in sheet.rounded
            # This fit compares complete strips, including the two
            # sides of an uncertain ruling. It can contradict a
            # shorter trace. Preserve physical marks and any break
            # in the strip imposed by a section or a contact.
            all(track) do k
                i = input[k]
                !s.ray[i] || (s.decision[i]===:undecided &&
                    s.reason[i] in (:weak,:hidden,:facets) && !isfinite(group.sections[k]))
            end || continue
            for k in track
                s.ray[input[k]] = false
            end
        end
        if add
            for k in sheet.line
                s.ray[input[k]] = true
            end
        end
    end
    # Withdraw disputed marks before testing support for a twist.
    dispute!(s,E,wave,sheet)
    # Adjacent panels can be coplanar at a reversal. Every
    # missing segment must still pass the other checks.
    if wave<E.size
        # A curved path can fill holes only in an existing trace.
        # A rounded strip or a definite mark still takes priority.
        for track in sheet.curves
            all(k -> s.ray[input[k]] || eligible(k,true),track) || continue
            interior_rays!(s.ray,input,track)
        end
        for track in sheet.twists
            all(k -> s.ray[input[k]] || eligible(k,true),track) || continue
            for k in track
                s.ray[input[k]] = true
            end
        end
    end
    review_tracks!(s,E,wave,sheet)
    return nothing
end

end

"""
    sheet_alternative(evidence::Evidence, wavelength; model=:bumps)

Compare a shallow open sheet to a smooth graph through its vertices.
Use `:bumps` for disjoint radial bumps about a common plane or `:tangents`
to fit the heights and trial gradients together. The second construction
tests a global bound on the rate of change of the gradient.
Use `:convolution` for a shallow panel mesh. Samples closer than one
wavelength in projection can qualify on a flat patch or in isolated
pairs on a sheet of small slope. Larger clusters can also qualify
when the tangent test bounds the change in slope and a smooth
extension stays close to the whole sheet. All three constructions give
sufficient bounds, which can be loose even when a smooth surface exists.
Return `nothing` when the construction is unavailable. The dimensionless
bounds `height`, `principal` and `combined` give the displacement divided
by the wavelength, and the wavelength times the largest absolute
principal curvature and the Frobenius norm of the derivative of the
unit normal, respectively.

Both comparisons require the displacement test. `directional` compares
each principal curvature to the curvature of a cylinder of radius one
wavelength. `automatic` compares their root sum of squares to the same
quantity. Any model passing the combined test can withhold a mark in
`decide`. When only the first passes, the graph can still dispute a crease under the
radius condition alone. Neither test certifies the generating surface
or the ray field.
"""
function sheet_alternative(evidence::Evidence,wavelength::Real; model=:bumps)
    model isa Symbol && model in (:bumps,:tangents,:convolution) ||
        throw(ArgumentError("choose :bumps, :tangents or :convolution"))
    wave = working_wave(evidence,check_wavelength(wavelength))
    data = SheetModels.sheet_data(evidence)
    isnothing(data) && return nothing
    if model===:convolution
        spacing = SheetModels.graph_spacing(data.mesh,data.X,data.radius)
        return SheetModels.convolution(evidence,wave,spacing)
    end
    fit = model===:bumps ? SheetModels.smooth_competitor : SheetModels.tangent_competitor
    bounds = fit(data.mesh,data.X,data.radius,evidence.settings.steepest_turn)
    return SheetModels.comparison(evidence,wave,bounds)
end
