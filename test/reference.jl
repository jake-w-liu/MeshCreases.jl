# The unoptimized Creases program supplies the local decisions. Check
# every field against it, then also check the public result against a
# direct calculation of the sheet ambiguity rule. MESHCREASES_REFERENCE
# names that program. MESHCREASES_MESHES sets the sample count.

module Reference
include(ENV["MESHCREASES_REFERENCE"])
end
const Other = Reference.Creases

"A random body: its kind, its mesh, and whether its vertices are shared or displaced."
function random_mesh(rng)
    between(a, b) = a + (b - a) * rand(rng)
    irregular = rand(rng, Bool) ? Dice(rand(rng, 1:10^6)) : nothing
    around, along = rand(rng, 6:40), rand(rng, 1:12)
    kind = rand(rng, 1:8)
    body = if kind == 1
        box(ntuple(_ -> between(0.3, 2), 3), rand(rng, 1:6); irregular)
    elseif kind == 2
        cylinder(between(0.2, 1), between(0.3, 2), around, along, rand(rng, 1:5); irregular)
    elseif kind == 3
        sphere(between(0.3, 1), around, rand(rng, 4:16); irregular)
    elseif kind == 4
        lens(between(0.3, 1), between(0.05, 2.5), around, along; irregular)
    elseif kind == 5                                    # two curved walls that meet at a crease
        a, b, c, d = between(-0.5, 0.5), between(-0.5, 0.5), between(-0.4, 0.4), between(0, 0.8)
        sheet((x, y) -> a * x * abs(x) + b * x^2 + c * y^2 - d * abs(x), [-1, 0, 1], [rand(rng, 2:9), rand(rng, 2:9)], rand(rng, 3:14); irregular)
    elseif kind == 6                                    # a crease or a narrow bend between two mesh lines
        d, x0, w = between(0.02, 1), between(0, 0.1), between(0.001, 0.05)
        sheet((x, y) -> -d * sqrt((x - x0)^2 + w^2), [-1, 0, 1], [rand(rng, 3:9), rand(rng, 3:9)], rand(rng, 3:14); irregular)
    elseif kind == 7                                    # curvature that changes from cell to cell
        a, b = between(1.01, 1.3), between(0.05, 0.4)
        sheet((x, y) -> b * sqrt(x + a) - 0.1y^2, [-1, 1], [rand(rng, 4:12)], rand(rng, 4:12); irregular)
    else                                                # two tubes with different divisions
        r, h = between(0.3, 0.8), between(0.3, 1)
        wall(n, z0, z1) = revolved([(line((r, z0), (r, z1)), rand(rng, 1:5))], n; irregular)
        points, triangles = together(wall(around, 0.0, h), wall(rand(rng, 6:40), h, 2h))
        Body(points, triangles, zeros(Int, length(triangles)), Set{NTuple{2,Int}}())
    end
    points, triangles = body.points, body.triangles
    if rand(rng) < 0.3                                  # errors of the coordinates
        noise = 10.0^between(-9, -2.5)
        points = [x + noise * randn(rng, Point) for x in points]
    end
    if rand(rng) < 0.3                                  # no shared vertices
        points, triangles, _ = facet_soup(Body(points, triangles, body.walls, body.smooth), rng; change=rand(rng, Bool) ? identity : x -> Point(Float32.(x)))
    end
    return points, triangles
end

function reference_jets(m,xy,z,tie)
    n = length(xy)
    # Solve for the affine slope in each face and average those
    # slopes with projected area weights at incident vertices.
    weight = zeros(n)
    G = fill(zero(first(xy)),n)
    for face in m.facets
        i,j,k = face
        A = hcat(xy[j]-xy[i],xy[k]-xy[i])
        q = abs(det(A))
        g = A' \ SVector(z[j]-z[i],z[k]-z[i])
        for v in face
            G[v] += q*g
            weight[v] += q
        end
    end
    minimum(weight)>tie || return nothing
    G ./= weight
    K = 0.
    for j in 2:n, i in 1:j-1
        d = xy[i]-xy[j]
        r = norm(d)
        r^2>tie || return nothing
        a = abs(2(z[i]-z[j])-dot(G[i]+G[j],d))
        K = max(K,(a+hypot(a,r*norm(G[i]-G[j]))+tie)/(r^2-tie))
    end
    return G,K
end

# The comparison program ends at the local classifier. Check the public
# decision separately. Use the same chart and path definitions, but visit
# every pair and every triangle directly, without spatial pruning.
function reference_graph(m, data, steepest)
    X = data.X
    xy = [SVector(p[1],p[2]) for p in X]
    z = last.(X)
    n = length(X)
    slope = tan(min(pi/4,steepest/2))
    tie = 1e-9
    distance(i,j) = norm(xy[i]-xy[j])

    function bumps()
        delta = (maximum(z)-minimum(z))/2+tie
        h = minimum(distance(i,j) for (i,j) in m.edges)
        r = h/2-tie
        2delta < r*slope || return nothing
        minimum(distance(i,j) for j in 2:n for i in 1:j-1)>2r+tie || return nothing
        height = delta
        for face in m.facets
            center = sum(xy[i] for i in face)/3
            reach = maximum(norm(xy[i]-center) for i in face)+r+tie
            if reach>=7h
                height = 2delta
                break
            end
            for i in 1:n
                norm(xy[i]-center)<=reach || continue
                height = max(height,maximum(abs(z[i]-z[j]) for j in face))
            end
        end
        return ((height+tie)*data.radius,6delta/(r^2*data.radius))
    end

    function tangents()
        jets = reference_jets(m,xy,z,tie)
        isnothing(jets) && return nothing
        G,K = jets
        bound = height = 0.
        for (i,j) in m.edges
            d = xy[i]-xy[j]
            dg = G[i]-G[j]
            q = K^2*dot(d,d)-dot(dg,dg)
            bound = max(bound,q/3)
            height = max(height,(q/K+2abs(dot(dg,d)))/12)
        end
        maximum(norm,G)+sqrt(bound)+tie<slope || return nothing
        return ((height+tie)*data.radius,K/data.radius)
    end
    return (bumps(),tangents())
end

function reference_held(P,line)
    # Unscaled least squares by SVD, with leverage from the full
    # pseudoinverse. Hold out the tested vertices.
    xy = [p[j] for p in P,j in 1:2]
    W = xy[line,:]
    mean = sum(W;dims=1)/length(line)
    s = svd(W.-mean)
    s.S[1]^2>1.e-9 && s.S[2]<sin(.05)*s.S[1] || return false
    d = abs.((xy.-mean)*s.V[:,2])
    t = (xy.-mean)*s.V[:,2]
    band = maximum(d[line])+1.e-9
    min(count(u -> u>band,t),count(u -> u< -band,t))>=6 || return false
    keep = setdiff(eachindex(P),line)
    x,y = eachcol(xy)
    A = [one.(x) x y x.^2 x.*y y.^2 d]
    z = last.(P)
    F = A[keep,:]
    rank(F)==7 || return false
    C = pinv(F)
    b = C*z[keep]
    rms = norm(z[keep]-F*b)/sqrt(length(keep)-7)
    abs(b[end])>4rms*norm(C[end,:])+1.e-9 || return false
    response = sum(A[line,:]*C;dims=1)/length(line)
    bias = abs(sum(z[line]-A[line,:]*b)/length(line))
    return bias<2rms*sqrt(sum(abs2,response)+1/length(line))+1.e-9
end

# Build maximal straight paths independently of the production row
# traversal. On the link of each interior vertex, pair two neighbors
# only if each has exactly one possible continuation.
function reference_tracks(E)
    data = MC.SheetModels.sheet_data(E;check_rows=true)
    isnothing(data) && return nothing
    m = data.mesh
    P = [SVector(p[1],p[2]) for p in data.X]
    index = Dict(minmax(i,j)=>k for (k,(i,j)) in enumerate(m.edges))
    border = Set{Int}()
    nb = [Int[] for _ in P]
    for ((i,j),k) in index
        if m.neighbors[k][2]>0
            push!(nb[i],j)
            push!(nb[j],i)
        else
            push!(border,i,j)
        end
    end
    pair = Dict{NTuple{2,Int},Int}()
    for (v,n) in enumerate(nb)
        v in border && continue
        length(n)<=96 || continue
        opposite(i,j) = dot(P[i]-P[v],P[j]-P[v]) <
            -(cos(.05)+1.e-9)*norm(P[i]-P[v])*norm(P[j]-P[v])
        mates = Dict(i=>[j for j in n if opposite(i,j)] for i in n)
        for i in n
            length(mates[i])==1 || continue
            j = only(mates[i])
            length(mates[j])==1 && (pair[(i,v)]=j)
        end
    end
    links(p) = [index[minmax(p[i],p[i+1])] for i in 1:length(p)-1]
    function residual(k)
        t = abs(m.turns[k])
        r = abs(E.excess[k])
        return r > E.settings.certain*E.roundoff[k] &&
            (r > E.settings.straight*t || r > 3*E.errors[k])
    end
    turns(k) = !E.flat[k] || abs(m.turns[k])>1.e-9
    blocked = Set{Int}()
    tracks = Set(k for k in eachindex(m.edges) if m.neighbors[k][2]>0 && turns(k))
    function chain(i,j)
        a = [i,j]
        while haskey(pair,(a[end-1],a[end]))
            nxt = pair[(a[end-1],a[end])]
            nxt in a && return Int[]
            push!(a,nxt)
        end
        return a
    end
    paths = Vector{Int}[]
    legs = Vector{Int}[]
    partial = Vector{Int}[]
    single = Vector{Int}[]
    for v in border, w in nb[v]
        arm = chain(v,w)
        length(arm)>=4 || continue
        if arm[end] in border
            if arm[end]>v && length(arm)>=7
                ids = links(arm)
                any(turns,ids) && union!(tracks,ids)
                any(k -> turns(k) && residual(k),ids) && push!(paths,arm)
            end
        elseif length(nb[arm[end]])<=96
            push!(legs,arm)
            length(arm)>=5 && push!(single,arm[1:end-1])
        end
        length(arm)>=5 && push!(partial,arm[1:end-1])
    end
    supported = any(paths) do line
        k = links(line)
        count(e -> !E.flat[e] && E.creases[e] && !iszero(E.excess[e]),k)>=length(k)/2
    end
    for line in paths
        ids = links(line)
        jump = E.excess[ids]
        steady = abs(sum(jump))>2sum(abs,jump)/3+1.e-9*length(ids)
        corroborated = count(k -> turns(k) && residual(k),ids)>=length(ids)/2
        if (steady && supported && corroborated) || length(paths)*length(P)>1<<20 ||
                reference_held(data.X,line)
            union!(blocked,ids)
        end
    end
    direct = vcat(legs,single)
    for a in direct, b in direct
        last(a)==last(b) && length(intersect(a,b))==1 || continue
        union!(blocked,links(a),links(b))
    end
    for a in legs
        u = last(a)
        for v in nb[u]
            haskey(pair,(v,u)) && continue
            mid = chain(u,v)
            length(mid)>=4 && length(nb[mid[end]])<=96 || continue
            for b in Iterators.flatten((legs,partial))
                last(mid)==last(b) || continue
                sequence = vcat(a[1:end-1],mid,reverse(b[1:end-1]))
                allunique(sequence) && union!(blocked,links(sequence))
            end
        end
    end
    spacing = data.shallow ? reference_spacing(m,data) : 0.
    return (;blocked,tracks,spacing,input=data.input)
end

# Minimize the signed quadratic at its endpoints and stationary
# point. Measure all pairs directly. Compare planes over exact
# rationals before rotating the mesh into the chart.
function reference_spacing(m,data)
    P = data.X
    xy = [SVector(p[1],p[2]) for p in P]
    rim = [e for (k,e) in enumerate(m.edges) if m.neighbors[k][2]==0]
    endpoints = Set(Iterators.flatten(rim))
    function admissible(k)
        for (i,j,l) in m.facets
            x,y,z = cross(P[j]-P[i],P[l]-P[i])
            k*hypot(x,y)+1.e-9 < abs(z) || return false
        end
        h(a,b) = a[1]*b[1]+a[2]*b[2]-(k*a[3])*(k*b[3])
        pad(a) = 1.e-9*min(1.,max(norm(a),1.e-9))
        for (i,j) in rim, l in endpoints
            l in (i,j) && continue
            a,b = P[i]-P[l],P[j]-P[l]
            d = b-a
            min(h(a,a)-pad(a),h(b,b)-pad(b))>0 || return false
            u = pad(b)-pad(a)-2h(a,d)
            if 0<u<2h(d,d)
                t = u/(2h(d,d))
                h(a+t*d,a+t*d)>(1-t)*pad(a)+t*pad(b) || return false
            end
        end
        return true
    end
    admissible(16) || return 0.
    distances = fill(Inf,length(P))
    for i in eachindex(P), j in 1:i-1
        d = norm(xy[i]-xy[j])
        distances[i] = min(distances[i],d)
        distances[j] = min(distances[j],d)
    end
    d = minimum(distances)
    edge = minimum(norm(xy[i]-xy[j]) for (i,j) in m.edges)
    ordinary = edge>4.e-9 && d>edge/2 ? d-2.e-9 : 0.
    admissible(32) || return ordinary*data.radius
    tangents = reference_jets(m,xy,last.(P),1.e-9)
    if !isnothing(tangents)
        G,K = tangents
        if maximum(norm,G)+1.e-9 < 1/32
            ordinary = max(ordinary,1/(2K)-2.e-9)
        end
    end
    second = fill(Inf,length(P))
    for i in eachindex(P)
        first = Inf
        for j in eachindex(P)
            i==j && continue
            d = norm(xy[i]-xy[j])
            if d<first
                second[i],first = first,d
            else
                second[i] = min(second[i],d)
            end
        end
    end
    initial = minimum(max(norm(xy[i]-xy[j]),norm(xy[i]-xy[k]),norm(xy[j]-xy[k]))
                      for (i,j,k) in m.facets)
    if initial>4.e-9 && minimum(second)>initial/2 && admissible(48)
        ordinary = max(ordinary,(minimum(second)-2.e-9)/3)
    end

    Q = map(p->Rational{BigInt}.(p),m.points)
    owners = zeros(Int,length(Q))
    planes = map(enumerate(m.facets)) do (t,(i,j,k))
        owners[i]=owners[j]=owners[k]=t
        n = cross(Q[j]-Q[i],Q[k]-Q[i])
        n /= n[findfirst(!iszero,n)]
        return n,dot(Q[i],n)
    end
    function side(p,a,b)
        x,y = p-a,b-a
        if 0<dot(x,y)<dot(y,y)
            return abs(x[1]*y[2]-x[2]*y[1])/norm(y)
        end
        return min(norm(x),norm(p-b))
    end
    best = Inf
    for i in sortperm(distances)
        distances[i]>=best && break
        clearance = Inf
        for (t,(a,b,c)) in enumerate(m.facets)
            planes[t]==planes[owners[i]] && continue
            for (j,k) in ((a,b),(b,c),(c,a))
                clearance = min(clearance,side(xy[i],xy[j],xy[k]))
            end
            clearance<=3distances[i] && break
        end
        best = min(best,max(distances[i],clearance/3))
    end
    return max(ordinary,best-2.e-9)*data.radius
end

function reference_short(b,E,tracks,wavelength)
    isnothing(tracks) && return b
    w = MC.working_wave(E,wavelength)
    η = 8*(1/3-3/5+3/7-1/9)
    h = (16/pi)*(1-1+3/5-1/7)
    fits = w<tracks.spacing && (1+2η)/16+1.e-9 < tan(min(pi/4,E.settings.steepest_turn/2)) &&
        1.1*(η/16 + 1.e-9) < E.settings.tolerance &&
        1.1*(sqrt(2)*(h+6η)/8 + 1.e-9)<1
    out = deepcopy(b)
    for (k,i) in enumerate(tracks.input)
        b.proven[i] && E.mesh.neighbors[k][2]>0 || continue
        if b.label[i]===:crease
            fits || continue
        else
            !E.flat[k] && E.creases[k] && !iszero(E.excess[k]) && continue
            k in tracks.blocked || (fits && k in tracks.tracks) || continue
        end
        out.proven[i] = false
        out.reason[i] = :facets
    end
    return out
end


function reference_sheet(E)
    S = MC.SheetModels
    data = S.sheet_data(E)
    isnothing(data) && return nothing
    m = data.mesh
    topology = S.connectivity(m)
    isnothing(topology) && return nothing
    bounds = reference_graph(m,data,E.settings.steepest_turn)
    all(isnothing,bounds) && return nothing
    # The determinant of a sum of unit direction projectors equals
    # the sum of squared cross products over unordered pairs.
    xy = [SVector(p[1],p[2]) for p in data.X]
    inner = [MC.is_inner(m,k) for k in eachindex(m.edges)]
    eligible = inner .& (.!E.flat .| (abs.(m.turns).>1e-9))
    directions = [SVector{2,Float64}[] for p in xy]
    for k in findall(eligible)
        i,j = m.edges[k]
        u = normalize(xy[i]-xy[j])
        push!(directions[i],u)
        push!(directions[j],u)
    end
    crossing = map(directions) do v
        area2 = sum((det(hcat(v[i],v[j]))^2 for j in 2:length(v) for i in 1:j-1);init=0.)
        area2 > 1e-9*length(v)^2
    end
    for (k,(i,j)) in enumerate(m.edges)
        eligible[k] |= crossing[i] || crossing[j]
    end
    for path in S.path_charts(data.X,topology)
        for (i,j) in zip(path.line,Iterators.drop(path.line,1))
            eligible[topology.index[minmax(i,j)]] = true
        end
    end
    return (;bounds,input=data.input,inner,eligible)
end

# At a flat end, use the two incident triangles to identify
# the other sides that touch its outer vertex. For a decreasing
# path of turns, each later lower bound must fit under every
# earlier upper bound. Check all pairs without the running bound.
# Enumerate both triples independently and keep the interval they
# enclose. Use the unoptimized local fit for the jump signs.
function reference_gaps(E,other)
    S = MC.SheetModels
    data = S.sheet_data(E,5)
    ids = BitSet()
    isnothing(data) && return ids
    topology = S.connectivity(data.mesh)
    isnothing(topology) && return ids
    for line in S.paths(data.X,topology,8,cospi(1/8))
        path = [topology.index[minmax(a,b)] for (a,b) in zip(line,line[2:end])]
        function anchor(e)
            return other.creases[e] && !other.flat[e] ? sign(other.excess[e]) : 0.
        end
        signs = anchor.(path)
        for k in eachindex(path)
            iszero(signs[k]) || continue
            for direction in (-1,1)
                any(i -> signs[i]==signs[i+1]==signs[i+2]==direction,1:k-3) || continue
                any(j -> signs[j]==signs[j-1]==signs[j-2]==direction,k+3:length(path)) || continue
                push!(ids,data.input[path[k]])
            end
        end
    end
    return ids
end

function reference_reversals(E)
    S = MC.SheetModels
    m = E.mesh
    ids = BitSet()
    maximum(m.turns;init=0.)>1e-9 && minimum(m.turns;init=0.) < -1e-9 || return ids
    data = S.sheet_data(E,5)
    isnothing(data) && return ids
    m = data.mesh
    topology = S.connectivity(m)
    isnothing(topology) && return ids
    function direction(v,k)
        adjacent = E.flat[k] ?
            [i for f in m.neighbors[k] for i in m.facet_edges[f] if i!=k && v in m.edges[i]] : [k]
        all(i -> m.neighbors[i][2]>0 && !E.flat[i] &&
                 abs(m.turns[i])<E.settings.steepest_turn-1e-9,adjacent) || return 0.
        s = sum(i -> sign(m.turns[i]),adjacent)
        return abs(s)==length(adjacent) ? sign(s) : 0.
    end
    for line in S.paths(data.X,topology,3)
        links = [topology.index[minmax(a,b)] for (a,b) in zip(line,line[2:end])]
        orientation = direction(first(line),first(links))
        orientation*direction(last(line),last(links))<0 || continue
        all(isfinite,E.roundoff[links]) || continue
        x = orientation*m.turns[links]
        low = x-E.roundoff[links]
        high = x+E.roundoff[links]
        all(low[j]<=high[i] for j in eachindex(links) for i in 1:j) || continue
        union!(ids,data.input[links])
    end
    return ids
end

function reference_sheets(public_result, disputed)
    result = deepcopy(public_result)
    for i in disputed
        result.proven[i] && result.label[i]===:seam || continue
        result.proven[i] = false
        result.reason[i] = :facets
    end
    return result
end


function reference_public(b, E, wavelength, sheet)
    isnothing(sheet) && return b
    wave = MC.working_wave(E,wavelength)
    possible = any(sheet.bounds) do lens
        !isnothing(lens) && lens[1] < wave*E.settings.tolerance/1.1 &&
            sqrt(2.)*lens[2]*wave < 1/1.1
    end
    possible || return b
    result = deepcopy(b)
    for (k,i) in enumerate(sheet.input)
        sheet.inner[k] && b.proven[i] || continue
        if b.label[i]===:crease || sheet.eligible[k]
            result.proven[i] = false
            result.reason[i] = :facets
        end
    end
    return result
end

# Use the independent fit in the reference program. A retained fold
# on any resolved piece prevents a geometric seam mark even if the
# wavelength test in the older program suppressed that ray.
function reference_marks(result, other)
    marks = deepcopy(result)
    folded = Set(i for (i,e) in other.parts if other.mesh.neighbors[e][2] > 0 &&
        isnan(other.joints[e]) && other.creases[e] && !other.flat[e] && abs(other.excess[e])>0)
    for i in findall(result.proven)
        result.label[i]===:seam && i in folded || continue
        marks.proven[i] = false
        marks.reason[i] = :weak
    end
    return marks
end

# The original program compares the two wall offsets by ratio alone.
# Rebuild the terminal wall fits with its own geometry. In each view
# express both offsets in units of the mean triangle height. Compare
# the two minima before and after allowing the angular tie margin.
function reference_angles(other)
    m = other.mesh
    settings = other.settings
    inner = [e for e in eachindex(m.edges) if Other.is_inner(m,e)]
    walls = Other.Walls(m,copy(other.creases),settings)
    Other.look_at_rows!(walls,inner)
    candidates = [e for e in inner if !iszero(other.errors[e]) && any(r -> r.closed,walls.rows[e])]
    Other.look_at_both_sides!(walls,candidates)
    revised = copy(other.excess)
    for e in candidates
        rows = walls.rows[e]
        theta = m.turns[e]
        widths = map(f -> Other.height_over(m,f,e),m.neighbors[e])
        height = sum(widths)/2
        # A chamfer uses the first row alone.
        narrow = map(row -> Other.is_one_cell(walls,row),rows)
        any(narrow[j] && Other.is_straight(rows[3-j],theta,settings) for j in 1:2) && continue
        views = filter(v -> v.used>0,walls.views[e])
        function spread(v)
            return maximum((v.distances[j] - settings.uneven*v.distances[3-j])/height
                           for j in 1:2 if rows[j].closed)
        end
        any(v -> 0<spread(v)<=1e-9,views) || continue
        function estimate(limit)
            choices = Tuple{Float64,Float64}[]
            for v in views
                spread(v)<=limit || continue
                c,u = Other.excess_and_error(v,settings)
                error = u+(v.cubes+abs(theta)^3)/12+1e-9
                push!(choices,(error,c))
            end
            if any(narrow) || isempty(choices)
                q = map((r,b) -> b ? r.near : r.mean,rows,narrow)
                push!(choices,(settings.crease_part*sum(abs,q)+1e-9,theta-sum(q)))
            end
            return last(argmin(first,choices))
        end
        @assert isequal(estimate(0.),other.excess[e]) (e,estimate(0.),other.excess[e])
        revised[e] = estimate(1e-9)
    end
    isequal(revised,other.excess) && return other
    corrected = deepcopy(other)
    copyto!(corrected.excess,revised)
    return corrected
end

# Preserve all fields of the original comparison, except the angles
# of sides carrying one of the revised fits. Use the reference program
# to rank the pieces of a subdivided side after the change.
function reference_selection(original,corrected,wavelength)
    result = Other.decide(original,wavelength)
    original === corrected && return result
    affected = BitSet(i for (i,e) in original.parts if
                      !isequal(original.excess[e],corrected.excess[e]))
    new = Other.decide(corrected,wavelength)
    for i in affected
        result.angle[i] = new.angle[i]
    end
    @assert isequal(result.angle,new.angle)
    return result
end

function same_selection(a,b)
    @test a.edges == b.edges
    @test a.label == b.label
    @test a.proven == b.proven
    @test a.reason == b.reason
    @test isequal(a.angle, b.angle)
    @test a.sides == b.sides && a.vertex == b.vertex
    @test (a.joined, a.refused, a.gaps) == (b.joined, b.refused, b.gaps)
end

@testset "the same results as another program" begin
    rng = Xoshiro(2026)
    for _ in 1:parse(Int, get(ENV, "MESHCREASES_MESHES", "200"))
        points, triangles = random_mesh(rng)
        ours = Evidence(points, triangles)
        theirs = Other.Evidence(points, triangles)
        corrected = reference_angles(theirs)
        @test isequal(ours.excess,corrected.excess)
        sheet = reference_sheet(ours)
        tracks = reference_tracks(ours)
        disputed = union(reference_reversals(ours),reference_gaps(ours,theirs))
        for wavelength in (0.02, 0.1, 0.5, 2.0)
            baseline = reference_selection(theirs,corrected,wavelength)
            raw = MC.local_decision(ours,wavelength,0.)
            same_selection(raw,baseline)
            expected = reference_public(baseline,ours,wavelength,sheet)
            previous = reference_sheets(expected,disputed)
            geometric = reference_short(previous,ours,tracks,wavelength)
            same_selection(MC.SheetModels.check_sheet(raw,ours,wavelength),geometric)
            same_selection(decide(ours,wavelength), reference_marks(geometric,theirs))
        end
    end
end
