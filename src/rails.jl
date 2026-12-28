# In units of 2^-150 every finite binary32 value and both midpoints
# to its neighbors are integers. At a power of two the spacing toward
# zero is smaller except in the lowest normal binade. Use open cells
# so the inferred straight line never depends on rounding a tie.
function export_cell(x)
    abs(x) <= Float64(floatmax(Float32)) || return nothing
    d = big(1) << (iszero(x) ? 0 : max(0,exponent(x)+126))
    z = ldexp(x,150)
    isinteger(z) || return nothing
    n = BigInt(z)
    iszero(rem(n,2d)) || return nothing
    near = d>1 && ispow2(abs(n)) ? d>>1 : d
    return n-(n>0 ? near : d), n+(n<0 ? near : d)
end

# Seek an affine coordinate through every open interval at the
# specified stations. Separate the lower and upper endpoints by
# a line. The upper hull of the lower endpoints must lie below
# every upper endpoint, and conversely for the lower hull. These
# tests suffice because between hull vertices both limits are linear.
function common_coordinate(stations,values)
    cells = export_cell.(values)
    any(isnothing,cells) && return false
    for side in (1,2)
        hull = Int[]
        h(i) = cells[i][side]
        function below(i,j,k,y)
            a = (y-h(i))*(stations[k]-stations[i])
            b = (h(k)-h(i))*(stations[j]-stations[i])
            return side==1 ? a<=b : a>=b
        end
        for k in eachindex(stations)
            while length(hull)>=2 && below(hull[end-1],hull[end],k,h(hull[end]))
                pop!(hull)
            end
            push!(hull,k)
        end
        for k in 2:length(hull)
            i,j = hull[k-1],hull[k]
            for p in i+1:j-1
                below(i,p,j,cells[p][3-side]) && return false
            end
        end
    end
    return true
end

# The constraints h⋅z >= 0 require z[6] > 0. Each h ends in -1.
# They have a solution precisely when the origin lies outside the
# convex hull of the first five entries of the rows. Find nonnegative
# weights giving sum(-h*w) = e6. Start with the six unit columns
# and minimize their total weight by the simplex method. At zero
# cost the original columns give a convex combination of the origin.
# At positive optimal cost the dual prices z separate the origin.
# Bland's rule resolves ties. All six rows of the inverse basis share
# a positive denominator, so the pivots need only integer arithmetic.
function rail_solution(rows)
    m = length(rows)
    inverse = [BigInt[i==j for j in 1:6] for i in 1:6]
    basis = collect(m+1:m+6)
    den = big(1)
    while true
        z = zeros(BigInt,6)
        for i in 1:6
            basis[i]>m && (z .+= inverse[i])
        end
        iszero(z[6]) && return nothing
        # Reduced cost of column -h is h⋅z / den. Try the
        # original columns first, then the auxiliary ones.
        incol = findfirst(h -> dot(h,z)<0,rows)
        if isnothing(incol)
            k = findfirst(>(den),z)
            isnothing(k) && return z
            incol = m+k
        end
        d = incol>m ? [r[incol-m] for r in inverse] :
                       [-dot(r,rows[incol]) for r in inverse]
        out = 0
        for j in 1:6
            d[j]>0 || continue
            if out!=0
                a,b = inverse[j][6]*d[out],inverse[out][6]*d[j]
                (a>b || (a==b && basis[j]>basis[out])) && continue
            end
            out = j
        end
        out>0 || error("unbounded rounding feasibility problem")
        for j in 1:6
            j==out && continue
            inverse[j] = div.(d[out]*inverse[j]-d[j]*inverse[out],den)
        end
        basis[out] = incol
        den = d[out]
    end
end


# A straight line can meet the rounding boxes in an arbitrary
# station order only if each coordinate is monotone along the line.
# Reflect decreasing coordinates. For every varying coordinate x,
# the station t has the form a*x+b with a>0. The three intervals for
# t at a point must overlap. This gives linear inequalities in a,b.
# A common translation lets us fix the first b to zero. All strict
# inequalities are homogeneous, so use a unit margin by rescaling t.
function uneven_rail(X)
    coords = Vector{Tuple{BigInt,BigInt}}[]
    for k in 1:3
        v = [x[k] for x in X]
        last(v)<first(v) && (v = -v)
        issorted(v) || return false
        cells = export_cell.(v)
        any(isnothing,cells) && return false
        first(v)==last(v) || push!(coords,cells)
    end
    m = length(coords)
    m>=2 || return m==1
    rows = Vector{BigInt}[]
    for k in 1:m
        h = zeros(BigInt,6)
        h[k],h[end] = 1,-1
        push!(rows,h)
    end
    # Endpoints first, then the interior samples. The separating
    # inequalities at the ends also bound the possible slopes.
    for p in Iterators.flatten(((1,length(X)),2:length(X)-1))
        for i in 1:m, j in 1:m
            i==j && continue
            h = zeros(BigInt,6)
            h[i] = last(coords[i][p])
            h[j] = -first(coords[j][p])
            i>1 && (h[m+i-1]=1)
            j>1 && (h[m+j-1]=-1)
            h[end] = -1
            push!(rows,h)
        end
    end
    z = rail_solution(rows)
    return !isnothing(z) && z[end]>0 && all(h -> dot(h,z)>=0,rows)
end


function common_rail(source,chain,owners)
    paths = ([1],[1])
    parts(i) = owners[minmax(chain[i],chain[i+1])]
    a,b = parts(1)
    for i in 2:length(chain)-1
        c,d = parts(i)
        if a in (c,d)
            push!(paths[2],i)
            b = a==c ? d : c
        elseif b in (c,d)
            push!(paths[1],i)
            a = b==c ? d : c
        else
            return false
        end
    end
    # Each path is uniformly divided, possibly into a different
    # number of steps. Use their product as a common denominator.
    m,n = length.(paths)
    stations = zeros(Int128,length(chain))
    for (path,step) in zip(paths,(n,m))
        for (i,k) in enumerate(path)
            stations[k] = Int128(i-1)*step
        end
    end
    stations[end] = Int128(m)*n
    all(i -> stations[i]>stations[i-1],2:length(chain)) || return false
    return all(k -> common_coordinate(stations,[source[v][k] for v in chain]),1:3)
end


# Two panels of a shell can trace the same crease with unrelated
# subdivisions. In a rounded export the middle of neither run has
# a shared station. Try these cuts together, only when each interval
# would have two owners and both ends of a run are original vertices
# of both paths. The two lips of a slit need not meet either test.
function paired_chains(points,edges,cuts,extra,radius,source,rejected)
    owners = Dict{Tuple{Int,Int},NTuple{2,Int}}()
    function record(k,e)
        a,b = get(owners,k,(0,0))
        iszero(b) || return false
        owners[k] = iszero(a) ? (e,0) : (a,e)
        return true
    end
    inside = Set{Int}()
    for (e,(a,b)) in edges
        u = a
        for v in get(cuts,e,())
            v in inside && return false
            push!(inside,v)
            k = minmax(u,v)
            record(k,e) || return false
            u = v
        end
        k = minmax(u,b)
        record(k,e) || return false
    end
    all(p -> p[1]!=p[2] && !iszero(p[2]),values(owners)) || return false
    neighbors = Dict{Int,Vector{Int}}()
    for (a,b) in keys(owners)
        push!(get!(Vector{Int},neighbors,a),b)
        push!(get!(Vector{Int},neighbors,b),a)
    end
    all(v -> length(neighbors[v])==2,inside) || return false
    seen = Set{Int}()
    function follow!(chain,u,v)
        while v in inside
            v in seen && return false
            push!(seen,v)
            push!(chain,v)
            i,j = neighbors[v]
            u,v = v, u==i ? j : i
        end
        push!(chain,v)
        return true
    end
    for line in values(extra), v in line
        v in seen && continue
        i,j = neighbors[v]
        chain = Int[]
        follow!(chain,v,i) || return false
        push!(reverse!(chain),v)
        push!(seen,v)
        follow!(chain,v,j) || return false
        a,b = points[first(chain)],points[last(chain)]
        L = norm(b-a)
        L > 2radius || return false
        axis = (b-a)/L
        prev = 0.
        for w in @view chain[2:end-1]
            q = points[w]-a
            t = dot(q,axis)
            t-prev > 2radius && norm(cross(q,axis)) <= radius || return false
            prev = t
        end
        L-prev > 2radius || return false
        if !common_rail(source,chain,owners) && !uneven_rail(view(source,chain))
            # A partial join at just the ends can still erase part
            # of an opening. Undo these cuts together.
            for k in 1:length(chain)-1
                append!(rejected,owners[minmax(chain[k],chain[k+1])])
            end
        end
    end
    return true
end

# The fan check in divide! can refuse a cut. Verify the actual
# triangulation before keeping any of the tentative subdivisions.
function closed_division(facets,from,sides,edges,found,extra,points,copy_of,radius,rounding,source)
    cuts = merge(found,extra)
    rejected = Int[]
    paired_chains(points,edges,cuts,extra,radius,source,rejected) || return nothing
    fs,ids,tags = copy(facets),copy(from),copy(sides)
    divide!(fs,ids,tags,cuts,points,copy_of,rounding)
    length(fs)==length(facets)+sum(length,values(cuts)) || return nothing
    mate = pair_by_number(fs)
    all(>(0),mate) || return nothing
    corner(side,i) = side_corners(fs,side)[i]
    # Give each face its own corner indices. Merging only along
    # paired edges must produce a single fan at every vertex.
    corners = [ntuple(k -> side_number(i,k),3) for i in eachindex(fs)]
    parent = collect(eachindex(mate))
    _,twisted = orient!(parent,corners,mate,corner,points)
    isempty(twisted) || return nothing
    fans = zeros(Int,length(points))
    for h in eachindex(mate)
        v = corner(h,1)
        r = find_root(parent,h)
        iszero(fans[v]) || fans[v]==r || return nothing
        fans[v] = r
    end
    if !isempty(rejected)
        for e in rejected
            delete!(found,e)
        end
        return nothing
    end
    return fs,ids,tags,mate
end


# Two borders of an opening can have common tips. Follow maximal
# nearly straight runs through unbranched vertices of the open
# boundary. A closed loop with no such tip is outside this test.
function rail_pairs(points,edges,straight)
    links = Dict{Int,Vector{Int}}()
    for (a,b) in values(edges)
        push!(get!(Vector{Int},links,a),b)
        push!(get!(Vector{Int},links,b),a)
    end
    function through(v)
        length(links[v])==2 || return false
        a,b = links[v]
        x,y = points[v]-points[a],points[b]-points[v]
        return dot(x,y)>0 && norm(cross(x,y))<=straight*norm(x)*norm(y)
    end
    paths = Dict{Tuple{Int,Int},Vector{Vector{Int}}}()
    for (a,arms) in links
        through(a) && continue
        for h in arms
            path = [a,h]
            while through(last(path))
                u,v = links[last(path)]
                push!(path,u==path[end-1] ? v : u)
            end
            last(path)>a || continue
            push!(get!(Vector{Vector{Int}},paths,(a,last(path))),path)
        end
    end
    return paths
end

function rail_lips!(widths,points,edges,straight)
    δ = 128eps(largest_coordinate(points))
    for ((i,j),paths) in rail_pairs(points,edges,straight)
        length(paths)==2 && all(p -> length(p)>=4,paths) || continue
        a,b = points[i],points[j]
        L = norm(b-a)
        L>8δ || continue
        axis = (b-a)/L
        along(v) = dot(points[v]-a,axis)
        # Require at least two interior stations on each straight
        # lip. A single displaced vertex gives no independent slope.
        function parallel(p)
            all(k -> along(p[k])-along(p[k-1])>8δ,2:length(p)) || return false
            for u in (p[2],p[end-1]), k in 2:length(p)-1
                norm(cross(points[p[k]]-points[u],axis)) <= δ || return false
            end
            return true
        end
        all(parallel,paths) || continue
        maximum(p -> along(p[2]), paths)+8δ <
            minimum(p -> along(p[end-1]),paths) || continue
        x,y = paths
        minimum(norm(cross(points[r]-points[s],axis))
                for r in (x[2],x[end-1]) for s in (y[2],y[end-1])) > 8δ || continue
        # A lower estimate of the distance to the opposite path.
        # Keep both tapered ends. All intermediate points lie within
        # 2δ of the segment joining the first and last interior points.
        function distance(v,l,r)
            q = points[v]-points[l]
            d = points[r]-points[l]
            return norm(q-clamp(dot(q,d)/dot(d,d),0.,1.)*d)
        end
        for (p,q) in ((x,y),(y,x))
            u,v = q[2],q[end-1]
            previous = 0.
            for k in 2:length(p)
                w = p[k]
                d = min(distance(w,i,u),distance(w,u,v),distance(w,v,j))-4δ
                widths[minmax(p[k-1],w)] = max(0.,d,previous)
                previous = d
            end
        end
    end
    return widths
end

# A nearby open sheet may share the search region of a closed body.
# Only a common vertex or a proposed subdivision couples their closure
# tests. Include even tentative cuts in the connectivity so a third
# owner or an intersecting fan cannot be dropped from a trial.
function check_shells!(facets,from,sides,edges,found,extra,points,copy_of,
                       radius,rounding,source,aperture,straight,refused_sites,lost)
    altered = !isempty(refused_sites) || !isempty(lost) ||
              any(i -> copy_of[i]!=i,eachindex(copy_of))
    if !altered && isempty(extra)
        protect_lips!(aperture,points,edges,straight,found,extra)
        return nothing
    end
    parent = collect(eachindex(points))
    for (a,b,c) in facets
        unite!(parent,a,b)
        unite!(parent,a,c)
    end
    for cuts in (found,extra), (side,line) in cuts
        a = first(edges[side])
        for v in line
            unite!(parent,a,v)
        end
    end
    root(v) = find_root(parent,v)
    # Do not infer a closed pair or an exposed slit on a component
    # with a lost facet, an ambiguous cluster or a displaced vertex.
    # Protect both the copy and its proposed representative.
    eligible = edges
    if altered
        excluded = Set(root(i) for i in refused_sites)
        for f in lost, v in f
            push!(excluded,root(v))
        end
        for i in eachindex(copy_of)
            i==copy_of[i] && continue
            push!(excluded,root(i),root(copy_of[i]))
        end
        eligible = filter(p -> root(first(last(p))) ∉ excluded,edges)
        filter!(p -> haskey(eligible,first(p)),extra)
    end
    if !isnothing(aperture)
        protect_lips!(aperture,points,eligible,straight,found,extra)
    end
    isempty(extra) && return nothing
    groups = Dict(root(first(edges[side]))=>Int[] for side in keys(extra))
    if !isnothing(aperture)
        for (a,_) in keys(aperture)
            delete!(groups,root(a))
        end
    end
    isempty(groups) && return nothing
    for (f,t) in enumerate(facets)
        component = get(groups,root(first(t)),nothing)
        isnothing(component) || push!(component,f)
    end
    for faces in values(groups)
        if length(faces)==length(facets)
            return closed_division(facets,from,sides,edges,found,extra,points,copy_of,radius,rounding,source)
        end
        # Renumber this component densely. Keep the original face,
        # corner and vertex ordering for the fan and orientation tests.
        sites = sort!(unique(v for f in faces for v in facets[f]))
        index = Dict(v=>i for (i,v) in enumerate(sites))
        F = [map(v -> index[v],facets[f]) for f in faces]
        E = empty(edges)
        anchored,tentative = empty(found),empty(extra)
        for (i,f) in enumerate(faces), k in 1:3
            side = side_number(f,k)
            haskey(edges,side) || continue
            s = side_number(i,k)
            E[s] = map(v -> index[v],edges[side])
            for (part,cuts) in ((anchored,found),(tentative,extra))
                if haskey(cuts,side)
                    part[s] = [index[v] for v in cuts[side]]
                end
            end
        end
        trial = closed_division(F,from[faces],sides[faces],E,anchored,tentative,
                                points[sites],collect(eachindex(sites)),radius,rounding,view(source,sites))
        # The check can reject even anchored end cuts if the paired
        # runs do not fit a line. Transfer these rejections too.
        for s in keys(E)
            side = side_number(faces[facet_of(s)],position_of(s))
            if haskey(tentative,s)
                isnothing(trial) || (found[side]=extra[side])
            elseif !haskey(anchored,s)
                delete!(found,side)
            end
        end
    end
    # Apply the accepted cuts together in the original numbering.
    return nothing
end

function protect_lips!(aperture,points,edges,straight,found,extra)
    rail_lips!(aperture,points,edges,straight)
    for (side,(u,v)) in edges
        haskey(aperture,minmax(u,v)) || continue
        delete!(extra,side)
        delete!(found,side)
    end
    return nothing
end
