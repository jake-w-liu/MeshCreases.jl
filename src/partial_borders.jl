# Piecewise ray choices on regular, partially matching borders. The
# first list contains exposed pieces, the second contains folds whose
# contribution follows the original ray estimate. Flat joins have no
# entry in either list.
struct RimPieces
    exposed::Vector{NTuple{2,Int}}
    folds::Vector{NTuple{2,Int}}
end
RimPieces() = RimPieces(NTuple{2,Int}[], NTuple{2,Int}[])

# On a common line, collect intervals in order of their first endpoint.
# A regular join has at most two incident borders on any open piece.
# Exclude an entire connected overlap if there is a third face, a
# same-side overlap, a side with no support or an internal panel edge.
# A collapsed copy along a supported side supplies no extra arm.
function partial_borders(X, F, panels, valid, support, reason, lost)
    result = Dict{Int,RimPieces}()
    (count(==(:boundary),support) >= 2 || any(==(:boundary),panels.kind)) || return result
    retained = BitSet(lost)
    other = zeros(Int,length(support))
    occupied = falses(length(support))
    for (j,sides) in enumerate(panels.sides)
        resolved = valid[j]
        if !resolved
            a,b,c = F[j]
            has_span(X[a],X[b],X[c]) || continue
            resolved = resolves_in_isolation(X[a],X[b],X[c])
        end
        for k in 1:3
            i = sides[k]
            iszero(i) && continue
            occupied[i] = true
            resolved || continue
            # A discarded wall can obstruct a join, but only a side
            # retained by the missing-contact check may shorten a rim.
            # An end below the face's own resolution supplies no cut.
            if !valid[j] && !(i in retained)
                other[i] = -1
                continue
            end
            support[i] === :boundary || panels.kind[i] === :boundary || continue
            # A recount can leave one supported neighbor on an
            # originally internal or irregular side. Do not discard
            # the other incident faces when testing regularity.
            # Exact copies of a face have the same welded apex.
            apex = F[j][next_side(next_side(k))]
            other[i] = other[i] in (0,apex) ? apex : -1
        end
    end

    replace!(other,-1=>0)

    # Index only open edges. Most meshes have no candidate overlaps.
    lines = Dict{NTuple{6,BigInt},Vector{Int}}()
    for i in eachindex(other)
        iszero(other[i]) && continue
        a,b = panels.edges[i]
        push!(get!(Vector{Int}, lines, facet_line(X[a],X[b])),i)
    end
    function ends(i,k)
        a,b = panels.edges[i]
        X[a][k] < X[b][k] ? (a,b) : (b,a)
    end
    function overlap(line, ids)
        length(ids)>1 || return false
        k = findfirst(!iszero,line)
        sort!(ids; by=i -> X[first(ends(i,k))][k]+0.)
        right = -Inf
        for i in ids
            a,b = ends(i,k)
            X[a][k] < right && return true
            right = X[b][k]
        end
        return false
    end
    filter!(p -> overlap(p...),lines)
    isempty(lines) && return result

    # Internal or unsupported sides can still obstruct a join. An
    # interval belonging only to collapsed triangles supplies no wall.
    for (i,(a,b)) in enumerate(panels.edges)
        occupied[i] && iszero(other[i]) || continue
        ids = get(lines,facet_line(X[a],X[b]),nothing)
        isnothing(ids) || push!(ids,i)
    end
    for (line,ids) in lines
        k = findfirst(!iszero,line)
        # At a common vertex process departures and arrivals together.
        events = Tuple{Int,Int}[]
        for i in ids
            a,b = ends(i,k)
            push!(events,(a,i),(b,-i))
        end
        sort!(events;by=p -> (X[first(p)][k]+0.,last(p)))
        active = Set{Int}()
        plan = Dict{Int,RimPieces}()
        regular = true
        joined = false
        prior = 0
        for (v,e) in events
            if prior != v && !isempty(active) && regular
                edge = minmax(prior,v)
                if length(active)==1
                    push!(plan[only(active)].exposed,edge)
                elseif length(active)==2
                    i,j = active
                    kind = panel_kind(X[prior],X[v],X[other[i]],X[other[j]])
                    joined = true
                    if kind === :crease
                        push!(plan[i].folds,edge)
                        push!(plan[j].folds,edge)
                    elseif kind !== :seam
                        regular = false
                    end
                else
                    regular = false
                end
            end
            prior = v
            if e>0
                push!(active,e)
                regular &= !iszero(other[e])
                plan[e] = RimPieces()
            else
                delete!(active,-e)
                if isempty(active)
                    if regular && joined
                        for (i,pieces) in plan
                            reason[i] === :none && (reason[i] = :joint)
                            result[i] = pieces
                        end
                    end
                    # Clearing a Dict scans its retained capacity.
                    # Bound the scratch tables reused across components.
                    # Otherwise one long tiled stretch followed by many
                    # disjoint pieces can require quadratic clearing.
                    if length(plan) > 16
                        plan = empty(plan)
                        active = empty(active)
                    else
                        empty!(plan)
                    end
                    regular = true
                    joined = false
                end
            end
        end
    end
    return result
end

# First classify open intervals on the original panel lines. Then use
# the same representatives as every other stitched segment. The ends
# of a short exposed remainder can meet at one working vertex.
function align_rims!(rims,groups)
    moved = Dict{Int,Int}()
    for g in groups
        c = g.profile.base.connection
        g.ray_vertex === g.original && continue
        for (j,r) in enumerate(c.vertex)
            v,w = g.original[j],g.ray_vertex[r]
            v == w || (moved[v] = w)
        end
    end
    isempty(moved) && return
    for p in values(rims), edges in (p.exposed,p.folds)
        for (i,(u,v)) in enumerate(edges)
            edges[i] = minmax(get(moved,u,u),get(moved,v,v))
        end
        filter!(e -> e[1] != e[2],edges)
    end
    for g in groups
        isnothing(g.ray_paths) || route_rims!(rims,g)
    end
end

# Keep the individual decisions on exposed and folded pieces. A cut
# from another arm subdivides such a piece, never a missing flat seam.
function route_rims!(rims,g)
    owners = Dict{Int,Vector{Int}}()
    for (i,j) in g.mapping
        haskey(rims,i) && push!(get!(Vector{Int},owners,j),i)
    end
    for (j,e) in g.profile.base.parts
        haskey(owners,j) && haskey(g.ray_paths,e) || continue
        path = g.ray_paths[e]
        rank = Dict(v=>l for (l,v) in enumerate(path))
        for i in owners[j], edges in (rims[i].exposed,rims[i].folds)
            for h in 1:length(edges)
                u,v = edges[h]
                haskey(rank,u) && haskey(rank,v) || continue
                l,r = minmax(rank[u],rank[v])
                r > l+1 || continue
                edges[h] = minmax(path[l],path[l+1])
                for k in l+2:r
                    push!(edges,minmax(path[k-1],path[k]))
                end
            end
        end
    end
end

# A low turn across part of a gap cannot explain the exposed ends
# of a longer rim. Use two disjoint patches with a single, nearly
# straight gap run each. A weld, a split side or a fitted band keeps
# the existing choice. Distances here concern rays only.
function gap_reaches(E, sections, unit, mapping, source)
    m = E.mesh
    result = Tuple{Int,Float64}[]
    iszero(E.connection.joined) && iszero(E.power) || return result
    any(p -> p[2] == GAP,m.neighbors) || return result
    length(E.parts)==length(E.edges)==length(m.edges)==length(mapping) || return result
    all(p -> p[2] >= 0 || p[2] == GAP,m.neighbors) || return result
    X = m.points
    parent = collect(eachindex(X))
    degree = zeros(Int,length(X))
    lips = Int[]
    for (e,(a,b)) in enumerate(m.edges)
        unite!(parent,a,b)
        m.neighbors[e][2] == GAP || continue
        isnan(sections[e]) || return result
        push!(lips,e)
        degree[a] += 1
        degree[b] += 1
    end
    maximum(degree)<=2 || return result
    patches = Dict{Int,Vector{Int}}()
    for v in eachindex(X)
        key = find_root(parent,v)
        push!(get!(Vector{Int},patches,key),v)
    end
    length(patches)==2 || return result
    left,right = values(patches)
    parts = (left,right)
    ends = map(patch -> filter(v -> degree[v]==1,patch),parts)
    all(s -> length(s)==2,ends) || return result
    direction(s) = X[last(s)]-X[first(s)]
    # Treat both chords alike, even when their lengths tie. Require
    # a monotone path. A cycle would have two outgoing sides at its
    # minimum along the common direction.
    axes = map(s -> normalize(direction(s)),ends)
    # Two exports of one line can disagree in direction. If all
    # points are within r of any one line, every triangle projects
    # into a strip of width 2r in its plane. Its minimum altitude
    # cannot exceed 2r. A wider triangle rules out all such lines,
    # including those parallel to neither measured rim.
    # Changing the origin can round a gap open or closed. Work
    # on the stored coordinates before this subtraction. A fixed
    # allowance at the scale of the assembly can erase the entire
    # shorter rim. Allow 16 ulps of a unit length on that rim.
    vertices = findall(!iszero,degree)
    coords = integer_coordinates(source[vertices])
    rank = Dict(v=>i for (i,v) in enumerate(vertices))
    delta(u,v) = coords[rank[v]]-coords[rank[u]]
    square(x) = dot(x,x)
    short2 = minimum(s -> square(delta(s...)),ends)
    # (2e-6 + 16eps())^2 as a ratio of integers. Squaring the
    # altitude test avoids a square root near the decision point.
    scale = big(1)<<48
    width2 = (scale+500_000)^2*short2
    unit2 = (500_000*scale)^2
    function wider(a,b,v)
        u,r = delta(a,b),delta(a,v)
        area2 = square(cross(u,r))
        return area2*unit2 > width2*max(square(u),square(r),square(r-u))
    end
    # Test each gap sample against the chords and both ends of
    # each chain. No violation leaves the original turn estimate
    # in force unless an interior base supplies a witness.

    separated(a,b) = any(v -> v!=a && v!=b && wider(a,b,v),vertices)
    endpoint(e) = any(v -> degree[v]==1,m.edges[e])
    # Two bulges inside the opposing chains can be farther apart
    # than either bulge is from an end chord. Try bases from both
    # endpoints to the farthest interior sample of each chain.
    # On a plateau keep both projection extremes. This choice only
    # proposes triangles. The area test still has to exclude a line.
    function interior(k)
        ia,ib = ends[k]
        axis = axes[k]
        twice(v) = (X[v]-X[ia]) + (X[v]-X[ib])
        height(v) = norm(cross(axis,twice(v)))
        peak = 0.
        for v in parts[k]
            degree[v]==2 && (peak = max(peak,height(v)))
        end
        tie = 64eps()*norm(X[ib]-X[ia])
        peak > tie || return false
        lo,hi = Inf,-Inf
        low,high = 0,0
        for v in parts[k]
            degree[v]==2 && height(v)>=peak-tie || continue
            at = dot(axis,twice(v))
            if at < lo
                lo,low = at,v
            elseif at == lo
                low = 0
            end
            if at > hi
                hi,high = at,v
            elseif at == hi
                high = 0
            end
        end
        for v in (low,high)
            iszero(v) && continue
            (separated(ia,v) || separated(ib,v)) && return true
            low==high && break
        end
        return false
    end
    if !any(s -> separated(s...),ends) &&
       !any(e -> endpoint(e) && separated(m.edges[e]...),lips) &&
       !any(interior,eachindex(parts))
        return result
    end
    sense = sign(dot(axes...))
    abs(sense)==1 || return result
    t = normalize(axes[1]+sense*axes[2])
    noise = 4sqrt(3)*max(unit,eps(largest_coordinate(X)))
    flow = zeros(Int,length(X))
    for e in lips
        a,b = m.edges[e]
        d = X[b]-X[a]
        norm(cross(t,d)) <= E.settings.straight*norm(d)+2noise || return result
        s = sign(dot(t,d))
        iszero(s) && return result
        flow[a] += Int(s)
        flow[b] -= Int(s)
    end
    all(i -> degree[i]!=2 || iszero(flow[i]),eachindex(flow)) || return result

    # A projected patch lies in the interval of its vertices. Pad
    # each projection for the change of origin and the dot product.
    # A large orthogonal coordinate need not hide a narrow gap.
    function interval(n,V)
        lo,hi = Inf,-Inf
        for v in V
            x = dot(n,X[v])
            pad = 16eps()*dot(abs.(n),abs.(X[v]))+floatmin()
            lo,hi = min(lo,x-pad),max(hi,x+pad)
        end
        return lo,hi
    end
    function apart(n,V,span)
        a,b = interval(n,V)
        return max(first(span)-b,a-last(span))
    end
    other(v) = parent[v]==parent[first(parts[1])] ? 2 : 1
    # Require the same endpoint to extend beyond the other patch
    # in both directions of projection. A tilt on a fully matching
    # pair can produce an apparent overhang in one direction.
    spans = map(n -> map(p -> interval(n,p),parts),axes)
    cad = 2max(noise,E.resolution,2e-6*E.size)
    function tail(v)
        d = ntuple(k -> apart(axes[k],(v,),spans[k][other(v)]),2)
        # After both projections establish an overhang, either
        # projected distance is a lower estimate of its clearance.
        return minimum(d)>cad ? maximum(d) : 0.
    end
    reach = Dict(e=>maximum(tail,m.edges[e]) for e in lips)
    maximum(values(reach))>0 || return result

    # Test transverse offsets at both ends and the local frames of
    # all terminal panels. Require a gap along the entire side.
    function across(n)
        norm(n)>0 || return
        u = normalize(n)
        ranges = map(p -> interval(u,p),parts)
        for e in lips
            edge = m.edges[e]
            d = apart(u,edge,ranges[other(first(edge))])
            reach[e] = max(reach[e],d)
        end
    end
    for n in axes, a in ends[1], b in ends[2]
        across(cross(n,cross(X[a]-X[b],n)))
    end
    for e in lips
        any(v -> degree[v]==1,m.edges[e]) || continue
        normal = area_vector(X,m.facets[first(m.neighbors[e])])
        across(normal)
        across(cross(normal,t))
    end
    index = Dict(j=>i for (i,j) in mapping)
    length(index)==length(E.edges) || return result
    for (j,e) in E.parts
        d = get(reach,e,0.)
        d>0 && push!(result,(index[j],d))
    end
    return result
end

# A rounding displacement is a length. Checking the angle of a
# short edge against a fixed number would reject a planar export.
function on_aperture_plane(m,e,center,n,margin)
    face = m.facets[m.neighbors[e][1]]
    return all(i -> abs(dot(m.points[i]-center,n)) <= margin,face)
end

# Direct the sides with material on their left. They must form a
# closed walk. A clockwise walk bounds a hole. Fit its plane from
# the oriented area vector, then check all supporting triangles.
function aperture_plane(m,sides,block,center,perimeter,margin)
    X = m.points
    function area(i)
        t = m.facets[m.neighbors[sides[i][3]][1]]
        a,b,c = X[t[1]],X[t[2]],X[t[3]]
        return cross(b-a,c-a)
    end
    axis = normalize(area(argmax(i -> norm(area(i)),block)))
    net = Dict{Int,Int}()
    total = zero(Vec3)
    for i in block
        a,b,j = sides[i]
        p,q = X[a]-center,X[b]-center
        s = dot(cross(q-p,gap_inward(m,j)),axis) > 0 ? 1 : -1
        net[a] = get(net,a,0)+s
        net[b] = get(net,b,0)-s
        total += s*cross(p,q)
    end
    all(iszero,values(net)) || return nothing
    signed = dot(total,axis)
    abs(signed) > 2margin*perimeter || return nothing
    n = normalize(total)
    for i in block
        on_aperture_plane(m,sides[i][3],center,n,margin) || return nothing
    end
    return (n,signed < 0)
end

# For two edges, project each onto the in-plane normal of the
# other. The signed distance is affine along a segment, so testing
# both endpoints bounds the clearance over both edges. This works
# for a tilted insert too. A hole and an insert can have different
# supporting planes. Keep the smaller width if several lips face
# one side.
function aperture_widths!(reach,E,planes,margin)
    isempty(planes) && return
    m = E.mesh
    X = m.points
    widths = Dict{Int,Float64}()
    for (e,f) in E.gap_pairs
        haskey(planes,e) && haskey(planes,f) || continue
        n,hole = planes[e]
        r,other = planes[f]
        hole || other || continue
        a,b = m.edges[e]
        c,d = m.edges[f]
        p,q = X[b]-X[a],X[d]-X[c]
        g,h = normalize(cross(n,p)),normalize(cross(r,q))
        dot(g,gap_inward(m,e)) < 0 && (g = -g)
        dot(h,gap_inward(m,f)) < 0 && (h = -h)
        dot(g,h) < 0 || continue
        width = min(dot(g,X[a]-X[c]),dot(g,X[a]-X[d]),
                    dot(h,X[c]-X[a]),dot(h,X[c]-X[b]))
        for j in (e,f)
            widths[j] = min(get(widths,j,Inf),width)
        end
    end
    for (e,width) in widths
        reach[e] = ldexp(max(width-2margin,0.0),-E.power)
    end
end


# A narrow aperture can have facing sides that look like a pair of
# disconnected lips. Look for an entire boundary circuit that bounds
# an opening. From every side the center must be strictly opposite
# the incident triangle. This rejects outer rims and a pair of
# disconnected triangles, even when the sides project identically.
# Use blocks so that openings meeting at one vertex remain separate.
function aperture_reaches!(reaches,E,mapping)
    m = E.mesh
    any(p -> p[2] == GAP,m.neighbors) || return
    parent = collect(eachindex(m.points))
    sides = Tuple{Int,Int,Int}[]
    for (e,(u,v)) in enumerate(m.edges)
        m.neighbors[e][2] in (BORDER,GAP) || continue
        push!(sides,(u,v,e))
        unite!(parent,u,v)
    end
    groups = Dict{Int,Vector{Int}}()
    for (i,(u,_,_)) in enumerate(sides)
        push!(get!(Vector{Int},groups,find_root(parent,u)),i)
    end
    X = m.points
    reach = Dict{Int,Float64}()
    planes = Dict{Int,Tuple{Vec3,Bool}}()
    # A ring at the end of a cone can also face its center. If its
    # counterpart is on a different circuit, this test measures the
    # slope of the cone, not a gap. Use the center only for a pair
    # of lips on the same circuit. The planar test below measures
    # separation directly and also covers a separate insert.
    opposite = Dict(E.gap_pairs)
    margin = max(2E.resolution,2e-6*E.size)
    for group in values(groups)
        ray_blocks(group,sides) do block
            any(i -> m.neighbors[sides[i][3]][2] == GAP,block) || return
            vertices = unique!(Int[v for i in block for v in sides[i][1:2]])
            length(vertices) == length(block) || return
            # Integrate position along the polygon. Counting vertices
            # instead moves the center if only one lip is subdivided.
            origin = X[first(vertices)]
            moment = zero(Vec3)
            length_sum = 0.0
            for i in block
                u,v,_ = sides[i]
                span = norm(X[u]-X[v])
                moment += span*((X[u]-origin)+(X[v]-origin))
                length_sum += span
            end
            length_sum > 0 || return
            center = origin + moment/(2length_sum)
            plane = aperture_plane(m,sides,block,center,length_sum,margin)
            if !isnothing(plane)
                for i in block
                    planes[sides[i][3]] = plane
                end
            end
            distance = Inf
            for i in block
                u,v,e = sides[i]
                normal = gap_inward(m,e)
                distance = min(distance,dot(X[u]-center,normal),dot(X[v]-center,normal))
            end
            distance > margin || return
            circuit = Set(sides[i][3] for i in block)
            for e in circuit
                get(opposite,e,0) in circuit || continue
                reach[e] = ldexp(2*(distance-margin),-E.power)
            end
        end
    end
    aperture_widths!(reach,E,planes,margin)
    isempty(reach) && return
    by_input = Dict{Int,Float64}()
    for (k,e) in E.parts
        haskey(reach,e) || continue
        by_input[k] = max(get(by_input,k,0.0),reach[e])
    end
    for (i,k) in mapping
        haskey(by_input,k) && push!(reaches,(i,by_input[k]))
    end
end
