"""
    MeshAnalysis(points, triangles; settings=Settings())

Analyze an assembly once for reuse across wavelengths. Points are welded
by exact stored position for reporting. Separate distant components before
estimating any physical length, and use a local coordinate system in each
group. Triangles with unresolved area remain in the side map. Their
physical edges receive no mark. See [`analyze_edges`](@ref).
"""
struct MeshAnalysis
    panels::FacetEdges
    reason::Vector{Symbol}
    groups::Vector{AnalysisGroup}
    flat_joints::Vector{Int}
    enclosed_joints::Vector{Int}
    open_joints::Vector{Int}
    crossed::BitVector
    crossing_rays::BitVector
    support::Vector{Symbol}
    points::Vector{Vec3}
    panel_only::Vector{Tuple{Int,Bool}}
    rims::Dict{Int,RimPieces}
end

struct EdgeAnalysis
    edges::Vector{NTuple{2,Int}}
    kind::Vector{Symbol}
    turn::Vector{Float64}
    decision::Vector{Symbol}
    ray::BitVector
    reason::Vector{Symbol}
    sides::Vector{NTuple{3,Int}}
    vertex::Vector{Int}
end
decisions(x::EdgeAnalysis) = copy(x.decision)
function Base.show(io::IO, s::EdgeAnalysis)
    print(io, "EdgeAnalysis with ", length(s.edges), " sides, ",
          count(==(:undecided), s.decision), " undecided and ", count(s.ray), " selected for rays")
end

function face_groups(X, F)
    parent = collect(eachindex(X))
    for (a,b,c) in F
        unite!(parent,a,b)
        unite!(parent,a,c)
    end
    # Keep nearby loose facets together for gaps, contacts and T junctions.
    # A pair of already closed solids has no open sides to stitch. Require
    # intersecting triangles before grouping them, even for a very thin gap.
    if any(t -> find_root(parent,t[1]) != find_root(parent,F[1][1]), F)
        component = [find_root(parent,t[1]) for t in F]
        incidence = Dict{Tuple{Int,Int},Int}()
        for t in F, k in 1:3
            e = minmax(t[k],t[next_side(k)])
            incidence[e] = get(incidence,e,0)+1
        end
        closed = trues(length(X))
        for ((i,_),n) in incidence
            n == 2 || (closed[find_root(parent,i)] = false)
        end
        box_pairs(X,F,1/16) do i,j
            a,b = component[i],component[j]
            find_root(parent,a) == find_root(parent,b) && return
            if closed[a] && closed[b]
                overlaps(panel_box(X,F[i],0.0),panel_box(X,F[j],0.0)) || return
                P,_ = local_frame(X[[F[i]...,F[j]...]])
                possible_contact((P[1],P[2],P[3]),(P[4],P[5],P[6]),128eps()) || return
            end
            unite!(parent,a,b)
        end
    end
    groups = Dict{Int,Vector{Int}}()
    for i in eachindex(F)
        push!(get!(Vector{Int},groups,find_root(parent,F[i][1])),i)
    end
    return values(groups)
end

# Remove common offsets before changing units. Scaling the largest
# coordinate first can underflow lengths in either other direction.
# Opposite endpoints can overflow a subtraction. Halve only in that case.
function local_frame(X)
    lo = reduce((u,v) -> min.(u,v), X)
    hi = reduce((u,v) -> max.(u,v), X)
    half = !all(isfinite, hi-lo)
    radius = maximum(half ? hi/2-lo/2 : hi-lo)
    q = iszero(radius) ? 0 : -exponent(radius)
    Y = [ldexp.(half ? x/2-lo/2 : x-lo, q) for x in X]
    return Y, q - half
end

function resolved_in_frame(a,b,c)
    area = norm(cross(b-a,c-a))
    width = max(norm(a-b),norm(a-c),norm(b-c))
    return area > 128eps()*width
end

# Use the same single-face test during assembly and when counting
# neighbors that may have disappeared at a larger group scale.
# The caller has already established positive area.
function resolves_in_isolation(a,b,c)
    resolves_height(a,b,c,256eps()) && return true
    ordered = sort!([a,b,c]; by=x -> Tuple(x .+ 0.0))
    Y,_ = local_frame(ordered)
    return resolved_in_frame(Y...)
end

# A soup of independently rounded facets can close to a shell, while
# every edge of the input remains a boundary. Treat the join as a model
# of the wall only with complete, one-to-one facet correspondence,
# unique double incidence, no loose ends and negligible motion.
function stitched_shell(b, Y, faces; local_contact=false)
    c = b.connection
    c.joined > 0 && iszero(c.refused) || return nothing
    m = b.mesh
    length(m.facets)==length(faces) && all(x -> x[2]>0,m.neighbors) || return nothing
    allunique(c.facet) || return nothing
    # Indexed patches can meet at a physical gap. Accept only differences
    # on the scale of double-precision arithmetic there. For a soup of
    # completely independent triangles allow one rounding radius.
    radii = length(Y)==3length(faces) ? max(128eps(),b.resolution) : 128eps()
    all(p -> p[1] != p[2],m.edges) || return nothing
    welded = [map(i -> c.vertex[i],t) for t in faces]
    for t in faces
        # A second use of a complete correspondence is to test how
        # far a contact extends into the panels beside an opening.
        # Limit motion at each corner by the smallest altitude of
        # that triangle. This test does not certify the opening.
        limit = radii
        if local_contact
            a,b0,d = map(i -> Y[i],t)
            h = norm(cross(b0-a,d-a))/max(norm(b0-a),norm(d-a),norm(d-b0))
            limit = sqrt(eps()) * h
        end
        for k in 1:3
            i,j = t[k],t[next_side(k)]
            displacement = norm(Y[i]-m.points[c.vertex[i]])
            displacement <= min(limit,norm(Y[i]-Y[j])/128) || return nothing
        end
    end
    return welded
end

# Do not decide that just one of two close border sides is a physical
# crease because the other happens to have a stitched endpoint. Allow
# each border a CAD tolerance of one part per million of the group size.
# The test can withhold a mark but cannot join points or change rays.
function uncertain_borders!(reason,incidence,Y,faces,index,tolerance)
    sides = Tuple{Int,Int,Int}[]
    for t in faces, k in 1:3
        a,b = t[k],t[next_side(k)]
        i = index(a,b)
        incidence[i] == 1 && push!(sides,(a,b,i))
    end
    length(sides) > 1 || return
    # Length is at most sqrt(3) times box span. Padding each box by
    # 1/64 of the span covers the endpoint test in any orientation.
    box_pairs(Y,[(a,b,b) for (a,b,_) in sides],1/64) do i,j
        a,b,h = sides[i]
        c,d,k = sides[j]
        u,v,x,y = Y[a],Y[b],Y[c],Y[d]
        r = min(tolerance,norm(u-v)/128,norm(x-y)/128)
        if (norm(u-x) <= r && norm(v-y) <= r) || (norm(u-y) <= r && norm(v-x) <= r)
            reason[h] = reason[k] = :joint
        end
    end
    return
end

# On a patch with one fan, at most two boundary sides end at a
# vertex. Separately sampled patches can agree on one vertex yet
# disagree on both neighboring endpoints. A rounded coincidence
# must not settle the physical marks touching such a junction.
function border_junctions!(reason,incidence,faces,index,n)
    degree = zeros(Int,n)
    for t in faces, k in 1:3
        a,b = t[k],t[next_side(k)]
        incidence[index(a,b)] == 1 || continue
        degree[a] += 1
        degree[b] += 1
    end
    any(>(2),degree) || return
    for t in faces, k in 1:3
        a,b = t[k],t[next_side(k)]
        if degree[a]>2 || degree[b]>2
            reason[index(a,b)] = :joint
        end
    end
end

# A hanging-vertex split can turn two distinct input borders into one
# interior edge. Its fitted turn is evidence for a ray, not for the
# existence of a joint in the drawing. Preserve both source indices.
function uncertain_splits!(reason,incidence,base,faces,index)
    c = base.connection
    any(s -> 0 in s,c.side) || return
    m = base.mesh
    function owner(f,e)
        s = c.side[f][side_of(m,f,e)]
        iszero(s) && return 0
        t = faces[c.facet[f]]
        return index(t[s],t[next_side(s)])
    end
    for (e,(f,g)) in enumerate(m.neighbors)
        g>0 || continue
        i,j = owner(f,e),owner(g,e)
        i==j && continue
        for k in (i,j)
            k>0 && incidence[k]==1 && reason[k]===:none && (reason[k]=:joint)
        end
    end
    return
end

# Joining coincident borders leaves several input vertices for the same
# working point. Use the copy closest to the group center. Choosing the
# first coordinate in sorted order changes the endpoints after a rotation.
# Compare squared distances by their difference, which is small here.
function segment_vertices(original, source, Y, center, vertex)
    all(i -> vertex[i] == i,eachindex(vertex)) && return original
    best = collect(eachindex(vertex))
    exact = nothing
    for i in eachindex(vertex)
        j = vertex[i]
        k = best[j]
        i == k && continue
        delta = dot(Y[i]-Y[k],(Y[i]-center)+(Y[k]-center))
        # A change of origin can round distinct positions to the same
        # local coordinates. Break close comparisons in the original
        # dyadic coordinates. A true tie retains the lexicographically
        # first point, independent of the numbering of the input.
        if abs(delta) <= 512eps()
            if isnothing(exact)
                points = integer_coordinates(source)
                exact = (points,2 * sum(points))
            end
            points, twice = exact
            a,b = points[i],points[k]
            delta = sign(dot(a-b,length(points)*(a+b)-twice))
        end
        if delta < 0 || (iszero(delta) && i < k)
            best[j] = i
        end
    end
    return original[best]
end

# Preserve a resolved partial contact when a junction moves an
# endpoint off its former line. A displacement below a quarter of
# every projected step preserves their order. Also require the new
# path to advance by more than its transverse drift and roundoff.
function junction_path(X,ids,moved)
    any(i -> haskey(moved,i),ids) || return nothing
    k = argmax(abs.(X[last(ids)]-X[first(ids)]))
    path = [get(moved,i,i) for i in ids]
    drift = maximum(i -> maximum(abs,X[path[i]]-X[ids[i]]),eachindex(ids))
    step = minimum(i -> abs(X[ids[i]][k]-X[ids[i-1]][k]),2:length(ids))
    return 4drift < step && ordered_ray(X,path,k) ? path : nothing
end

# Match positions along complete copies of the same junction by
# affine parameter. Projection alone cannot exclude a narrow gap.
function interior_pairs(X,lines,moved)
    ends = (0,0)
    table = Dict{Rational{BigInt},Int}()
    pairs = Tuple{Int,Int}[]
    for line in lines
        i,j = first(line),last(line)
        u,v = get(moved,i,i),get(moved,j,j)
        u==v && return nothing
        a,b = minmax(u,v)
        ends==(0,0) || ends==(a,b) || return nothing
        ends = (a,b)
        A,B = u<v ? (i,j) : (j,i)
        for l in 2:length(line)-1
            w = line[l]
            p,q,z = integer_frame(X[A],X[B],X[w])
            k = argmax(abs.(q-p))
            t = (z[k]-p[k])//(q[k]-p[k])
            y = get!(table,t,w)
            get(moved,w,w)==get(moved,y,y) || push!(pairs,(y,w))
        end
    end
    return pairs
end

# Compare movement with a quarter of the smallest altitude of
# each affected face. Use integers so the guard works at any scale.
function safe_stations(X,m,panel,ray,next,failed=Int[])
    for face in m.facets
        any(i -> ray[i]!=next[i],face) || continue
        a,b,c = face
        p,q,r,u,v,w = integer_frame(X[panel[a]],X[panel[b]],X[panel[c]],
                                     X[next[a]],X[next[b]],X[next[c]])
        step = max(dot(p-u,p-u),dot(q-v,q-v),dot(r-w,r-w))
        longest = max(dot(p-q,p-q),dot(p-r,p-r),dot(q-r,q-r))
        area = cross(q-p,r-p)
        16step*longest < dot(area,area) && continue
        for i in face
            ray[i] == next[i] || push!(failed,i)
        end
    end
    return isempty(failed)
end

function station_candidate(X,m,panel,ray,moved,tracks,frame)
    original,source,Y,center,roots = frame
    affected = Int[]
    partners = Tuple{Int,Int}[]
    for (e,lines) in tracks
        length(lines)>1 && m.neighbors[e][2]==JUNCTION || continue
        both = interior_pairs(X,lines,moved)
        (isnothing(both) || isempty(both)) && continue
        push!(affected,e)
        append!(partners,both)
    end
    isempty(partners) && return nothing
    parent = copy(roots)
    index = Dict(v=>j for (j,v) in enumerate(original))
    for (a,b) in partners
        unite!(parent,index[a],index[b])
    end
    for j in eachindex(parent)
        parent[j] = find_root(parent,j)
    end
    next = segment_vertices(original,source,Y,center,parent)[parent]
    failed = Int[]
    safe_stations(X,m,panel,ray,next,failed) || length(affected)>1 || return nothing
    return next,affected,parent,index,failed
end

# Search boxes can contain unrelated junctions. Couple only proposals
# that share a track or move corners of the same triangle. Thus a failed
# spacing or altitude check rolls back every dependent move together.
function retain_stations!(ray,next,m,tracks,parent,index,failed)
    for lines in values(tracks)
        a = index[first(first(lines))]
        for line in lines, v in line
            unite!(parent,a,index[v])
        end
    end
    for face in m.facets
        a = 0
        for v in face
            ray[v] == next[v] && continue
            iszero(a) || unite!(parent,a,v)
            a = v
        end
    end
    blocked = Set(find_root(parent,i) for i in failed)
    for i in eachindex(ray)
        find_root(parent,i) in blocked || (ray[i] = next[i])
    end
end

# An assembled edge may have several complete copies. Before their
# endpoints move, each copy has its own exact overlaps. A station from
# any one of these copies also divides all arms on the common path.
function junction_paths(X,b,panel,ray,frame)
    moved = Dict(panel[i]=>ray[i] for i in eachindex(ray) if ray[i]!=panel[i])
    m = b.mesh
    arms = Tuple{Int,NTuple{2,Int}}[]
    for (f,t) in enumerate(m.facets), k in 1:3
        iszero(b.connection.side[f][k]) && continue
        side = minmax(panel[t[k]],panel[t[next_side(k)]])
        push!(arms,(m.facet_edges[f][k],side))
    end
    unique!(arms)
    cuts = facet_cuts(X,last.(arms))
    tracks = Dict{Int,Vector{Vector{Int}}}()
    for (i,line) in cuts
        push!(get!(Vector{Vector{Int}},tracks,first(arms[i])),line)
    end
    trial = station_candidate(X,m,panel,ray,moved,tracks,frame)
    if !isnothing(trial)
        next,affected,parent,index,failed = trial
        proposed = Dict(panel[i]=>next[i] for i in eachindex(next) if next[i]!=panel[i])
        alt = Dict(e=>copy(lines) for (e,lines) in tracks)
        routes = assemble_paths(X,m,proposed,alt,arms,cuts)
        for e in affected
            !isnothing(routes) && haskey(routes,e) && continue
            push!(failed,index[first(first(tracks[e]))])
        end
        if isempty(failed)
            copyto!(ray,next)
            return routes
        elseif length(affected)>1
            retain_stations!(ray,next,m,alt,parent,index,failed)
            moved = Dict(panel[i]=>ray[i] for i in eachindex(ray) if ray[i]!=panel[i])
        end
    end
    return assemble_paths(X,m,moved,tracks,arms,cuts)
end

function assemble_paths(X,m,moved,tracks,arms,cuts)
    paths = Dict{Int,Vector{Int}}()
    for (e,lines) in tracks
        length(lines)==1 || continue
        path = junction_path(X,only(lines),moved)
        isnothing(path) || (paths[e] = path)
    end
    isempty(cuts) || shared_paths!(paths,tracks,X,moved,arms,cuts,length(m.edges))
    return isempty(paths) ? nothing : paths
end

# Transfer new cuts to a shorter overlapping side only through a
# common, exact open interval before the move. An undivided child can
# be precisely one such interval. No near miss or crossing qualifies.
function shared_paths!(paths,tracks,X,moved,arms,cuts,n)
    move(v) = get(moved,v,v)
    owners = Dict{NTuple{2,Int},Vector{Int}}()
    for (e,lines) in tracks, line in lines, i in 2:length(line)
        push!(get!(Vector{Int},owners,minmax(line[i-1],line[i])),e)
    end
    for (i,(e,side)) in enumerate(arms)
        !haskey(cuts,i) && haskey(owners,side) || continue
        push!(get!(Vector{Vector{Int}},tracks,e),collect(side))
        push!(owners[side],e)
    end
    # A short undivided arm can carry cuts from another copy of its
    # own span. Resolve all candidate positions before checking any
    # path, or conflicting cuts could make the first visited edge win.
    pending = Set(e for (e,lines) in tracks if length(lines)>1)
    isempty(pending) && return
    knots = Dict(e=>Set(move(v) for line in lines for v in line) for (e,lines) in tracks)
    function ends(e)
        line = first(tracks[e])
        return move(first(line)),move(last(line))
    end
    function axis(e)
        a,b = ends(e)
        return argmax(abs.(X[b]-X[a]))
    end
    changed = copy(pending)
    component = collect(1:n)
    while !isempty(pending)
        e = pop!(pending)
        k = axis(e)
        path = sort!(collect(knots[e]);by=v -> X[v][k])
        rank = Dict(v=>i for (i,v) in enumerate(path))
        for line in tracks[e], j in 2:length(line)
            u,v = line[j-1],line[j]
            l,r = minmax(rank[move(u)],rank[move(v)])
            r > l+1 || continue
            for other in owners[minmax(u,v)]
                other == e && continue
                # An open interval excludes either endpoint, including
                # any coincident projected stations in the sorted list.
                for i in l+1:r-1
                    x = path[i]
                    X[path[l]][k] < X[x][k] < X[path[r]][k] || continue
                    unite!(component,e,other)
                    push!(changed,other)
                    x in knots[other] && continue
                    push!(knots[other],x)
                    push!(pending,other)
                end
            end
        end
    end
    # Require every participating subspan to resolve its own axis.
    # One failed ordering vetoes all routes that depend on it.
    failed = Set{Int}()
    for e in changed
        lines = tracks[e]
        a,b = ends(e)
        k = axis(e)
        path = sort!(collect(knots[e]);by=v -> X[v][k])
        drift = maximum(maximum(abs,X[move(v)]-X[v]) for line in lines for v in line)
        step = minimum(abs(X[line[j]][k]-X[line[j-1]][k]) for line in lines for j in 2:length(line))
        if minmax(first(path),last(path)) == minmax(a,b) && ordered_ray(X,path,k) &&
           4drift < step && all(j -> X[path[j]][k]-X[path[j-1]][k] > 4drift,2:length(path))
            paths[e] = path
        else
            push!(failed,find_root(component,e))
        end
    end
    for e in changed
        find_root(component,e) in failed && delete!(paths,e)
    end
end

# A discarded triangle remains in the input map and can make a side
# degenerate there. It supplies no arm of a joint. Recount just the
# affected sides for physical choices on intersected or touching sheets.
function supporting_kinds(X, F, panels, valid)
    all(valid) && return panels.kind,panels.turn
    opposite = Dict{Int,Int}()
    for j in eachindex(valid)
        valid[j] && continue
        for e in panels.sides[j]
            iszero(e) || (opposite[e] = 0)
        end
    end
    isempty(opposite) && return panels.kind,panels.turn
    kind,turn = copy(panels.kind),copy(panels.turn)
    for j in eachindex(valid)
        valid[j] || continue
        for k in 1:3
            e = panels.sides[j][k]
            a = get(opposite,e,-1)
            a < 0 && continue
            b = F[j][next_side(next_side(k))]
            if iszero(a)
                opposite[e] = b
                kind[e] = :boundary
            elseif kind[e] === :boundary
                u,v = panels.edges[e]
                kind[e],turn[e] = panel_hinge(X[u],X[v],X[a],X[b])
            else
                kind[e] = :junction
            end
        end
    end
    return kind,turn
end

# For a component with no resolved face, the wall fitter has no support.
# Retain the measured sides if every triangle has exact area and all
# incidences are regular. A sliver attached to a working component, an
# overlapping patch or a degenerate input cannot introduce new rays.
function thin_components(p, valid, settings)
    result = Tuple{Int,Bool}[]
    all(valid) && return result
    parent = collect(eachindex(p.vertex))
    for (i,j) in p.edges
        unite!(parent,i,j)
    end
    allowed = trues(length(parent))
    for f in findall(valid)
        i = first(p.edges[first(p.sides[f])])
        allowed[find_root(parent,i)] = false
    end
    for (e,(i,_)) in enumerate(p.edges)
        if p.kind[e] ∉ (:crease,:seam,:boundary)
            allowed[find_root(parent,i)] = false
        end
    end
    for (e,(i,_)) in enumerate(p.edges)
        allowed[find_root(parent,i)] || continue
        ray = p.kind[e] === :boundary ||
              (p.kind[e] === :crease && p.turn[e] >= settings.steepest_turn)
        push!(result,(e,ray))
    end
    return result
end

# Coincident copies supply the same three sides after welding. They
# must not close a component, hide an open border or add a crossing
# arm. Keep the full incidence map for reporting and for the separate
# test of a shared internal wall between two solids.
function distinct_panels!(valid,panels)
    seen = Dict{Triangle,Int}()
    copies = Tuple{Int,Int}[]
    for i in eachindex(valid)
        valid[i] || continue
        sides = panels.sides[i]
        # A repeated triangle forces overlap or multiple incidence
        # at every side, unless a degenerate neighbor masks it.
        all(e -> panels.kind[e] in (:overlap,:junction,:degenerate),sides) || continue
        key = Tuple(sort(SVector(sides)))
        first = get!(seen,key,i)
        if i != first
            valid[i] = false
            push!(copies,(i,first))
        end
    end
    return copies
end

# A small panel resolved on its own can disappear at the scale of a
# neighboring part. Keep the sides that carry information on its own
# scale. At the marginal height cutoff a short end of a sliver can itself
# be below resolution. Use the 128eps threshold in resolved_in_frame
# relative to the longest edge. Every side of a face above the initial
# 256eps height test necessarily qualifies, since the longest edge spans
# at most sqrt(3) times the widest coordinate. Compare squared lengths
# in an exact frame (128eps = 2^-45).
function remember_sides!(lost,X,face,sides)
    p = integer_frame(X[face[1]],X[face[2]],X[face[3]])
    lengths = ntuple(3) do k
        d = p[next_side(k)]-p[k]
        dot(d,d)
    end
    span = maximum(lengths)
    for k in 1:3
        (lengths[k] << 90) > span && push!(lost,sides[k])
    end
end

# A whole-side mark cannot describe both an exposed rim and a seam
# along the same input side. A missing panel is no basis for a ray
# change, but its exact collinear contacts still veto such a mark.
function lost_contacts!(reason,X,edges,lost)
    isempty(lost) && return
    spans = Dict{NTuple{6,BigInt},Vector{NTuple{2,Float64}}}()
    function interval(i)
        a,b = edges[i]
        line = facet_line(X[a],X[b])
        k = findfirst(!iszero,line)
        return line,minmax(X[a][k]+0.,X[b][k]+0.)
    end
    for i in lost
        line,span = interval(i)
        push!(get!(Vector{NTuple{2,Float64}},spans,line),span)
    end
    # Prefix maximum of right endpoints, ordered by left endpoint.
    for ranges in values(spans)
        sort!(ranges)
        for j in 2:length(ranges)
            l,r = ranges[j]
            ranges[j] = (l,max(r,ranges[j-1][2]))
        end
    end
    for i in eachindex(reason)
        reason[i] === :none || continue
        line,(l,r) = interval(i)
        ranges = get(spans,line,nothing)
        isnothing(ranges) && continue
        j = searchsortedfirst(ranges,(r,-Inf))-1
        if j > 0 && ranges[j][2] > l
            reason[i] = :errors
        end
    end
end

# An axis with no variation carries no information about the precision
# of distances. On a planar patch its offset can exceed every length
# by orders of magnitude, even in a file with six significant digits.
function source_precision(source)
    varying = ntuple(k -> any(x -> x[k] != first(source)[k], source), 3)
    coordinates = (ifelse.(varying,x,0.0) for x in source)
    magnitude = largest_coordinate(coordinates)
    return printed_unit(coordinates,magnitude), eps(magnitude)
end

# A component can be exported several times. Each copy contributes
# one triangle on its outside and one at every shared wall. At three
# distinct incident faces, the multiplicity of a shared face is the
# sum of those of the other two. This also works when the parts have
# different copy counts. Carry the second layer along ordinary sides
# of that patch. Keep original incidence for the public panel map.
function contact_layers(X,F,panels,valid,copies)
    isempty(copies) && return F,panels,valid
    multiplicity = ones(Int,length(F))
    for (i,j) in copies
        multiplicity[j] += 1
        multiplicity[i] = 0
    end
    parent = collect(eachindex(F))
    first = zeros(Int,length(panels.edges))
    other = zeros(Int,length(first))
    third = zeros(Int,length(first))
    for (j,t) in enumerate(panels.sides)
        valid[j] && multiplicity[j]>0 || continue
        for e in t
            if iszero(first[e])
                first[e] = j
            elseif iszero(other[e])
                other[e] = j
            elseif iszero(third[e])
                third[e] = j
            else
                third[e] = -1
            end
        end
    end
    for e in eachindex(first)
        j,k = first[e],other[e]
        k>0 && iszero(third[e]) || continue
        multiplicity[j] == multiplicity[k] || continue
        unite!(parent,j,k)
    end
    wall = falses(length(parent))
    for e in eachindex(third)
        third[e]>0 || continue
        ids = (first[e],other[e],third[e])
        total = sum(i -> multiplicity[i],ids)
        for i in ids
            2*multiplicity[i]==total && (wall[find_root(parent,i)] = true)
        end
    end
    keep = trues(length(F))
    for (i,j) in copies
        valid[j] || continue
        keep[i] = wall[find_root(parent,j)] && multiplicity[j]>1
        multiplicity[j] = 1
    end
    all(keep) && return F,panels,valid
    faces = F[keep]
    contact = panel_incidence(X,faces)
    @assert contact.edges == panels.edges
    return faces,contact,valid[keep]
end

function MeshAnalysis(points, triangles; settings=Settings())
    check_settings(settings)
    X, raw = check_mesh(points,triangles)
    valid_faces = falses(length(raw))
    panels = panel_incidence(X,raw,valid_faces)
    F = [map(v -> panels.vertex[v], t) for t in raw]
    edge = Dict(e=>i for (i,e) in enumerate(panels.edges))
    reason = [k in (:crease,:seam,:boundary) ? :none : :joint for k in panels.kind]
    groups = AnalysisGroup[]
    crossed = falses(length(panels.edges))
    # A zero-area triangle can connect remote bodies by a stray vertex.
    # Keep all its reported sides without letting it set the physical scale.
    # Near the resolution limit use the same ordering and frame as a
    # one-face group. A face already unresolved there cannot set a scale.
    for (i,(a,b,c)) in enumerate(F)
        valid_faces[i] || continue
        resolves_in_isolation(X[a],X[b],X[c]) && continue
        valid_faces[i] = false
        for e in panels.sides[i]
            reason[e] === :joint || (reason[e] = :errors)
        end
    end
    copies = distinct_panels!(valid_faces,panels)
    active = findall(valid_faces)
    # A collapsed neighbor can hide one of two nearly coincident
    # borders in the input map. Count only panels that remain in use.
    incidence = zeros(Int,length(panels.edges))
    for i in active, e in panels.sides[i]
        incidence[e] += 1
    end
    lost = Int[]
    pending = [active[group] for group in face_groups(X,view(F,active))]
    while !isempty(pending)
        indices = pop!(pending)
        # Reproducible traversal independent of face order, winding and
        # the numbering of identical copies in an STL file.
        original = unique!(collect(v for i in indices for v in F[i]))
        sort!(original; by=v -> Tuple(X[v] .+ 0.0))
        number = Dict(v=>i for (i,v) in enumerate(original))
        Y, power = local_frame(X[original])
        faces = Triangle[]
        for i in indices
            t = Tuple(sort(SVector(map(v -> number[v],F[i]))))
            if !resolved_in_frame(Y[t[1]],Y[t[2]],Y[t[3]])
                remember_sides!(lost,X,F[i],panels.sides[i])
                valid_faces[i] = false
                for e in panels.sides[i]
                    incidence[e] -= 1
                    reason[e] === :joint || (reason[e] = :errors)
                end
                continue
            end
            push!(faces, t)
        end
        isempty(faces) && continue
        if length(faces) < length(indices)
            # A discarded face may be the sole bridge between components
            # or contain the coordinate origin. Rebuild the smaller groups
            # before comparing welded positions in their own local frames.
            filter!(i -> valid_faces[i], indices)
            for group in face_groups(Y,faces)
                push!(pending, indices[group])
            end
            continue
        end
        sort!(faces)
        index(a,b) = get(edge, minmax(original[a],original[b]), 0)
        # A translation or a change of units erases decimal grid
        # information. Infer the unit of the last printed digit on
        # the actual inputs and carry its length into this frame.
        source = view(X,original)
        # Subtracting even an exactly stored origin from single-precision
        # coordinates can give a difference with more than 24 bits. Keep
        # the input radius, bounded in local units for remote assemblies.
        unit,ulp = source_precision(source)
        supplied = sqrt(3)*ldexp(unit,power)
        # Stability of decisions on meshes exported in single precision
        # and subsequently transformed at higher precision.
        center = sum(Y)/length(Y)
        span = maximum(p -> norm(p-center),Y)
        supplied = max(supplied,2sqrt(3)*eps(Float32)*span)
        aperture = Dict{Tuple{Int,Int},Float64}()
        ray_junctions = NTuple{2,Int}[]
        profile = ProfileEvidence(collect_evidence(Y,faces,settings;supplied,source,aperture,ray_junctions))
        b = profile.base
        shell = stitched_shell(b,Y,faces)
        # Reuse the exact incidence test. Only at a junction or a side
        # with discarded neighbors do we need to check individual pairs.
        function same_side(a,b,c,d)
            i = index(a,b)
            kind,turn = panels.kind[i],panels.turn[i]
            if kind in (:junction,:degenerate)
                kind,turn = panel_hinge(source[a],source[b],source[c],source[d])
            end
            return kind === :overlap || turn >= pi-ARM_ROUNDOFF
        end
        if isnothing(shell)
            # Keep both checks on the complete wall and on the original
            # triangles away from each corresponding corner or border.
            matched = stitched_shell(b,Y,faces; local_contact=true)
            contact = contact_faces(Y,faces,128eps(),same_side; matched, source)
            if !isnothing(matched)
                contact .|= contact_faces(b.mesh.points,matched,128eps())
                border_junctions!(reason,incidence,faces,index,length(Y))
            end
        else
            contact = contact_faces(b.mesh.points,shell,128eps())
        end
        if isnothing(shell)
            # Retain the actual openings. A near match can be either a gap
            # or separate exports of the same wall border.
            uncertain_borders!(reason,incidence,Y,faces,index,max(b.resolution,2e-6*b.size))
            uncertain_splits!(reason,incidence,b,faces,index)
        end
        if isnothing(shell) && any(contact)
            open = open_panels(b,length(faces))
            if any(open)
                bad = crossed_vertices(source,faces,contact)
                for j in findall(open), k in 1:3
                    u,v = faces[j][k],faces[j][next_side(k)]
                    crossed[index(u,v)] |= bad[u] || bad[v]
                end
            end
        end
        for i in eachindex(faces)
            t = faces[i]
            contact[i] || continue
            for k in 1:3
                reason[index(t[k],t[next_side(k)])] = :joint
            end
        end
        # Preserve every input side even when stitching created a many-to-one
        # correspondence. Conflicting incidences must not inherit a mark.
        mapping = Tuple{Int,Int}[]
        for (j,t) in enumerate(faces), k in 1:3
            a,c = t[k],t[next_side(k)]
            i = index(a,c)
            e = b.sides_of_input[j][k]
            if iszero(e)
                reason[i] = :errors
                continue
            end
            if isnothing(shell) && (minmax(b.edges[e]...) != minmax(a,c) || Y[a] != b.mesh.points[a] || Y[c] != b.mesh.points[c])
                reason[i] = :joint
            end
            push!(mapping,(i,e))
        end
        unique!(mapping)
        panel_vertex = segment_vertices(original,source,Y,center,b.connection.vertex)
        ray_vertex = panel_vertex
        paths = nothing
        if !isempty(ray_junctions)
            # Preserve the representatives used for panel decisions.
            # Only the ray endpoints need all arms of a junction to
            # agree, including their incident edges and partial borders.
            roots = copy(b.connection.vertex)
            for (i,j) in ray_junctions
                unite!(roots,i,j)
            end
            for i in eachindex(roots)
                roots[i] = find_root(roots,i)
            end
            ray_vertex = segment_vertices(original,source,Y,center,roots)[roots]
            frame = (original,source,Y,center,roots)
            paths = junction_paths(X,b,panel_vertex,ray_vertex,frame)
        end
        group = AnalysisGroup(profile,power,mapping,original,ldexp(ulp,power),
                              ray_vertex,source,faces,panel_vertex,paths)
        for ((u,v),distance) in aperture
            i = index(u,v)
            reason[i] = :joint
            push!(group.reaches,(i,distance))
        end
        push!(groups,group)
    end
    support,turn = supporting_kinds(X,F,panels,valid_faces)
    # A copy has the same altitude as its surviving representative,
    # including after a group has been resolved in its local frame.
    for (i,representative) in copies
        valid_faces[i] = valid_faces[representative]
    end
    layers, joints, usable = contact_layers(X,F,panels,valid_faces,copies)
    flat = flat_contacts(X,layers,joints,usable,support)
    exposed = Int[]
    enclosed = enclosed_joints(X,layers,joints,reason,flat,exposed,crossed)
    # The exact support stays available. On intersected fans roundoff
    # can turn two coplanar arms into a tiny fold, or an overlap into
    # an almost complete reversal. Keep these cases undecided.
    crossing_rays = falses(length(support))
    for k in eachindex(support)
        crossed[k] || continue
        crossing_rays[k] = support[k] in (:boundary,:junction) ||
            (support[k] === :crease && ARM_ROUNDOFF < turn[k] < pi-ARM_ROUNDOFF)
    end
    # A repeated small face can be removed before its representative
    # disappears in the assembly frame. Recover the local incidence
    # of the distinct panels for the fallback and partial borders.
    # Only later copies are removed, so each side retains its index.
    local_panels, local_faces, local_valid = panels, F, valid_faces
    if any(c -> !valid_faces[last(c)], copies)
        keep = trues(length(F))
        for (i,_) in copies
            keep[i] = false
        end
        local_faces = F[keep]
        local_valid = valid_faces[keep]
        local_panels = panel_incidence(X,local_faces)
        @assert local_panels.edges == panels.edges
    end
    panel_only = thin_components(local_panels,local_valid,settings)
    for (e,_) in panel_only
        push!(lost,e)
    end
    lost_contacts!(reason,X,panels.edges,unique!(lost))
    rims = partial_borders(X,local_faces,local_panels,local_valid,support,reason,lost)
    if !isempty(rims)
        # A discarded panel can limit an adjacent rim without having
        # support for rays of its own. Keep exactly the source indices
        # available to the explicit mask on this mesh.
        backed = falses(length(support))
        for group in groups, (i,_) in group.mapping
            backed[i] = true
        end
        for (i,_) in panel_only
            backed[i] = true
        end
        filter!(p -> backed[first(p)],rims)
        align_rims!(rims,groups)
    end
    return MeshAnalysis(panels,reason,groups,flat,enclosed,exposed,crossed,crossing_rays,support,X,panel_only,rims)
end

"""
    analyze_edges(points, triangles, wavelength; settings=Settings()) -> EdgeAnalysis
    decide(analysis::MeshAnalysis, wavelength) -> EdgeAnalysis

Return the exact local panel classification `kind`, the inferred wall
`decision` (:crease, :seam or :undecided), the reason for abstention and
a Boolean `ray` guess on every nonzero geometric side. The physical
decision and the ray guess are model estimates. For a partial join
the ray flag is true if at least one piece of the side is selected.
Use `ray_segments(analysis, wavelength)` for the selected intervals. See [`facet_edges`](@ref)
for the incidence conventions and the original vertex and side maps.
"""
function analyze_edges(points, triangles, wavelength::Real; settings=Settings())
    w = check_wavelength(wavelength)
    return decide(MeshAnalysis(points,triangles;settings),w)
end

function decide(analysis::MeshAnalysis, wavelength::Real)
    s = assembly_estimates(analysis,wavelength)
    for (i,pieces) in analysis.rims
        s.ray[i] = !isempty(pieces.exposed) || (!isempty(pieces.folds) && s.ray[i])
    end
    return s
end

# On the original mesh the link around either end of a proposed
# connection must be one cycle. Work with input sides so copies of
# a vertex or a junction split during fitting cannot hide another fan.
function closed_ridge_fan(analysis, members, v)
    p = analysis.panels
    ring = Dict{Int,Vector{Int}}()
    for (j,edge) in enumerate(p.edges)
        v in edge || continue
        j in members && p.kind[j] in (:crease,:seam) &&
            analysis.support[j] in (:crease,:seam) && analysis.reason[j]===:none &&
            !analysis.crossed[j] && !haskey(analysis.rims,j) || return false
        ring[j] = Int[]
    end
    length(ring)>=3 || return false
    for tri in p.sides
        a = b = 0
        for j in tri
            haskey(ring,j) || continue
            iszero(b) || return false
            a,b = j,a
        end
        iszero(a) && continue
        (iszero(b) || a==b || 0 in tri) && return false
        push!(ring[a],b)
        push!(ring[b],a)
    end
    all(pair -> length(pair)==2 && pair[1]!=pair[2],values(ring)) || return false
    start = first(keys(ring))
    last,here = 0,start
    for i in 1:length(ring)
        a,b = ring[here]
        last,here = here,(a==last ? b : a)
        here==start && return i==length(ring)
    end
    return false
end

# Two different fits can support rays on opposite sides of a gap.
# Revisit the missing side after applying the wavelength tests.
function complete_ridges!(s, group, wave, analysis)
    isnothing(group.ray_paths) || return
    count(x -> x==1 || x==2, group.exterior) >= 2 || return
    E = group.profile.base
    m = E.mesh
    weak = 16*E.settings.tolerance*wave/(pi*E.size)
    # Require a one-to-one map. Never connect a subdivided side, a
    # contact between sheets or a cut reconstructed from an overlap.
    n = length(m.edges)
    n == length(E.parts) == length(s.edges) == length(group.mapping) || return
    input = zeros(Int,n)
    seen = falses(n)
    ends = zeros(Int,length(m.points))
    for (i,e) in E.parts
        (seen[i] || input[e]!=0) && return
        input[e] = i
        seen[i] = true
        s.ray[i] || continue
        for v in m.edges[e]
            ends[v] = iszero(ends[v]) ? e : -1
        end
    end
    function regular(e)
        return abs(E.excess[e])>weak && is_inner(m,e) && !E.flat[e] && !group.joint[e] &&
            !group.alternative[e] && !s.ruling[input[e]] &&
            !isfinite(group.sections[e]) && !(e in group.staggered) &&
            !group.generators[e] && !group.varying[e]
    end
    limit = cos(E.settings.steepest_turn/3)
    direction(e,v) = normalize(m.points[sum(m.edges[e])-v]-m.points[v])
    function follows(e,f,v,t)
        group.exterior[f] in (1,2) && E.creases[f] && regular(f) || return false
        abs(E.excess[e]-E.excess[f])<=t/4 || return false
        return dot(direction(e,v),direction(f,v)) < -limit
    end
    proposals = Int[]
    used = zeros(Int,length(ends))
    for (i,e) in E.parts
        (s.ray[i] || s.decision[i]!==:undecided || !(s.reason[i] in (:weak,:hidden,:facets))) && continue
        group.fit[e]===:unresolved && iszero(group.exterior[e]) || continue
        a,b = m.edges[e]
        f,g = ends[a],ends[b]
        f>0 && g>0 && f!=g && regular(e) || continue
        t = abs(E.excess[e])
        t>max(SIMILAR*E.errors[e],E.settings.certain*E.roundoff[e]) || continue
        0<E.excess[e]*m.turns[e] && abs(m.turns[e])<E.settings.steepest_turn/2 || continue
        follows(e,f,a,t) && follows(e,g,b,t) || continue
        # Hold both endpoints out of the two local fits. The implicit
        # chart must locate a jump of the expected size, and the
        # explicit chart must locate it on this particular side.
        h = outer_chart(E,e)
        h>0 && abs(h-t)<=t/4 && slope_contrast(E,e)>=0 || continue
        all(j -> ridge_check(E,j)===:aligned,(e,f,g)) || continue
        push!(proposals,e)
        used[a]+=1
        used[b]+=1
    end
    isempty(proposals) && return
    source = zeros(Int,n)
    members = BitSet()
    for (j,i) in group.mapping
        (iszero(source[i]) && !(j in members)) || return
        source[i] = j
        push!(members,j)
    end
    # Reject competing bridges. A new guess cannot support another.
    for e in proposals
        all(v -> used[v]==1,m.edges[e]) || continue
        i = input[e]
        edge = analysis.panels.edges[source[i]]
        all(v -> closed_ridge_fan(analysis,members,v),edge) || continue
        s.ray[i] = true
    end
    return nothing
end

function assembly_estimates(analysis, wavelength)
    w = check_wavelength(wavelength)
    p = analysis.panels
    n = length(p.edges)
    decision = fill(:undecided,n)
    reason = copy(analysis.reason)
    # Retain the panel geometry of wholly unresolved components.
    ray = falses(n)
    for (i,choice) in analysis.panel_only
        ray[i] = choice
    end
    for group in analysis.groups
        wave = clamp(ldexp(w,group.power),0x1p-970,0x1p970)
        s = wall_choices(group,wave,analysis.points)
        complete_ridges!(s,group,wave,analysis)
        SheetModels.adjust!(s,group,analysis,working_wave(group.profile.base,wave))
        for (i,e) in group.mapping
            ray[i] = s.ray[e]
            if reason[i] === :joint
                # An intersected fan has no reliable exterior ordering.
                # Use the observed panel folds and exposed sides as
                # guesses at these joints. No physical mark is implied.
                if analysis.crossed[i]
                    ray[i] = analysis.crossing_rays[i]
                end
            end
            reason[i] === :none || continue
            decision[i] = s.decision[e]
            reason[i] = s.reason[e]
        end
        # Two surfaces may each move by the wavelength allowance.
        # Restore only a withheld whole-side guess on a regular border.
        tolerance = 2*(wave*group.profile.base.settings.tolerance)
        for (i,d) in group.reaches
            d > tolerance && analysis.support[i] === :boundary &&
                decision[i] === :undecided && !haskey(analysis.rims,i) && (ray[i] = true)
        end
    end
    ray[analysis.open_joints] .= true
    ray[analysis.flat_joints] .= false
    ray[analysis.enclosed_joints] .= false
    return EdgeAnalysis(copy(p.edges),copy(p.kind),copy(p.turn),decision,ray,reason,copy(p.sides),copy(p.vertex))
end

"""
    ray_segments(analysis::MeshAnalysis, wavelength) -> (edges, sources)
    ray_segments(analysis::MeshAnalysis, mask::AbstractVector{Bool}) -> (edges, sources)

Collect the selected segments of the stitched mesh once each. Use this
after [`MeshAnalysis`](@ref) when a long side can face several short
sides, or when separate patches supply copies of the same side.

`edges[k]` is a pair of original vertex numbers, using one representative
for each group of joined vertices. `sources[k]` lists the selected input
edge numbers that contribute to this segment. These index the arrays in
`decide(analysis, wavelength)`. On regular partial joins between exactly
collinear borders, the automatic form retains free pieces, omits flat
seams and uses the ray estimates on folds. The explicit mask selects
whole sides. It can add back a seam even when given the flags from
`decide`. Unsupported sides of discarded faces have no segment.
Exactly collinear overlapping segments are split at their endpoints in
the representative input coordinates. When selected paths share both
ends, a roundoff allowance also admits slight differences between their
subdivisions. The split adds no points at crossings.

Pass a Boolean mask in the order of `analysis.panels.edges` to choose
rays from design information. For example, edit a copy of `s.ray` from
`s = decide(analysis, wavelength)`. This form checks that every selected
side contributes to the resulting segments. The mask keeps the
inferred joins. For the literal free edges of an open slit, use
[`facet_segments`](@ref) on the input panels. This form of
`ray_segments` throws an `ArgumentError`
if a selected side has no support on the stitched mesh. Selecting any
parent of an overlapping piece retains that piece. Neither form changes
the analysis or the physical labels.
"""
function ray_segments(analysis::MeshAnalysis, wavelength::Real)
    mask = assembly_estimates(analysis,wavelength).ray
    return selected_segments(analysis,mask;automatic=true)
end

function ray_segments(analysis::MeshAnalysis, mask::AbstractVector{Bool})
    standard_subnormals()
    axes(mask) == axes(analysis.panels.edges) ||
        throw(DimensionMismatch("the ray mask must index the geometric sides of this mesh"))
    segments = selected_segments(analysis, mask)
    present = falses(length(mask))
    for parents in segments.sources, i in parents
        present[i] = true
    end
    for i in eachindex(mask)
        mask[i] && !present[i] &&
            throw(ArgumentError("selected side $i has no segment on the stitched mesh"))
    end
    return segments
end

function selected_segments(analysis, mask; automatic=false)
    entries = Dict{NTuple{2,Int},Vector{Int}}()
    if automatic
        for (i,pieces) in analysis.rims
            for edge in pieces.exposed
                push!(get!(Vector{Int},entries,edge),i)
            end
            if mask[i]
                for edge in pieces.folds
                    push!(get!(Vector{Int},entries,edge),i)
                end
            end
            mask[i] = false
        end
    end
    for group in analysis.groups
        b = group.profile.base
        chosen = Dict{Int,Vector{Int}}()
        for (i,j) in group.mapping
            mask[i] && push!(get!(Vector{Int},chosen,j),i)
        end
        for (j,e) in b.parts
            haskey(chosen,j) || continue
            path = isnothing(group.ray_paths) ? nothing : get(group.ray_paths,e,nothing)
            if isnothing(path)
                a,c = b.mesh.edges[e]
                key = minmax(group.ray_vertex[a],group.ray_vertex[c])
                append!(get!(Vector{Int},entries,key),chosen[j])
            else
                for k in 2:length(path)
                    key = minmax(path[k-1],path[k])
                    append!(get!(Vector{Int},entries,key),chosen[j])
                end
            end
        end
    end
    entries = split_ray_overlaps(entries,analysis.points)
    if !isempty(analysis.panel_only)
        # An approximate join could turn a thin triangle into a line.
        for (i,_) in analysis.panel_only
            mask[i] && push!(get!(Vector{Int},entries,analysis.panels.edges[i]),i)
        end
        entries = split_ray_overlaps(entries,analysis.points;exact=true)
    end
    edges = sort!(collect(keys(entries)))
    sources = [sort!(unique!(entries[e])) for e in edges]
    return (; edges,sources)
end

# Stitching pairs sides of facets. At a fin or a multi-sheet junction a
# side can already have a partner, leaving part of another selected side
# on top of it. Partition just the selected segments, using their actual
# representative positions. Neither a near miss nor a crossing suffices.
function split_ray_overlaps(entries, X; exact=false)
    length(entries) < 2 && return entries
    sides = [(a,b,b) for (a,b) in keys(entries)]
    cuts = Dict{NTuple{2,Int},Vector{Int}}()
    parent = collect(eachindex(sides))
    function cut(a,b,c,d,k,lo,hi)
        for v in (c,d)
            lo < X[v][k] < hi && push!(get!(Vector{Int},cuts,(a,b)),v)
        end
    end
    box_pairs(X,sides,0.0) do i,j
        a,b,_ = sides[i]
        c,d,_ = sides[j]
        if !exact && (a == c || b == c)
            ray_line(X[a],X[b],X[d]) && unite!(parent,i,j)
        elseif !exact && (a == d || b == d)
            ray_line(X[a],X[b],X[c]) && unite!(parent,i,j)
        end
        # Compare endpoints without subtracting large translations.
        k = findfirst(h -> X[a][h] != X[b][h], 1:3)
        isnothing(k) && return
        l,r = minmax(X[a][k],X[b][k])
        u,v = minmax(X[c][k],X[d][k])
        max(l,u) < min(r,v) || return
        has_span(X[a],X[b],X[c]) && return
        has_span(X[a],X[b],X[d]) && return
        cut(a,b,c,d,k,l,r)
        cut(c,d,a,b,k,u,v)
    end
    rounded = !exact && anchored_cuts!(cuts,X,sides,parent)
    isempty(cuts) && return entries
    # Collect all cuts before combining sources. A new piece can itself
    # have been one of the original, still undivided, segments.
    pieces = empty(entries)
    for (edge,sources) in entries
        interior = get(cuts,edge,nothing)
        if isnothing(interior)
            append!(get!(Vector{Int},pieces,edge),sources)
        else
            a,b = edge
            k = argmax(abs.(X[b]-X[a]))
            sort!(unique!(interior); by=i -> X[i][k], rev=X[b][k] < X[a][k])
            for v in interior
                append!(get!(Vector{Int},pieces,minmax(a,v)),sources)
                a = v
            end
            append!(get!(Vector{Int},pieces,minmax(a,b)),sources)
        end
    end
    # A rounded split can put a new interval on top of another
    # selected segment. Partition these overlaps exactly, once.
    return rounded ? split_ray_overlaps(pieces,X; exact=true) : pieces
end

# Separate transformations of a side and its subdivisions can leave
# the intermediate vertices slightly off the original line. Estimate
# roundoff per coordinate, including the uncertainty in the projection
# parameter. A distant constant coordinate cannot relax the other two.
function ray_line(a,b,c)
    width,k = findmax(max.(a,b,c)-min.(a,b,c))
    # The projection below can round a nonzero offset to zero on
    # subnormal spans. Use the exact overlap path alone in that case.
    floatmin(Float64) <= width < Inf || return false
    if a[k] > b[k]
        a,b = b,a
    end
    if b[k] > c[k]
        b,c = c,b
    end
    if a[k] > b[k]
        a,b = b,a
    end
    u,d = c-a,b-a
    ulp = max.(eps.(a),eps.(c))
    tol = min.(sqrt(eps())*width,8eps()*width .+ 4*(ulp .+ ulp[k]*abs.(u/width)))
    min(d[k],c[k]-b[k]) > 4tol[k] || return false
    return all(abs.(d - (d[k]/width)*u) .<= tol)
end

# Two edges belong to a common simple cycle exactly when they are in
# the same nontrivial biconnected block. Dropping only free ends leaves
# bridges between cycles and lets cycles at one vertex mix their rays.
# Use an explicit depth-first stack for long strings of subdivisions.
function ray_blocks(visit, group, sides)
    links = Dict{Int,Vector{NTuple{2,Int}}}()
    for i in group
        a,b,_ = sides[i]
        push!(get!(Vector{NTuple{2,Int}},links,a),(b,i))
        push!(get!(Vector{NTuple{2,Int}},links,b),(a,i))
    end
    # Every union in split_ray_overlaps shares a vertex, so this
    # graph is connected. A tree has no alternative paths.
    length(group) >= length(links) || return
    root = sides[first(group)][1]
    order = Dict(root=>1)
    low = Dict(root=>1)
    stack = [(root,0,1)]  # vertex, incoming side, next neighbor
    edges = Int[]
    while !isempty(stack)
        v,side,k = last(stack)
        if k <= length(links[v])
            stack[end] = (v,side,k+1)
            u,i = links[v][k]
            i == side && continue
            if !haskey(order,u)
                order[u] = low[u] = length(order)+1
                push!(edges,i)
                push!(stack,(u,i,1))
            elseif order[u] < order[v]
                low[v] = min(low[v],order[u])
                push!(edges,i)
            end
        else
            pop!(stack)
            isempty(stack) && break
            p = last(stack)[1]
            low[p] = min(low[p],low[v])
            # No path from this subtree back above its parent. Pop
            # the entire block, including the edge that started it.
            if low[v] >= order[p]
                start = findlast(==(side),edges)
                length(edges)-start >= 2 && visit(view(edges,start:length(edges)))
                resize!(edges,start-1)
            end
        end
    end
end

# Use the same projection margin as ray_line. Each station must
# advance on the actual sort axis. A short step also has to resolve
# the transverse drift, even after a large coordinate translation.
function ordered_ray(X, ids, k)
    a,b = X[first(ids)],X[last(ids)]
    u = b-a
    width = abs(u[k])
    floatmin(Float64) <= width < Inf || return false
    tol = min(sqrt(eps())*width,8eps()*width + 8max(eps(a[k]),eps(b[k])))
    for i in 2:length(ids)
        d = X[ids[i]]-X[ids[i-1]]
        step = sign(u[k])*d[k]
        step > 4tol || return false
        step > 4maximum(abs,d - (d[k]/u[k])*u) || return false
    end
    return true
end

# An approximate split needs two anchored paths. Test the entire
# span of each block and never displace an exact division supplied
# by a different line.
function anchored_cuts!(cuts, X, sides, parent)
    added = Ref(false)
    groups = Dict{Int,Vector{Int}}()
    for i in eachindex(parent)
        p = find_root(parent,i)
        p == i || push!(get!(() -> [p],groups,p),i)
    end
    for group in values(groups)
        length(group) >= 3 || continue
        ray_blocks(group,sides) do block
            ids = unique!(Int[v for i in block for v in sides[i][1:2]])
            lo = reduce((a,b) -> min.(a,b), X[ids])
            hi = reduce((a,b) -> max.(a,b), X[ids])
            k = argmax(hi-lo)
            sort!(ids;by=i -> X[i][k])
            ordered_ray(X,ids,k) || return
            all(i -> ray_line(X[first(ids)],X[ids[i]],X[last(ids)]),2:length(ids)-1) || return
            rank = Dict(v=>i for (i,v) in enumerate(ids))
            any(i -> any(v -> !haskey(rank,v), get(cuts,sides[i][1:2],())), block) && return
            # Shorter sides can use a different sort axis. Check all
            # of them before committing any cut from the block.
            for i in block
                a,b,_ = sides[i]
                l,r = minmax(rank[a],rank[b])
                r > l+1 || continue
                h = argmax(abs.(X[b]-X[a]))
                h == k || ordered_ray(X,view(ids,l:r),h) || return
            end
            for i in block
                a,b,_ = sides[i]
                l,r = minmax(rank[a],rank[b])
                r > l+1 || continue
                interior = get!(Vector{Int},cuts,(a,b))
                length(unique!(interior)) == r-l-1 && continue
                added[] = true
                append!(interior,view(ids,l+1:r-1))
            end
        end
    end
    return added[]
end
