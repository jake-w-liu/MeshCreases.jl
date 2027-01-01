include("scattered_loft.jl")

include("dome_votes.jl")
include("domes.jl")
include("measured_disks.jl")

# Repeating evidence of a weak slope on a chain of mesh edges.
# A large chord turn may itself come from curvature. Here we compare
# the residual jump, after the two adjacent wall fits. Each participating
# side must have a measured jump of its own.
function traced_ridges(E, fit, fitted, other, joint, q, a)
    m = E.mesh
    support = falses(length(m.edges))
    ends = Dict{Int,Vector{Int}}()
    for (e,(i,j)) in enumerate(m.edges)
        is_inner(m,e) && E.creases[e] && !E.flat[e] && !joint[e] && !other[e] &&
            !q.smooth[e] && !a.elliptic[e] && !isfinite(a.radial[e]) &&
            fit[e] in (:panel,:possible,:jump,:unresolved) || continue
        angle = abs(E.excess[e])
        angle > max(SIMILAR*E.errors[e],E.settings.certain*E.roundoff[e]) || continue
        for k in (i,j)
            push!(get!(Vector{Int},ends,k), e)
        end
    end
    isempty(ends) && return support
    next = zeros(Int,2,length(m.edges))
    function outward(e,i)
        v,w = m.edges[e]
        return normalize(m.points[v==i ? w : v]-m.points[i])
    end
    # An edge fixed in the first pass retains its raw turn in
    # E.excess. When the neighboring chords bend differently the
    # one-sided fits give a second comparison of the two jumps.
    function corrected(e)
        x = E.excess[e]
        E.errors[e] == 0 && fit[e] === :possible || return x
        return copysign(fitted[e],x)
    end
    consistent(x,y) = abs(x-y) <= max(abs(x),abs(y))/4
    alignment = cos(E.settings.steepest_turn/3)
    for (i,edges) in ends
        # A branch gives no unique continuation of the ridge.
        length(edges) == 2 || continue
        e,f = edges
        dot(outward(e,i),outward(f,i)) < -alignment || continue
        consistent(E.excess[e],E.excess[f]) ||
            consistent(corrected(e),corrected(f)) || continue
        next[i==m.edges[e][1] ? 1 : 2,e] = f
        next[i==m.edges[f][1] ? 1 : 2,f] = e
    end
    for e in eachindex(support)
        f,g = next[1,e],next[2,e]
        if f>0 && g>0
            support[e] = support[f] = support[g] = true
        end
    end
    # With no independent fit the first row can itself explain
    # the jump. Withhold that vote after tracing the entire graph.
    # Removing it earlier could turn a fork into a simple path.
    for e in eachindex(support)
        support[e] || continue
        abs(m.turns[e]) > ALLOWANCE*E.settings.steepest_turn && continue
        # Check the inferred ridge against the samples beyond the
        # edge. An extrapolated crease can lie between two mesh lines.
        check = ridge_check(E,e)
        if check === :offset
            support[e] = false
            continue
        end
        fit[e] === :unresolved || continue
        # A smooth shoulder can produce the same residual on a whole
        # chain. Compare the fitted jump with the bound from a wall
        # through both sides. When the first pass stored a raw turn,
        # test it against the combined bend on both sides instead.
        angle = abs(E.excess[e])
        raw = iszero(E.errors[e]) && angle == abs(m.turns[e])
        # A curved sheet can bend more in the first row than the
        # jump itself. In this case require the residual to dominate
        # its uncertainty and agree with the magnitude estimated
        # before tracing the creases. A fitted jump larger than the
        # observed turn may be an extrapolation through a round shoulder.
        # Require the jump to have the measured sign as well.
        resolved = 0 < E.settings.certain*E.errors[e] < angle <= abs(m.turns[e]) &&
                   signbit(E.excess[e]) == signbit(m.turns[e]) &&
                   abs(E.hidden[e]-angle) <= E.settings.straight*angle
        if raw
            support[e] = is_unexplained(m,E.rows,e; allowance=ALLOWANCE)
        elseif angle <= ALLOWANCE*E.hidden[e]
            local_jump = all(row -> row.bound < angle, E.rows[e])
            support[e] = local_jump || (resolved && check === :aligned)
        else
            support[e] = false
        end
    end
    return support
end

# A row of triangles bounded by two rails can fit many different
# cross sections. A sampled face interior, on the other hand, supports
# a plane independently of the turn at its perimeter.
function sampled_plates(E, pl)
    m = E.mesh
    internal = trues(length(m.points))
    for e in eachindex(m.edges)
        E.flat[e] && continue
        a,b = m.edges[e]
        internal[a] = internal[b] = false
    end
    sampled = falses(length(pl.vertices))
    for (i,ids) in enumerate(pl.vertices)
        length(ids)>=5 && any(v -> internal[v],ids) || continue
        # Components connected by barely resolvable turns may drift
        # far from their first tangent plane. Check all coordinates.
        sampled[i] = true
    end
    # A skinny first triangle can tilt the plane far enough to
    # reject a rim after a rotation. Use all of the plate vertices
    # and require a resolved second direction in the plane.
    tol=max(256eps(E.size),4pl.rounding)
    for k in findall(sampled)
        ids=pl.vertices[k]
        c=sum(i->m.points[i],ids)/length(ids)
        G=sum(i->(m.points[i]-c)*(m.points[i]-c)',ids)
        values,V=eigen(Symmetric(Matrix(G)))
        n=Vec3(V[:,1])
        sampled[k]=values[2]>max(tol^2*length(ids),64eps()*values[3]) &&
                   all(i->abs(dot(m.points[i]-c,n))<=tol,ids)
    end
    return sampled
end

# Two adjoining plates cannot be a single plane hidden by
# rounding if even the least squares residual exceeds the input
# radius. Projecting the scatter onto any unit normal gives the
# sum of squared distances to a plane through the centroid. Count
# points on the common border in both plates. The bound applies
# separately to each observation, including repeated ones.
function distinct_plates(X,A,B,radius)
    n=length(A)+length(B)
    ids=Iterators.flatten((A,B))
    center=sum(i->X[i],ids)/n
    C=sum(i->(X[i]-center)*(X[i]-center)',ids)
    # Allow for summation and the three by three factorization.
    margin=n*radius^2+16n*eps()*tr(C)
    return isposdef(Symmetric(C-margin*I))
end

# The common offset of an export may have used up most of the
# significand. The original spacing can survive subtraction as a
# shared power of two in every difference, even after the coordinates
# are read as doubles. A grid is an alternative explanation for a
# small turn. Keep the original incidence and vertex joining.
function coarse_borders!(unresolved,E,planes,sampled,exterior,sections,joint,unit,strips=nothing)
    m = E.mesh
    step = Inf
    for x in m.points, v in x
        iszero(v) && continue
        bits = min(52,trailing_zeros(reinterpret(UInt64,v)))
        step = min(step,ldexp(eps(v),bits))
        step > E.resolution || break
    end
    records = nothing
    if (sqrt(3)/2)*step <= E.resolution
        storage = try
            rotated_storage(m,2E.resolution/sqrt(3),max(unit,eps(E.size)))
        catch err
            err isa LinearAlgebra.LAPACKException || rethrow()
            nothing
        end
        if !isnothing(storage)
            step = storage.step
            records = storage.records
        end
    end
    radius = (sqrt(3)/2)*step
    coarse = radius > E.resolution
    interval = max(step,unit,2E.resolution/sqrt(3))
    # A short exact integer description alone gives no evidence of
    # rounding. The two endpoints must be well separated even under
    # the proposed rounding radius.
    index = nothing
    if !any(joint) && all(isnan,sections) &&
       all(e->!is_inner(m,e) || abs(m.turns[e])<E.settings.steepest_turn,eachindex(m.edges))
        index = warped_grid(m)
    end
    noise = max(unit,eps(E.size))
    grid = try
        isnothing(index) ? nothing : scaled_storage(m,index,interval,noise)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        nothing
    end
    # A flat sheet has no volume from which to infer its spacing.
    # Scalar products can still supply a frame. Determine the grid
    # before fitting a surface, even if the coordinates also admit
    # a much finer binary grid in the current units.
    if isnothing(grid)
        grid = try
            unstructured_storage(m,interval,noise)
        catch err
            err isa LinearAlgebra.LAPACKException || rethrow()
            nothing
        end
    end
    if !isnothing(grid) && grid.step>interval+32noise
        coarse = true
        radius = (sqrt(3)/2)*grid.step
        interval = grid.step
        records = grid.records
    end
    if !isnothing(index)
        model = try
            grid_sheet(E,interval,coarse,records,index)
        catch err
            err isa LinearAlgebra.LAPACKException || rethrow()
            nothing
        end
        if !isnothing(model)
            stored_votes!(exterior,model,E,coarse)
            if coarse
                # Even a unique single fold can coexist with a
                # second small jump inside the same rounding boxes.
                # The fitted trace may guide rays only.
                for e in eachindex(m.edges)
                    is_inner(m,e) && (unresolved[e]=true)
                end
                return
            end
        end
    end
    coarse || return
    affected = falses(length(planes.vertices))
    separate=Dict{Tuple{Int,Int},Bool}()
    for (e,(f,g)) in enumerate(m.neighbors)
        g > 0 && !E.flat[e] || continue
        a,b = m.edges[e]
        norm(m.points[a]-m.points[b]) > 8radius || continue
        angle = abs(m.turns[e])
        angle < E.settings.steepest_turn || continue
        angle <= E.settings.certain*radius*sensitivity(m,e) || continue
        p,q=planes.byface[f],planes.byface[g]
        if p!=q && (sampled[p] || sampled[q])
            # A tiny triangle near a tip can make the side alone
            # inconclusive. Check the full extent of the panels.
            resolved=get!(separate,minmax(p,q)) do
                # The common isometry can displace a measured
                # vertex by another 32 units of coordinate noise.
                distinct_plates(m.points,planes.vertices[p],planes.vertices[q],
                                radius+32max(unit,eps(E.size)))
            end
            if resolved
                # A strip without interior samples can still be
                # a fillet. Keep its border open, but a single
                # plane cannot explain both sets of vertices.
                sampled[p] && sampled[q] || (unresolved[e]=true)
                continue
            end
        end
        unresolved[e] = true
        affected[p] = affected[q] = true
    end
    for (e,(f,g)) in enumerate(m.neighbors)
        g>0 && E.flat[e] && affected[planes.byface[f]] || continue
        # A small turn at a border need not invalidate a diagonal
        # between two independently sampled straight rails. Keep
        # the border uncertain and preserve any earlier objection.
        !isnothing(strips) && strips[planes.byface[f]] && continue
        unresolved[e] = true
    end
end

# A nonzero slope change can cancel the bend across the first
# samples. Both rows must bend in the same sense and the separate
# fit of the slope change must account for their sum. A row that
# uses the same point on the proposed hinge gives no such check.
function cancelled_bends!(unresolved,exterior,E,sections,planes,sampled,flat_tracks)
    m = E.mesh
    candidates=Int[]
    for (e,(a,b)) in enumerate(m.edges)
        E.flat[e] && isnan(sections[e]) || continue
        f,g = m.neighbors[e]
        g>0 && sampled[planes.byface[f]] || continue
        l,r = E.rows[e]
        l.main>0 && r.main>0 && l.main!=r.main || continue
        isfinite(l.mean) && isfinite(r.mean) && signbit(l.mean)==signbit(r.mean) || continue
        min(abs(l.mean),abs(r.mean)) > E.settings.certain*max(E.errors[e],E.roundoff[e]) || continue
        jump = E.excess[e]
        t = abs(jump)
        abs(jump+l.mean+r.mean) <= E.settings.straight*t || continue
        abs(E.hidden[e]-t) <= E.settings.straight*t || continue
        all((l.main,r.main)) do k
            i,j = m.edges[k]
            i!=a && i!=b && j!=a && j!=b && abs(m.turns[k]) < E.settings.steepest_turn
        end || continue
        unresolved[e] = true
        # Repeated straight chords support the flat strip just as
        # well as local extrapolation supports a hidden fold. Keep
        # the ambiguity but do not add a ray from extrapolation.
        e in flat_tracks && continue
        push!(candidates,e)
    end
    isempty(candidates) && return
    # On the interior of a sampled plate a single diagonal can pick
    # up both distant bends. A hidden crease needs some continuation
    # or a place to end. Keep the uncertainty in either case.
    visible=falses(length(m.points))
    for (e,(a,b)) in enumerate(m.edges)
        E.flat[e] && is_inner(m,e) && continue
        visible[a]=visible[b]=true
    end
    degree=zeros(Int,length(m.points))
    for e in candidates, i in m.edges[e]
        degree[i]+=1
    end
    for e in candidates
        any(i->visible[i] || degree[i]>1,m.edges[e]) || continue
        iszero(exterior[e]) && (exterior[e] = 3)
    end
end

# A pair of adjacent straight borders can meet at a corner. To
# support the whole strip the rails must be separate, and together
# they must account for all vertices. Test the full lines as well
# as the local chords so a gradually turning border cannot qualify.
function separate_rails(X, borders, n, tol)
    length(borders)==2 || return false
    a,b=values(borders)
    length(a)+length(b)==n && isdisjoint(a,b) || return false
    for (rail,other) in ((a,b),(b,a))
        x=X[first(rail)]
        y=X[argmax(i->norm(X[i]-x),rail)]
        z=X[argmax(i->norm(X[i]-y),rail)]
        d=z-y
        limit=tol*norm(d)
        all(i->norm(cross(X[i]-y,d))<=limit,rail) || return false
        all(i->norm(cross(X[i]-y,d))>4limit,other) || return false
    end
    return true
end

# Rounding can flatten several adjacent triangles of a curved wall.
# Two independently subdivided borders support a strip even when
# there is no sample between them. Count only straight continuations
# between the same two plates. Subdividing one border more finely
# cannot supply the second one.
function flat_islands!(unresolved,E,planes,sampled)
    m = E.mesh
    plate = planes.byface
    # Pairs of triangles are checked separately by isolated_diagonal.
    eligible = BitVector(!sampled[i] && length(v)>=5 for (i,v) in enumerate(planes.vertices))
    any(eligible) || return
    for (e,(f,g)) in enumerate(m.neighbors)
        if g <= 0 || !(abs(m.turns[e]) < E.settings.steepest_turn)
            eligible[plate[f]] = false
            g > 0 && (eligible[plate[g]] = false)
        end
    end
    any(eligible) || return
    borders = Dict{Int,Dict{Int,Set{Int}}}()
    ends = Dict{NTuple{3,Int},Tuple{Int,Int}}()
    tol = max(128eps(E.size),8planes.rounding)
    X = m.points
    for (e,(f,g)) in enumerate(m.neighbors)
        g > 0 && !E.flat[e] || continue
        i,j = minmax(plate[f],plate[g])
        i != j && (eligible[i] || eligible[j]) || continue
        a,b = m.edges[e]
        for (v,u) in ((a,b),(b,a))
            key = (i,j,v)
            w,z = get(ends,key,(0,0))
            # Three arms at one vertex give no unique continuation.
            ends[key] = w==0 ? (u,0) : z==0 ? (w,u) : (w,-1)
        end
    end
    for ((i,j,v),(a,b)) in ends
        b > 0 || continue
        x,y,z = X[a],X[v],X[b]
        # The middle sample must lie between two resolved endpoints
        # and within the positional uncertainty of their chord.
        dot(x-y,z-y) < 0 || continue
        min(norm(x-y),norm(z-y)) > 4tol || continue
        norm(cross(x-y,z-y)) <= tol*norm(z-x) || continue
        for (p,q) in ((i,j),(j,i))
            eligible[p] || continue
            rails = get!(Dict{Int,Set{Int}},borders,p)
            push!(get!(Set{Int},rails,q),a,v,b)
        end
    end
    strips = falses(length(eligible))
    for (p,rails) in borders
        length(rails)>=2 || continue
        eligible[p] = false
        strips[p] = separate_rails(X,rails,length(planes.vertices[p]),tol)
    end
    for (e,(f,g)) in enumerate(m.neighbors)
        g > 0 && E.flat[e] && eligible[plate[f]] && (unresolved[e] = true)
    end
    return strips
end

# A steep turn beside a plate may come from an unsampled crease
# *inside* a single strip. The other wall must extend transversely
# beyond that strip before a turn on its boundary can be marked.
function across_plate(E,planes,e,f)
    m = E.mesh
    length(planes.vertices[planes.byface[f]]) >= 5 || return false
    a,b = m.edges[e]
    origin = m.points[a]
    delta = m.points[b]-origin
    l = norm(delta)
    tol = max(128eps(E.size),8planes.rounding,1e-9*l)
    return !SurfaceModels.strip(m,planes,f,e,delta/l,origin,l,tol)
end

# Mark the first layer outside every sampled plane. In a trapezoidal
# strip the far rail can tilt steeply. Following it to a larger height
# does not give an independent second row across the strip.
function plate_neighborhood(m,planes,sampled)
    on_plate=falses(length(m.points))
    for k in findall(sampled)
        on_plate[planes.vertices[k]].=true
    end
    near=copy(on_plate)
    for (a,b) in m.edges
        near[b] |= on_plate[a]
        near[a] |= on_plate[b]
    end
    return near
end

# A small part of a cut can be nearly vertical even if the wall
# runs tangentially into most of the rim. Require a distinct edge
# around the plate before relying on a curved fan for the other wall.
function supported_border(E,planes,sampled)
    supported=copy(sampled)
    for (e,(f,g)) in enumerate(E.mesh.neighbors)
        g>0 || continue
        i,j=planes.byface[f],planes.byface[g]
        i==j && continue
        if abs(E.mesh.turns[e])<=E.settings.steepest_turn/SIMILAR+TIE
            supported[i]=supported[j]=false
        end
    end
    return supported
end

# A curved wall need not provide a second coplanar triangle. Look for
# a second row across the side, reached by a connected fan of nearby
# normals. Do not cross a contact or another large turn for support.
function wall_reach(E,normals,e,f,near)
    m=E.mesh
    a,b=m.edges[e]
    x,y=m.points[a],m.points[b]
    width=norm(y-x)
    axis=(y-x)/width
    mid=(x+y)/2
    facing=normals[f]
    across=cross(facing,axis)
    r=only(k for k in m.facets[f] if k!=a && k!=b)
    dot(m.points[r]-mid,across)<0 && (across=-across)
    h=dot(m.points[r]-mid,across)
    margin=TIE*max(h,width)+128eps(E.size)
    h>max(16E.resolution,width/16)+margin || return false
    limit=cos(min(abs(m.turns[e]),E.settings.steepest_turn)/SIMILAR)
    todo=[f]
    start=1
    for depth in 1:4
        last=length(todo)
        for i in start:last
            g=todo[i]
            for k in m.facet_edges[g]
                k==e && continue
                l=other_facet(m,k,g)
                l>0 && !(l in todo) && !E.partial_contact[k] && isnan(E.joints[k]) || continue
                dot(facing,normals[l])>limit+TIE || continue
                push!(todo,l)
                for v in m.facets[l]
                    near[v] && continue
                    d=m.points[v]-mid
                    abs(dot(d,axis))<=width+margin && dot(d,across)>=1.5h-margin && return true
                end
            end
        end
        start=last+1
    end
    return false
end

# Keep the fitted jump independent of wavelength, even when a ray rule
# suppresses a weak feature. A different illumination need not refit it.
struct AnalysisGroup
    profile::ProfileEvidence
    power::Int
    mapping::Vector{Tuple{Int,Int}}
    original::Vector{Int}
    ray_vertex::Vector{Int}
    panel_vertex::Vector{Int}
    ray_paths::Union{Nothing,Dict{Int,Vector{Int}}}
    fit::Vector{Symbol}
    angle::Vector{Float64}
    alternative::BitVector
    joint::BitVector
    sections::Vector{Float64}
    traced::BitVector
    exterior::Vector{Int8}
    unsupported::BitSet
    bends::BitSet
    staggered::BitSet
    tip_fans::Vector{Vector{NTuple{2,Int}}}
    caps::Vector{CircularCap}
    unresolved::BitVector
    generators::BitVector
    corners::BitVector
    varying::BitVector
    bore_radius::Union{Nothing,Vector{Float64}}
    dome::Union{Nothing,OvalShell}
    ellipsoid::Bool
    reaches::Vector{Tuple{Int,Float64}}
    sheet::Union{Nothing,SheetModels.Chart}
end

function AnalysisGroup(profile,power,mapping,original,unit,ray_vertex,source,faces,panel_vertex=ray_vertex,ray_paths=nothing)
    E, q, a = profile.base, profile.quadrics, profile.axes
    m = E.mesh
    n = length(m.edges)
    fit = fill(:unresolved,n)
    angle = zeros(n)
    alternative = copy(a.unsampled)
    joint = copy(E.partial_contact)
    planes = SurfaceModels.plates(E)
    normals = [normalize(area_vector(m.points,t)) for t in m.facets]
    sampled = sampled_plates(E,planes)
    near = plate_neighborhood(m,planes,sampled)
    supported = supported_border(E,planes,sampled)
    buf = SectionBuffer()
    noise = max(64eps(E.size),planes.rounding)
    # A possible earlier Float32 export sets the tolerance for a
    # smooth ray model. The current coordinates may still resolve a
    # competing fold. Bound binary64 rounding in the source and the
    # working frame separately from the possible export error.
    bends = BitSet()
    slab = 16max(ldexp(unit,E.power),eps(E.size))
    for e in eachindex(m.edges)
        f,g = m.neighbors[e]
        joint[e] |= !isnan(E.joints[e]) || g<0
        joint[e] && continue
        if iszero(g)
            fit[e] = :boundary
            continue
        end
        t = abs(m.turns[e])
        if E.flat[e]
            i,j = m.edges[e]
            k = m.facets[f][next_side(next_side(side_of(m,f,e)))]
            l = m.facets[g][next_side(next_side(side_of(m,g,e)))]
            X = m.points
            # Turn alone cannot screen out a measured fold. A small
            # height can still be precise in its own coordinate.
            if outside_flat_slab(X[i],X[j],X[k],X[l],slab) ||
               input_bend(E,source,faces,e,f,g)
                push!(bends,e)
            end
        end
        # Two planes sampled only at their outer rails could be a
        # segment of a round wall. Seek transverse samples on either side.
        if !E.flat[e] && length(planes.vertices[planes.byface[f]])>=4 &&
                         length(planes.vertices[planes.byface[g]])>=4
            alternative[e] |= SurfaceModels.two_strips(E,planes,e)
        end
        left = sampled[planes.byface[f]]
        right = sampled[planes.byface[g]]
        steep = t > ALLOWANCE*E.settings.steepest_turn
        # A regular succession of similar turns also fits a corrugated
        # wall. Interior samples along two rails alone cannot settle it.
        isolated = all(r -> r.behind < t/SIMILAR, E.rows[e])
        if E.creases[e] && !E.flat[e] && !q.smooth[e] && !a.unsampled[e] &&
            (isolated && left && right ||
             steep && ((left && (isolated && across_plate(E,planes,e,g) ||
                                 supported[planes.byface[f]] && wall_reach(E,normals,e,g,near))) ||
                       (right && (isolated && across_plate(E,planes,e,f) ||
                                  supported[planes.byface[g]] && wall_reach(E,normals,e,f,near)))))
            fit[e] = :panel
            angle[e] = t
        elseif t <= 1e-10 && E.flat[e] && !E.creases[e]
            fit[e] = :flat
        elseif isfinite(a.radial[e]) && a.radial[e] > 1e-7
            angle[e] = a.radial[e]
            fit[e] = :rim
        elseif q.smooth[e]
            fit[e] = :quadric
        elseif isfinite(q.angle[e]) && q.angle[e] > 1e-7
            angle[e] = q.angle[e]
            section = section_jump(buf,m,normals,e,noise)
            fit[e] = !isnothing(section) && section.offset < angle[e]/40 ? :jump : :possible
        else
            section = section_jump(buf,m,normals,e,noise)
            isnothing(section) && continue
            jump, uncertainty, variation = section
            if jump > 8uncertainty + variation + 1e-7
                fit[e] = section.offset < jump/40 ? :jump : :possible
                angle[e] = jump
            elseif max(jump,variation,uncertainty) < 1e-8
                fit[e] = :continuous
            end
        end
        if fit[e] === :jump
            # A large extrapolated jump on a nearly flat chord can arise
            # from cancellation or two spurious extrapolations. Require
            # agreement with the independent bend and its local scale.
            reach = sum(r -> r.bound,E.rows[e])
            attributable = abs(t-angle[e]) <= E.settings.straight*t
            if !isolated || !attributable || 2reach > E.settings.straight*t
                fit[e] = :possible
            end
        end
    end
    unresolved = unresolved_rulings(E,planes,alternative)
    varying=falses(n)
    sections = profile_turns(E,normals,unit,planes,unresolved,varying,source,power)
    generators=falses(n)
    corners=falses(n)
    dome = all(isnan,sections) ? domed_turns!(sections,E,planes,unit) : nothing
    flat_tracks=BitSet()
    loft_turns!(sections,E,planes,generators,corners,varying; unit,flat_tracks)
    all(isnan,sections) && fan_corners!(corners,generators,E,fit,planes)
    joint .|= (sections .== JOINED_RIM) .| (sections .== EXPOSED_RIM)
    traced = traced_ridges(E,fit,angle,alternative,joint,q,a)
    exterior = exterior_ridges(E,fit,alternative,joint,q,a,sections)
    lattice_turns!(exterior,E,fit,sections;unit)
    ellipsoid=sampled_ellipsoid(E,fit,joint,sections)
    ellipsoid || equatorial_edges!(corners,varying,E,fit,joint,sections)
    if !ellipsoid && isnothing(dome) && all(isnan,sections) && !any(joint) &&
       !any(corners) && !any(generators) && !any(varying)
        measured_disks!(varying,E,fit)
    end
    if !ellipsoid && isnothing(dome) && all(isnan,sections) && !any(joint) &&
       !any(corners) && !any(generators) && !any(varying) && length(m.facets)>=72
        scattered_loft!(corners,E,planes,max(4E.resolution,sqrt(eps())*E.size))
    end
    unsupported = BitSet()
    if all(sampled) && !ellipsoid && isnothing(dome) && all(isnan,sections) && !any(joint) &&
       !any(corners) && !any(generators) && !any(varying)
        plate_ridges!(exterior,unsupported,E,planes,fit,alternative,unresolved)
    end
    tip_fans = Vector{NTuple{2,Int}}[]
    caps = CircularCap[]
    if !ellipsoid && isnothing(dome) && all(isnan,sections) && !any(joint) &&
       !any(corners) && !any(generators) && !any(varying) && isempty(profile.internal)
        tip_fans = tip_continuations(E,planes,caps)
    end
    strips = flat_islands!(unresolved,E,planes,sampled)
    cancelled_bends!(unresolved,exterior,E,sections,planes,sampled,flat_tracks)
    coarse_borders!(unresolved,E,planes,sampled,exterior,sections,joint,unit,strips)
    bore_radius = drilled_walls!(varying,E,planes,joint)
    nonorientable_turns!(fit,angle,E)
    reaches = gap_reaches(E,sections,unit,mapping,source)
    aperture_reaches!(reaches,E,mapping)
    staggered = !any(joint) && isempty(profile.internal) ? staggered_edges(E) : BitSet()
    sheet = if isnothing(ray_paths) && isempty(profile.internal) && !any(joint) &&
               isempty(tip_fans) && isempty(caps) && !ellipsoid && isnothing(dome)
        SheetModels.prepare(E,mapping,(source,power+E.power))
    end
    return AnalysisGroup(profile,power,mapping,original,ray_vertex,panel_vertex,ray_paths,fit,angle,alternative,joint,sections,traced,exterior,unsupported,bends,staggered,tip_fans,caps,unresolved,generators,corners,varying,bore_radius,dome,ellipsoid,reaches,sheet)
end

# At a rail running from cap to cap, both section tangents and a
# local fit can resolve the same jump. A wider stencil can then span
# a second corner and extrapolate beyond the first. Do not erase a
# proposed ray on the strength of that extrapolation alone.
function supported_section(a,e,angle,straight)
    t=a.profile[e]
    return a.spanning[e] && isfinite(t) && t>SIMILAR*a.uncertainty[e] &&
           abs(t-angle)<=straight*t
end

# A welded vertex is a representative, which need not have belonged to
# either input face. Follow both incident sides to their original faces.
# A side introduced by subdivision has no corresponding input hinge.
function input_bend(E,source,faces,e,f,g)
    link = E.connection
    iszero(link.side[f][side_of(E.mesh,f,e)]) && return false
    iszero(link.side[g][side_of(E.mesh,g,e)]) && return false
    front, back = link.facet[f], link.facet[g]
    front == back && return false
    P = map(i -> source[i], faces[front])
    Q = map(i -> source[i], faces[back])
    q = findfirst(x -> x ∉ P, Q)
    isnothing(q) && return false
    if all(x -> x in P || x == Q[q], Q)
        return outside_flat_boxes(P...,Q[q])
    end
    return separate_copies(P...,Q...)
end

# A joined side may still have five or six distinct source positions.
# A common plane must meet the boxes of both triangles. At a vertex
# of the unit-width polytope two independent differences between
# points on the supporting planes are perpendicular to the normal.
function separate_copies(points::Vararg{Vec3,6})
    any(i -> all(p -> p[i]==points[1][i],points), 1:3) && return false
    radius = Vec3(ntuple(i -> 16eps(maximum(p->abs(p[i]),points)),3))
    lifted = integer_frame(points...,radius)
    X = ntuple(i->lifted[i],6)
    T = lifted[7]
    differences = [X[b]-X[a] for a in 1:5 for b in a+1:6 if X[b]!=X[a]]
    found = false
    for j in eachindex(differences), i in 1:j-1
        n = cross(differences[j],differences[i])
        iszero(n) && continue
        found = true
        lo,hi = extrema(p -> dot(n,p),X)
        hi-lo <= 2dot(abs.(n),T) && return false
    end
    return found
end

# Two facets in isolation provide no separate samples of bending.
# Prefer a single plane if the four corners fit in a slab of full
# width 2tol. Otherwise use the measured fold as a ray hypothesis.
# At the narrowest slab of a tetrahedron either a face supports one
# plane or a pair of opposite edges supports both. Their separations
# have a common numerator, the absolute triple product. Compare all
# seven denominators in integer coordinates of the local mesh.
function outside_flat_slab(a,b,c,d,tol)
    isfinite(tol) || return false
    return excludes_plane(a,b,c,d,Vec3(tol,0.,0.),Val(:ball))
end

# Can one plane intersect all four rounding boxes? Each axis has
# its own spacing, shared by the four vertices. For a plane with
# normal n the half-width of the box is dot(abs.(n), radius).
# This support function is convex. Maximizing it over normals
# with projected range <= 1 therefore needs only the vertices
# of that polytope. The same seven directions apply as above.
function outside_flat_boxes(a,b,c,d)
    step = eps.(max.(abs.(a),abs.(b),abs.(c),abs.(d)))
    return excludes_plane(a,b,c,d,16step,Val(:box))
end

function excludes_plane(a,b,c,d,radius,metric)
    any(i -> a[i]==b[i]==c[i]==d[i], 1:3) && return false
    A,B,C,D,T = integer_frame(a,b,c,d,radius)
    u,v,w = B-A,C-A,D-A
    normal = cross(u,v)
    volume = dot(normal,w)
    iszero(volume) && return false
    directions = (normal,cross(v,w),cross(w,u),cross(v-u,w-u),
                  cross(u,w-v),cross(v,w-u),cross(w,v-u))
    if metric === Val(:box)
        return abs(volume) > 2maximum(n -> dot(abs.(n),T),directions)
    end
    return volume^2 > (2T[1])^2 * maximum(n -> dot(n,n),directions)
end

# Preserve an existing seam estimate along the diagonal of an exact
# rectangular cell. Equal diagonals with a common midpoint characterize
# a rectangle. Check the input points before local scaling or centering.
function rectangular_cell(a,b,c,d)
    A,B,C,D = integer_frame(a,b,c,d)
    return A+B == C+D && dot(A-B,A-B) == dot(C-D,C-D)
end

function lone_hinge(E,e,original,points)
    m = E.mesh
    f,g = m.neighbors[e]
    g>0 || return nothing
    for q in (f,g), side in m.facet_edges[q]
        side==e || m.neighbors[side][2]==BORDER || return nothing
    end
    i,j = m.edges[e]
    opposite(q) = m.facets[q][next_side(next_side(side_of(m,q,e)))]
    k,l = opposite(f),opposite(g)
    source(h) = points[original[h]]
    if E.flat[e] && rectangular_cell(source(i),source(j),source(k),source(l))
        return nothing
    end
    return outside_flat_slab(m.points[i],m.points[j],m.points[k],m.points[l],E.resolution)
end

# Two panels can agree within roundoff on an otherwise bending
# wall. Look for an adjacent flat panel before trusting their seam.
# Without one, bends around two distinct directions can explain an
# accidentally flat diagonal. A straight extrusion has only one.
function isolated_diagonal(E,e)
    m = E.mesh
    f,g = m.neighbors[e]
    g > 0 || return false
    rim = (m.facet_edges[f]...,m.facet_edges[g]...)
    any(i -> i!=e && E.flat[i],rim) && return false
    bend(i) = i!=e && is_inner(m,i) && abs(m.turns[i]) < E.settings.steepest_turn
    delta = 2*E.resolution
    for i in rim, j in rim
        i<j && bend(i) && bend(j) || continue
        a,b = m.edges[i]
        c,d = m.edges[j]
        u,v = m.points[b]-m.points[a],m.points[d]-m.points[c]
        # Each chord can move by delta. Bound the resulting change
        # in its cross product with another such chord.
        norm(cross(u,v)) > delta*(norm(u)+norm(v)+delta) && return true
    end
    return false
end

function wall_choices(group::AnalysisGroup,wave,points)
    profile = group.profile
    E = profile.base
    a = profile.axes
    restored = isempty(group.caps) ? nothing : zeros(Int,length(E.mesh.edges))
    s = profile_decision(profile,wave,restored)
    n = length(s.edges)
    weak = 16*E.settings.tolerance*wave/(pi*E.size)
    local_wave = working_wave(E,wave)
    why = fill(:none,n)
    marked, unmarked = falses(n),falses(n)
    # Combine independently along all parts of a subdivided edge. Any
    # disagreement leaves the complete side undecided.
    for (i,e) in E.parts
        if group.fit[e] in (:strip,:lifted)
            candidate = group.angle[e] > weak
            marked[i] |= candidate
            unmarked[i] |= !candidate
            why[i] === :none && (why[i] = :hidden)
            continue
        end
        joint = group.joint[e]
        if joint
            group.sections[e] in (CUT_SIDE,EXPOSED_RIM) && (s.ray[i] = true)
            group.sections[e] == JOINED_RIM && (s.ray[i] = false)
            why[i] = :joint
            continue
        end
        fit = group.fit[e]
        candidate = s.ray[i]
        evidence = s.decision[i] !== :undecided
        reason = s.reason[i]
        if fit === :boundary
            candidate = evidence = true
        elseif fit === :subdivision
            evidence = false
            reason = :facets
        elseif fit === :panel
            # A physical edge can fall below the ray resolution. Keep
            # this case separate from a measured zero turn.
            evidence = candidate && group.angle[e] > ALLOWANCE*weak
            reason = :weak
        elseif fit === :flat
            evidence = !candidate
        elseif fit in (:rim,:jump) && !group.alternative[e] && !s.ruling[i]
            candidate = group.angle[e] > weak || fit === :rim
            evidence = candidate && group.angle[e] > ALLOWANCE*weak
            reason = :weak
        elseif fit === :possible
            # With no independent support continue to use the profile
            # for rays. An unresolved discrepancy rules out promotion.
            if !evidence || !candidate
                # An inconclusive extrapolation cannot locate a
                # hidden fold. Preserve the ambiguity already found
                # from a smooth and a faceted interpretation.
                if evidence || reason !== :facets
                    reason = :hidden
                end
                evidence = false
            end
        elseif fit === :continuous && !group.alternative[e] && !s.ruling[i]
            candidate = false
            evidence = !E.creases[e] || evidence && !s.ray[i]
            reason = :facets
        elseif fit === :quadric
            # A quadric through every vertex can also describe a
            # polyhedron. Do not use it alone to change the ray or
            # to infer a continuous tangent plane.
            if candidate && evidence
                evidence = false
                reason = :facets
            end
        elseif !candidate && E.creases[e] && !iszero(E.excess[e])
            evidence = false
            reason = :weak
        end
        # A small corner can still be resolved in the geometry. When
        # both quadrics and the local turn balance independently detect
        # the same jump, retain the ray even below the wavelength
        # threshold. Keep its physical decision open.
        if !candidate && fit in (:possible,:jump) && !group.alternative[e] && !s.ruling[i] &&
           E.creases[e] && !E.flat[e]
            angle = profile.quadrics.angle[e]
            if 0 < angle <= ALLOWANCE*weak && angle > E.settings.certain*E.errors[e] &&
               abs(angle-abs(E.excess[e])) <= E.settings.straight*angle
                candidate = true
                reason = :weak
                evidence = false
            end
        end
        # A weak measured ridge may have been dropped because two
        # candidate walls differ by less than the wavelength allowance.
        # Retain a ray hypothesis only where the two independent fits
        # agree on the turn, or both walls are locally straight.
        if !candidate && !evidence && !group.alternative[e] && !s.ruling[i] &&
           E.creases[e] && !E.flat[e] && !profile.quadrics.smooth[e] && !a.elliptic[e] &&
           fit in (:panel,:jump,:possible,:unresolved)
            angle = abs(E.excess[e])
            measured = abs(E.mesh.turns[e])
            support = if fit === :unresolved
                E.errors[e] == 0 && abs(angle-measured) <= E.settings.straight*angle &&
                    all(r -> r.behind < measured/SIMILAR && r.bound < E.settings.straight*angle,E.rows[e])
            else
                abs(angle-group.angle[e]) <= E.settings.straight*angle
            end
            if support && 0 < angle <= ALLOWANCE*weak && angle > E.settings.certain*E.errors[e]
                candidate = true
                reason = :weak
            end
        end
        if !candidate && !evidence && group.traced[e] && !s.ruling[i]
            candidate = true
            reason = abs(E.excess[e]) <= ALLOWANCE*weak ? :weak : :hidden
        end
        # The two-scale check only contributes a new explanation
        # when it changes the ray. Keep the original reason otherwise.
        if !evidence && !s.ruling[i] && 0<abs(group.exterior[e])<=2 &&
           (abs(group.exterior[e])==1 || candidate!=(group.exterior[e]>0)) &&
           !(candidate && group.exterior[e]<0 &&
             supported_section(a,e,group.angle[e],E.settings.straight))
            candidate = group.exterior[e]>0
            reason = abs(E.excess[e]) <= ALLOWANCE*weak ? :weak : :hidden
        end
        theta = group.sections[e]
        annular = theta in (ANNULAR_ELBOW,ANNULAR_BEVEL,ANNULAR_SPAN)
        if !isnothing(group.dome) && isempty(group.dome.votes)
            level = group.dome.angle
            if theta==PARTIAL_TURN
                candidate = true
                evidence = level > ALLOWANCE*weak
                reason = level>0 ? :weak : :facets
            else
                evidence = evidence && !candidate && E.flat[e]
                candidate = false
                reason = :facets
            end
        elseif theta==UNCERTAIN_TURN
            evidence=false
            reason=:facets
        elseif theta in (PARTIAL_TURN,SLIDING_TURN)
            candidate=theta==PARTIAL_TURN
            evidence=false
            reason=:facets
        elseif !annular && isfinite(theta) && !a.elliptic[e] && fit !== :boundary
            suggested = if theta == CROSS_BAND
                candidate && (group.alternative[e] || !(fit in (:quadric,:unresolved)))
            else
                theta > 0
            end
            if suggested != candidate
                candidate = suggested
                reason = 0 < theta < weak ? :weak : :facets
                evidence = false
            end
        end
        # An isolated pair of narrow facets limits what the new
        # section fit can infer. A continuous unsupported ruling
        # across the whole wall also defeats an earlier local mark.
        if evidence && !E.flat[e] && fit === :unresolved
            # Agreement on a binary label is weaker than support on both
            # walls. Account for a weak jump cancelled by a smooth bend.
            t=abs(E.mesh.turns[e])
            # Fixed stops, including near reversals, can have no
            # estimate on either wall. Zero then carries no evidence.
            if candidate && iszero(E.errors[e])
                evidence = false
                reason = :facets
            elseif !candidate && abs(E.excess[e]) > max(E.settings.certain*E.roundoff[e],
                min(SIMILAR*E.errors[e],E.settings.straight*t))
                evidence = false
                reason = :weak
            end
        end
        if group.corners[e] && (E.flat[e] || !candidate)
            # A fold can cancel part or all of the bend of the two
            # neighboring strips. The panels can then agree on a seam
            # even though registered sections support a ray. Withhold
            # the physical label whenever these explanations conflict.
            candidate=true
            evidence=false
            reason=:facets
        end
        if group.generators[e] && (!E.flat[e] || candidate) && !(fit in (:rim,:jump,:panel))
            # A smooth radial section supports a ray hypothesis across
            # the band. A faceted alternative still fits these points.
            candidate=false
            evidence=false
            reason=:facets
        end
        if abs(group.exterior[e])==3 && candidate!=(group.exterior[e]>0)
            candidate=group.exterior[e]>0
            evidence=false
            reason=:facets
        end
        if a.unsampled[e] || s.ruling[i] || group.unresolved[e]
            evidence && (reason = :facets)
            evidence = false
        end
        # A smooth varying section is an alternative only for a
        # guessed ray. Preserve prior marks and resolved local jumps.
        # A trace without a resolved wall fit can extrapolate a
        # discontinuity much larger than the measured panel turn.
        # Against a regular section, require the panel to support
        # its sign and magnitude within the local error estimate.
        trace=group.traced[e]
        if trace && group.varying[e] && fit===:unresolved
            t=E.mesh.turns[e]
            trace=signbit(t)==signbit(E.excess[e]) &&
                  abs(E.excess[e])<=abs(t)+E.errors[e]
        end
        if group.varying[e] && candidate && !evidence && !group.corners[e] &&
           !trace && group.exterior[e]<=0 && !(fit in (:rim,:jump,:panel))
            candidate=false
            reason=:facets
        end
        if !candidate && !evidence && a.backed[e] && !a.elliptic[e] &&
           !a.arcs[e] && !a.simple[e] && !group.generators[e] && isnan(theta)
            candidate=true
            reason=:facets
        end
        # The complete meridian gives a single choice around a ring.
        # Neither a one-cell bevel nor a polygonal approximation to
        # a cylinder establishes the actual smoothness of the wall.
        if theta == CORRUGATED_TURN
            candidate = true
            evidence = false
            reason = :facets
        elseif annular
            proposed = theta != ANNULAR_SPAN
            if candidate != proposed || theta == ANNULAR_BEVEL || (!proposed && !E.flat[e])
                evidence = false
                reason = :facets
            end
            candidate = proposed
        end
        # A fit that smooths a resolved panel bend competes with the
        # piecewise planar surface through the very same vertices. It
        # can guide the ray, but cannot establish a physical seam.
        # A whole row can suggest smoothness even when the local
        # wall model is unresolved. In that case a rounded panel
        # turn alone cannot establish a physical seam.
        row_only = group.exterior[e]==-3 && fit in (:unresolved,:possible)
        if evidence && !candidate && (!E.flat[e] || row_only || isolated_diagonal(E,e))
            evidence = false
            reason = :facets
        end
        if candidate && !evidence && group.ellipsoid
            candidate=false
            reason=:facets
        end
        pair = lone_hinge(E,e,group.panel_vertex,points)
        if !isnothing(pair)
            # Even a coplanar pair can hide a fold between curved
            # patches. Keep the choice separate from a physical mark.
            candidate |= !E.flat[e] && pair
            evidence = false
            reason = :facets
        end
        if !evidence && !s.ruling[i] && abs(group.exterior[e])==PLATE_RIDGE
            if !candidate && group.exterior[e]>0 && E.mesh.turns[e] > ALLOWANCE*weak
                candidate = true
                reason = :facets
            elseif candidate && group.exterior[e]<0 && abs(E.mesh.turns[e])+E.roundoff[e] < weak
                candidate = false
                reason = :facets
            end
        end
        # A measurable turn rules out a definite seam even when
        # the wavelength makes the two wall models interchangeable.
        if evidence && (e in group.unsupported || (!candidate && e in group.bends))
            evidence = false
            reason = :facets
        end
        # A resolved small radius is relevant even if a smooth
        # alternative removed the local ray. Leave the decision alone.
        if !evidence && !isnothing(group.bore_radius) && local_wave>group.bore_radius[e] &&
           reason in (:facets,:weak)
            reason = :wave
        end
        if evidence && storage_conflict(E,e,candidate,weak)
            evidence = false
            reason = :errors
        end
        marked[i] |= candidate
        unmarked[i] |= !candidate
        if !evidence && why[i] === :none
            why[i] = reason === :none ? :hidden : reason
        end
    end
    isnothing(group.dome) || agree_on_ring!(marked,unmarked,group.dome.votes)
    for i in eachindex(why)
        if why[i] !== :joint
            s.ray[i] = marked[i]
            marked[i] && unmarked[i] && (why[i] = :hidden)
        end
        s.reason[i] = why[i]
        s.decision[i] = why[i] !== :none ? :undecided : s.ray[i] ? :crease : :seam
    end
    for i in profile.internal
        s.decision[i] = :undecided
        s.ray[i] = false
        s.reason[i] = :joint
    end
    if !isempty(group.staggered)
        for (i,e) in E.parts
            if e in group.staggered && !s.ruling[i] && s.decision[i]===:undecided &&
               s.reason[i] in (:weak,:facets,:hidden)
                s.ray[i] = false
            end
        end
    end
    if !isempty(group.tip_fans)
        continue_rays!(s,E,group.tip_fans,weak,group.caps,restored,local_wave,profile.quadrics.angle)
    end
    return s
end
