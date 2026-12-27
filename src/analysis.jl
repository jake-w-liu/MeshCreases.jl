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
    if any(t -> find_root(parent,t[1]) != find_root(parent,F[1][1]), F)
        box_pairs(X,F,1/16) do i,j
            unite!(parent,F[i][1],F[j][1])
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

# A soup of independently rounded facets can close to a shell, while
# every edge of the input remains a boundary. Treat the join as a model
# of the wall only with complete, one-to-one facet correspondence,
# unique double incidence, no loose ends and negligible motion.
function stitched_shell(b, Y, faces)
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
        for k in 1:3
            i,j = t[k],t[next_side(k)]
            displacement = norm(Y[i]-m.points[c.vertex[i]])
            displacement <= min(radii,norm(Y[i]-Y[j])/128) || return nothing
        end
    end
    return welded
end

# An axis with no variation carries no information about the precision
# of distances. On a planar patch its offset can exceed every length
# by orders of magnitude, even in a file with six significant digits.
function printed_length_unit(source)
    varying = ntuple(k -> any(x -> x[k] != first(source)[k], source), 3)
    coordinates = (ifelse.(varying,x,0.0) for x in source)
    return printed_unit(coordinates,largest_coordinate(coordinates))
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
    # A zero-area triangle can connect remote bodies by a stray vertex.
    # Keep all its reported sides without letting it set the physical scale.
    # Near the resolution limit use the same ordering and frame as a
    # one-face group. A face already unresolved there cannot set a scale.
    for (i,(a,b,c)) in enumerate(F)
        valid_faces[i] || continue
        resolves_height(X[a],X[b],X[c],256eps()) && continue
        ordered = sort!([X[a],X[b],X[c]]; by=x -> Tuple(x .+ 0.0))
        Y, _ = local_frame(ordered)
        resolved_in_frame(Y...) && continue
        valid_faces[i] = false
        for e in panels.sides[i]
            reason[e] === :joint || (reason[e] = :errors)
        end
    end
    active = findall(valid_faces)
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
                valid_faces[i] = false
                for e in panels.sides[i]
                    e == 0 || reason[e] === :joint || (reason[e] = :errors)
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
        unique!(faces)
        index(a,b) = get(edge, minmax(original[a],original[b]), 0)
        # A translation or a change of units erases decimal grid
        # information. Infer the unit of the last printed digit on
        # the actual inputs and carry its length into this frame.
        source = view(X,original)
        # Subtracting even an exactly stored origin from single-precision
        # coordinates can give a difference with more than 24 bits. Keep
        # the input radius, bounded in local units for remote assemblies.
        unit = printed_length_unit(source)
        supplied = sqrt(3)*ldexp(unit,power)
        if iszero(unit) && in_single_precision(source)
            supplied = min(ldexp(rounding_error(source),power), 1e-6*largest_coordinate(Y))
        end
        profile = ProfileEvidence(collect_evidence(Y,faces,settings;supplied))
        b = profile.base
        shell = stitched_shell(b,Y,faces)
        # Reuse the exact incidence test. Only at a junction or a side
        # with discarded neighbors do we need to check individual pairs.
        function same_side(a,b,c,d)
            kind = panels.kind[index(a,b)]
            kind === :overlap && return true
            kind in (:junction,:degenerate) || return false
            return panel_kind(source[a],source[b],source[c],source[d]) === :overlap
        end
        contact = isnothing(shell) ? contact_faces(Y,faces,128eps(),same_side) :
                                     contact_faces(b.mesh.points,shell,128eps())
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
        push!(groups, AnalysisGroup(profile,power,mapping))
    end
    return MeshAnalysis(panels,reason,groups,flat_contacts(X,F,panels,valid_faces))
end

"""
    analyze_edges(points, triangles, wavelength; settings=Settings()) -> EdgeAnalysis
    decide(analysis::MeshAnalysis, wavelength) -> EdgeAnalysis

Return the exact local panel classification `kind`, the inferred wall
`decision` (:crease, :seam or :undecided), the reason for abstention and
a Boolean `ray` guess on every nonzero geometric side. The physical
decision and the ray guess are model estimates. See [`facet_edges`](@ref)
for the incidence conventions and the original vertex and side maps.
"""
function analyze_edges(points, triangles, wavelength::Real; settings=Settings())
    w = check_wavelength(wavelength)
    return decide(MeshAnalysis(points,triangles;settings),w)
end

function decide(analysis::MeshAnalysis, wavelength::Real)
    w = check_wavelength(wavelength)
    p = analysis.panels
    n = length(p.edges)
    decision = fill(:undecided,n)
    reason = copy(analysis.reason)
    ray = BitVector(k in (:boundary,:crease,:junction) for k in p.kind)
    for group in analysis.groups
        wave = clamp(ldexp(w,group.power),0x1p-970,0x1p970)
        s = wall_choices(group,wave)
        for (i,e) in group.mapping
            ray[i] = s.ray[e]
            reason[i] === :none || continue
            decision[i] = s.decision[e]
            reason[i] = s.reason[e]
        end
    end
    ray[analysis.flat_joints] .= false
    return EdgeAnalysis(copy(p.edges),copy(p.kind),copy(p.turn),decision,ray,reason,copy(p.sides),copy(p.vertex))
end
