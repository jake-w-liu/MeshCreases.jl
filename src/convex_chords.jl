const ChordPossibilities = NamedTuple{(:crease,:seam,:interior),NTuple{3,Bool}}

"""
    ConvexChords

For each pair of input point numbers in `edges`, `possible` lists which
conditions can hold on its open straight segment. A single possibility
gives `decision` equal to `:crease`, `:seam`, or `:interior`. Two or more give
`:undecided`. Each nonzero entry in `witnesses` identifies an input point
in the relative interior of a supporting hull facet through that segment.
`vertex` and `sides` give the maps of [`facet_edges`](@ref). For pieces of one hull edge,
`same[k]` gives the first side index on that edge. All such pieces must
have the same disposition. Other sides refer to themselves.
"""
struct ConvexChords
    edges::Vector{NTuple{2,Int}}
    decision::Vector{Symbol}
    possible::Vector{ChordPossibilities}
    witnesses::Vector{NTuple{2,Int}}
    same::Vector{Int}
    sides::Vector{Triangle}
    vertex::Vector{Int}
end

decisions(c::ConvexChords) = copy(c.decision)

function chord_points(points::AbstractMatrix)
    size(points,1) == 3 || throw(ArgumentError("the point matrix must have three rows"))
    return chord_points(eachcol(points))
end

function chord_coordinate(value,i)
    if value isa Rational
        c = input_float(value)
        isfinite(c) && Rational{BigInt}(c) == value && return c
    elseif value isa Union{Float16,Float32,Float64,BigFloat,Integer}
        c = Float64(value)
        isfinite(c) && value == c && return c
    end
    throw(ArgumentError("point $i needs an exact finite Float64 representation"))
end

function chord_points(points)
    X = Vec3[]
    for (i,p) in enumerate(points)
        applicable(length,p) && length(p) == 3 ||
            throw(ArgumentError("point $i needs 3 coordinates"))
        a,b,c = p
        push!(X,Vec3(chord_coordinate(a,i),chord_coordinate(b,i),chord_coordinate(c,i)))
    end
    return X
end

"""
    convex_chords(points, triangles; exact_boundary=true, constraints=())
    convex_chords(analysis::MeshAnalysis; exact_boundary=true, constraints=())

Find all possible dispositions of each open straight side, assuming its
endpoints and all other sites are exact samples on the boundary of one
closed convex solid with nonempty interior. Explicitly affirm that premise
with `exact_boundary=true`. Only positions used by nonzero sides are sites.
The first form requires coordinates exactly representable as Float64. The
second uses the coordinates **already stored** in the analysis.

A crease admits at least two distinct outward unit normals, a seam
has exactly one and an interior chord lies inside the solid. An interior
sample contradicts the premise and raises an error. The absence of an
interior sample cannot establish the premise. Measurement error, several
solids or a nonconvex body invalidate it. A curved crease through the
endpoints can leave the straight chord. This test says nothing about
such curves.

Each optional constraint `(i,j) => :crease`, `:seam` or `:interior` refers
to an open straight segment. Require a single solid that satisfies all
constraints. Reject incompatible assignments. For the remaining sides,
list the possibilities one side at a time, conditional on these facts.
See [`ConvexChords`](@ref) for the result.
"""
function convex_chords(points, triangles; exact_boundary::Bool, constraints=())
    return solve_chords(nothing,exact_boundary,constraints,points,triangles)
end
function convex_chords(a::MeshAnalysis; exact_boundary::Bool, constraints=())
    return solve_chords(nothing,exact_boundary,constraints,a)
end

"""
    chord_questions(points, triangles; exact_boundary=true, constraints=())
    chord_questions(analysis::MeshAnalysis; exact_boundary=true, constraints=())

Which straight segments still need a design check? Under the same exact
convex boundary premise as [`convex_chords`](@ref), return two lists of
side indices `(i,j)`. Neither list supplies the answers.

* `facets` has one representative per unresolved hull facet crossed by a side.
  The open chord can be a seam or interior.
* `ridges` has one representative per unresolved hull edge containing a side.
  The open chord can also be a crease.

A consistent disposition for each listed side, added to `constraints`,
determines all straight chords in the mesh. No strategy can require fewer
single-side answers in the worst case. For a particular solid, checking
`facets` first and calling this function again can shorten `ridges`.
An interior chord leaves the physical label of a curved feature open.
"""
function chord_questions(points, triangles; exact_boundary::Bool, constraints=())
    return ask_chords(exact_boundary,constraints,points,triangles)
end
function chord_questions(a::MeshAnalysis; exact_boundary::Bool, constraints=())
    return ask_chords(exact_boundary,constraints,a)
end

function ask_chords(exact_boundary,constraints,args...)
    questions = (facets=NTuple{2,Int}[], ridges=NTuple{2,Int}[])
    solve_chords(questions,exact_boundary,constraints,args...)
    return questions
end

function solve_chords(questions,exact_boundary,constraints,points,triangles)
    standard_subnormals()
    exact_boundary || throw(ArgumentError("exact convex boundary samples required"))
    X,F = check_mesh(chord_points(points),triangles)
    return chord_decisions(X,panel_incidence(X,F),constraints,questions)
end
function solve_chords(questions,exact_boundary,constraints,a::MeshAnalysis)
    standard_subnormals()
    exact_boundary || throw(ArgumentError("exact convex boundary samples required"))
    return chord_decisions(a.points,a.panels,constraints,questions)
end

function chord_decisions(X,panels,constraints,questions=nothing)
    edges = copy(panels.edges)
    decision = fill(:undecided,length(edges))
    possible = ChordPossibilities[]
    witnesses = NTuple{2,Int}[]
    same = collect(eachindex(edges))
    byedge = Dict{NTuple{2,Int},Int}()
    result = ConvexChords(edges,decision,possible,witnesses,same,copy(panels.sides),copy(panels.vertex))
    if isempty(edges)
        add_labels!(decision,panels,constraints,true)
        return result
    end
    sites = sort!(unique!([v for e in edges for v in e]))
    index = zeros(Int,length(X))
    for (i,v) in enumerate(sites)
        index[v] = i
    end
    adjacent, nf = chord_incidence(X[sites])
    fixed = zeros(Int,nf)
    boundary = Set{NTuple{2,Int}}()
    for (i,list) in enumerate(adjacent)
        if length(list) == 1
            # A supporting plane at this sample contains a disk of the
            # facet around it. Only this facet's plane can support there.
            fixed[only(list)] = sites[i]
        elseif length(list) == 2
            # A sample strictly between the ends of a hull edge forces
            # the entire edge onto the boundary, but may leave its angle free.
            push!(boundary,(list[1],list[2]))
        end
    end
    incident = [intersect(adjacent[index[i]],adjacent[index[j]]) for (i,j) in edges]
    for (k,shared) in enumerate(incident)
        length(shared) <= 2 || error("distinct endpoints share more than two hull facets")
        if length(shared) == 2
            same[k] = get!(byedge,(shared[1],shared[2]),k)
        end
    end
    labels,required,excluded = chord_constraints(panels,constraints,incident,same,fixed,boundary)
    for (k,shared) in enumerate(incident)
        anchors = sort!([fixed[h] for h in shared if fixed[h] != 0])
        push!(witnesses,(isempty(anchors) ? 0 : anchors[1],
                         length(anchors)==2 ? anchors[2] : 0))
        on_edge = length(shared)==2
        mark = labels[same[k]]
        crease = on_edge && mark in (:undecided,:crease)
        seam = if on_edge
            mark in (:undecided,:seam) && !all(j -> required[j],shared)
        else
            !isempty(shared) && !excluded[only(shared)]
        end
        interior = mark in (:undecided,:interior) && !any(j->required[j],shared) &&
                   !(on_edge && (shared[1],shared[2]) in boundary)
        push!(possible,(; crease,seam,interior))
        if crease + seam + interior == 1
            decision[k] = crease ? :crease : seam ? :seam : :interior
        end
    end
    if !isnothing(questions)
        # One plane controls all crossings of a facet. Even a complete
        # set of crease answers need not fix any of those planes.
        # All pieces of one maximal hull edge have the same supports.
        seen = falses(nf)
        for (k,shared) in enumerate(incident)
            decision[k] === :undecided || continue
            if length(shared)==1
                h = only(shared)
                seen[h] || push!(questions.facets,edges[k])
                seen[h] = true
            elseif k==same[k]
                push!(questions.ridges,edges[k])
            end
        end
    end
    return result
end

# Additional facts refer to complete open straight chords. Each
# one-facet seam forces that supporting plane, and each interior chord
# excludes all its incident planes. A requested seam on a hull edge
# forbids retaining both planes but does not require either one.
function chord_constraints(panels, constraints, shared, same, fixed, boundary)
    labels = fill(:undecided,length(shared))
    add_labels!(labels,panels,constraints,true)
    required = fixed .!= 0
    excluded = falses(length(fixed))
    conflict(k) = throw(ArgumentError(
        "incompatible convex chord constraints at $(panels.edges[k])"))
    for (k,key) in enumerate(shared)
        mark = labels[k]
        mark === :undecided && continue
        j = same[k]
        labels[j] in (:undecided,mark) || conflict(k)
        labels[j] = mark
        if mark === :interior
            length(key) == 2 && (key[1],key[2]) in boundary && conflict(k)
            excluded[key] .= true
        elseif mark === :crease
            length(key) == 2 || conflict(k)
        else
            isempty(key) && conflict(k)
            length(key) == 1 && (required[only(key)] = true)
        end
    end
    for (k,key) in enumerate(shared)
        if length(key) == 2 && labels[same[k]] === :seam
            a,b = key
            required[a] && (excluded[b] = true)
            required[b] && (excluded[a] = true)
        end
        any(j -> required[j] && excluded[j],key) && conflict(k)
    end
    return labels,required,excluded
end

function add_labels!(labels,p,design,allow_interior)
    applicable(iterate,design) || throw(ArgumentError("expected a collection of side labels"))
    number = Dict(e=>i for (i,e) in enumerate(p.edges))
    for assignment in design
        assignment isa Pair || throw(ArgumentError("expected (i,j) => :crease or :seam"))
        key, mark = assignment
        key isa Tuple{Integer,Integer} && all(i -> !(i isa Bool) && 1 <= i <= length(p.vertex),key) ||
            throw(ArgumentError("expected a pair of input vertex numbers"))
        (mark === :crease || mark === :seam || allow_interior && mark === :interior) ||
            throw(ArgumentError("invalid label for $key"))
        edge = minmax(p.vertex[Int(key[1])],p.vertex[Int(key[2])])
        i = get(number,edge,0)
        i > 0 || throw(ArgumentError("no input side $key"))
        labels[i] in (:undecided,mark) || throw(ArgumentError("conflicting labels for $key"))
        labels[i] = mark
    end
    return labels
end

"""
    confirmed_segments(analysis::MeshAnalysis, design=(); exact_convex_boundary=false,
            constraints=(), radius=nothing, position_error=0, minimum_jump=0)

Return selected `edges` with their `sources` in the original coordinates.
Split only exactly collinear overlaps. Use no automatic estimates. Supply one `(i,j) => :crease` or `(i,j) => :seam`
per geometric side, in either endpoint order. Equal positions on used
vertices share one label. An unknown side, missing label, conflict,
or selected side with no segment raises an error.

Only for exact stored samples of one convex solid, set
`exact_convex_boundary=true` to fill labels proved by [`convex_chords`](@ref).
Here a physical label on a surface chord refers to that straight segment.
Pass known straight chord facts in `constraints`. These must hold on one
body. Supply a design label for each remaining undecided or interior
chord. Such a label alone does not assert the segment is on the boundary.
For instance, a curved crease can span endpoints of an interior chord.
To use physical normal bounds, pass `radius` and optionally
`position_error` and `minimum_jump` under the independent assumptions
of [`bounded_edges`](@ref). All labels must describe the same physical
sides. A remaining undecided side is an error even with bounds.
The caller remains responsible for the premise, design and field model.
"""
function confirmed_segments(a::MeshAnalysis, design=(); exact_convex_boundary::Bool=false,
                            constraints=(), radius=nothing, position_error=0, minimum_jump=0)
    return confirmed_selection(a,design,exact_convex_boundary,constraints,
                               radius,position_error,minimum_jump).segments
end

"""
    confirmed_mask(analysis::MeshAnalysis, design=(); exact_convex_boundary=false,
            constraints=(), radius=nothing, position_error=0, minimum_jump=0)

Require the complete, consistent labels of [`confirmed_segments`](@ref).
Return a `BitVector` in the order of `analysis.panels.edges`. A true
entry selects the corresponding side. This checks support and shared
segments before returning the mask. Use [`confirmed_segments`](@ref) to
retain the original coordinates. Passing the mask to [`ray_segments`](@ref)
applies the assembly's stitching and approximate subdivisions.
"""
function confirmed_mask(a::MeshAnalysis, design=(); exact_convex_boundary::Bool=false,
                            constraints=(), radius=nothing, position_error=0, minimum_jump=0)
    return confirmed_selection(a,design,exact_convex_boundary,constraints,
                               radius,position_error,minimum_jump).mask
end

function confirmed_selection(a,design,exact_convex_boundary,constraints,radius,error,minimum)
    standard_subnormals()
    p = a.panels
    labels = fill(:undecided,length(p.edges))
    c = nothing
    if !exact_convex_boundary && !(applicable(iterate,constraints) && isempty(constraints))
        throw(ArgumentError("straight chord constraints require exact_convex_boundary=true"))
    end
    if exact_convex_boundary
        c = convex_chords(a; exact_boundary=true,constraints)
        for (i,label) in enumerate(c.decision)
            label === :interior || (labels[i] = label)
        end
    end
    add_labels!(labels,p,design,false)
    if isnothing(radius)
        iszero(exact_limit(error,"position_error")) &&
            iszero(exact_limit(minimum,"minimum_jump")) ||
            throw(ArgumentError("position_error and minimum_jump require radius"))
    else
        bound_labels!(labels,a.points,p,radius,error,minimum)
    end
    missing = findfirst(==(:undecided),labels)
    isnothing(missing) || throw(ArgumentError("no confirmed label for $(p.edges[missing])"))
    mask = BitVector(labels .== :crease)
    if any(mask) && !all(mask)
        if !isnothing(c)
            for (i,j) in enumerate(c.same)
                mask[i] == mask[j] || throw(ArgumentError(
                    "conflicting labels along one hull edge at $(p.edges[i]) and $(p.edges[j])"))
            end
        end
        check_source_labels(a.points,p.edges,mask)
        if !exact_convex_boundary
            for group in selected_segments(a,trues(length(mask))).sources
                all(i -> mask[i] == mask[first(group)],group) ||
                    throw(ArgumentError("conflicting labels on a shared segment of sides $group"))
            end
        end
    end
    ray_segments(a,mask) # Check that every selected side has support.
    return (; mask, segments=original_segments(a,mask))
end

# Discarding a triangle can remove a source of conflicting labels from
# the stitched map. Check every original interval in its own coordinates.
function check_source_labels(X, edges, mask)
    sides = [(i,j,j) for (i,j) in edges]
    box_pairs(X,sides,0.0) do i,j
        mask[i] != mask[j] || return
        a,b = edges[i]
        c,d = edges[j]
        k = findfirst(h -> X[a][h] != X[b][h],1:3)
        l,r = minmax(X[a][k],X[b][k])
        u,v = minmax(X[c][k],X[d][k])
        max(l,u) < min(r,v) || return
        if !has_span(X[a],X[b],X[c]) && !has_span(X[a],X[b],X[d])
            throw(ArgumentError("conflicting labels on overlapping sides $(edges[i]) and $(edges[j])"))
        end
    end
    return
end

# Use only original coordinates and exact interval overlaps here.
# Approximate anchored splits can turn a thin triangle into one line.
function original_segments(a,mask)
    entries = Dict{NTuple{2,Int},Vector{Int}}(e => [i] for (i,e) in enumerate(a.panels.edges) if mask[i])
    pieces = split_ray_overlaps(entries,a.points; exact=true)
    edges = sort!(collect(keys(pieces)))
    sources = [sort!(unique!(pieces[e])) for e in edges]
    return (; edges,sources)
end

"""
    confirmed_intervals(analysis::MeshAnalysis, drawing) -> (edges, sources)

Select parts of sides from a drawing. Supply one `(i,j) => :crease`
or `(i,j) => :seam` per interval in [`facet_segments`](@ref), in
either endpoint order. Label the pieces of a split side individually.
The labels on repeated declarations must agree. A missing or unknown
interval, a conflict, or an unsupported selected parent raises an error.

The result keeps the original coordinates and the parent side numbers
of each selected interval. It uses no inferred labels. The drawing must
resolve each stored interval, including overlaps. Coincident physical
edges cannot have separate labels at the same stored interval.

For decisions on whole sides see [`confirmed_segments`](@ref).
"""
function confirmed_intervals(a::MeshAnalysis, drawing)
    standard_subnormals()
    parents = falses(length(a.panels.edges))
    layout = original_segments(a,trues(length(parents)))
    labels = fill(:undecided,length(layout.edges))
    maps = (; edges=layout.edges, vertex=a.panels.vertex)
    add_labels!(labels,maps,drawing,false)
    j = findfirst(==(:undecided),labels)
    isnothing(j) || throw(ArgumentError("no confirmed interval label for $(layout.edges[j])"))
    keep = findall(==(:crease),labels)
    for k in keep, i in layout.sources[k]
        parents[i] = true
    end
    # Check each selected parent for support. Return the original
    # drawing intervals, even if the estimated assembly moves a tip.
    ray_segments(a,parents)
    return (; edges=layout.edges[keep], sources=layout.sources[keep])
end
