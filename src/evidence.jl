# What the mesh shows about each of its edges, for any wavelength.

"""
    Evidence(points, triangles; settings=Settings())

What a triangle mesh shows about its edges, for any wavelength. Computing it takes nearly all of the
time. `decide(evidence, wavelength)` then gives the labels for one wavelength. The arguments are the
same as those of [`select_edges`](@ref).
"""
struct Evidence
    mesh::Surface
    roundoff::Vector{Float64}               # turn of an edge that the rounding of the numbers can cause
    flat::BitVector                         # edges that do not turn by more than that
    rows::Vector{NTuple{2,FirstRow}}        # the first rows on both sides
    hidden::Vector{Float64}                 # the largest crease that may hide at an edge, if the walls beside it are smooth
    distances::Vector{Float64}              # largest distance of a smooth wall from the facets at both ends of an edge
    curvatures::Vector{Float64}             # largest curvature that a smooth wall can have across the edge
    likely_curvatures::Vector{Float64}      # its most likely value, only used to give a reason
    creases::BitVector                      # creases of the simplest body
    excess::Vector{Float64}                 # turn that the walls of the simplest body leave at an edge
    errors::Vector{Float64}                 # and its error, zero if the edge is a crease in any case
    joints::Vector{Float64}                 # turn between the outer walls at a joint, NaN at all other edges
    joint_bends::Vector{Float64}            # the part of it that the bend of these walls explains
    gap_pairs::Vector{NTuple{2,Int}}       # paired open sides in working coordinates
    partial_contact::BitVector           # opposite cap found beside a crease but absent at its midpoint
    size::Float64                           # diameter of the body, never too small
    connection::Connection
    edges::Vector{NTuple{2,Int}}            # edges of the input
    sides_of_input::Vector{NTuple{3,Int}}   # edge of the input at each side of its triangles, 0 if there is none
    parts::Vector{NTuple{2,Int}}            # (edge of the input, edge of the mesh) for all parts of it
    settings::Settings
    resolution::Float64  # positional uncertainty in the working coordinates
    storage::Float64  # possible source rounding on an open panel
    power::Int    # coordinates in this workspace are scaled by 2^power
end

used_points(e::Evidence) = used_points(e.mesh.points, e.connection.used)

"The walls beside every edge. They end at the edges marked in `stops`."
struct Walls
    mesh::Surface
    stops::BitVector
    rows::Vector{NTuple{2,FirstRow}}
    views::Vector{NTuple{3,WallView}}       # from three neighborhoods, small to large
    patch::Patch
    fit::Fit
    settings::Settings
end
function Walls(mesh::Surface, stops, settings)
    n = length(mesh.edges)
    return Walls(mesh, stops, fill((NO_ROW, NO_ROW), n), fill((NO_VIEW, NO_VIEW, NO_VIEW), n),
        Patch(length(mesh.facets), settings.lateral), Fit(), settings)
end

function look_at_rows!(walls::Walls, edges)
    for e in edges
        walls.rows[e] = map(f -> first_row!(walls.patch, walls.mesh, e, f, walls.stops, walls.settings), walls.mesh.neighbors[e])
    end
end
view_sizes(settings) = (settings.view_facets ÷ 3, 7settings.view_facets ÷ 12, settings.view_facets)
function look_at_both_sides!(walls::Walls, edges)
    for e in edges
        walls.views[e] = views_both!(walls.patch, walls.fit, walls.mesh, e, walls.stops, view_sizes(walls.settings), walls.settings)
    end
end

function first_rows(mesh,inner,settings)
    # The proofs. Walls end at steep edges and where no smooth wall explains the turn. Each new one can
    # change the first rows nearby.
    walls = Walls(mesh, steep_creases(mesh, inner, settings), settings)
    look_at_rows!(walls, inner)
    while true
        found = [e for e in inner if !walls.stops[e] && is_unexplained(mesh, walls.rows, e; allowance=ALLOWANCE)]
        isempty(found) && break
        walls.stops[found] .= true
        look_at_rows!(walls, edges_near(mesh, found, settings))
    end
    return walls
end

# A Float32 subnormal is on a uniform grid. An exact translation of
# widened samples can change the grid origin while preserving every
# interval. Require each difference to the minimum to be exact before
# checking the spacing. A high-precision input between grid points
# does not qualify merely because its bounding box is small.
function shifted_single_grid(points)
    lo = reduce((p,q) -> min.(p,q), points)
    for p in points, k in 1:3
        x, o = p[k], lo[k]
        d = x-o
        exact = abs(x)>=abs(o) ? (d-x)==-o : (d+o)==x
        exact && isinteger(ldexp(d,149)) || return false
    end
    return true
end

# Scale before computing the radius. A vertex can have finite
# components and a norm greater than the largest floating-point number.
function relative_single_step(source)
    u = Float64(eps(Float32))
    return maximum(p -> hypot(u*p[1],u*p[2],u*p[3]),source)
end

# Match copies in the varying coordinates. A common offset of a
# planar patch can exceed every length in a six-digit drawing.
# In binary data an offset can erase a real displacement. Preserve
# this uncertainty separately, even for a now-constant coordinate.
function source_precision(source)
    varying = ntuple(k -> any(x -> x[k] != first(source)[k], source), 3)
    coordinates = (ifelse.(varying,x,0.0) for x in source)
    magnitude = largest_coordinate(coordinates)
    unit = printed_unit(coordinates,magnitude)
    largest = largest_coordinate(source)
    # One altered coordinate, or a rotation after the export, can
    # obscure a binary grid. The single-precision relative error
    # times the norm is invariant under rotations and changes of unit.
    # A consistent decimal export can have a distant fixed origin.
    decimal = unit>0 && !in_single_precision(coordinates) && printed_unit(source,largest)>0
    tiny = largest < floatmin(Float32) && shifted_single_grid(source)
    floor = tiny ? Float64(eps(0f0)) : eps(largest)
    step = decimal ? 0.0 : max(floor,relative_single_step(source))
    return unit,eps(magnitude),step
end

# An exact shift can hide a single-precision grid or inflate its
# apparent error. Use the centered scale only if every difference
# from the box center is exact and representable in single precision.
# A real export at the original offset must still fit the bound.
function position_error(points)
    largest = largest_coordinate(points)
    unit = printed_unit(points,largest)
    unit>0 && return sqrt(3)*unit
    single = in_single_precision(points)
    floor = single ? Float64(eps(Float32(largest)))/2 : 4eps(largest)
    nominal = single ? max(floor,2eps(Float32)*largest) : floor
    lo = reduce((p,q) -> min.(p,q),points)
    hi = reduce((p,q) -> max.(p,q),points)
    centered = eps(Float32)*maximum(hi-lo)
    isfinite(centered) && centered>=floor || return sqrt(3)*nominal
    center = (lo+hi)/2
    function exact(x,o)
        d = x-o
        # FastTwoSum with the larger operand first.
        residual = abs(x)>=abs(o) ? (d-x)==-o : (d+o)==x
        return residual && Float64(Float32(d))==d
    end
    for p in points, k in 1:3
        exact(p[k],center[k]) || return sqrt(3)*nominal
    end
    return sqrt(3)*centered
end

function collect_evidence(points::Vector{Vec3}, triangles::Vector{Triangle}, settings::Settings; supplied=0.0, storage=0.0, prefer_parallel=true, source=points, aperture=nothing, ray_junctions=nothing)
    # A zero-area face cannot set the working scale of the other faces.
    # Keep its original index for the side map and hole checks in connect.
    # The largest coordinate is at least half the span of every face.
    # Thus 8√3 ulps of that coordinate are at least 2√3 eps of the span.
    valid_faces = [has_span(points[a],points[b],points[c]) &&
                   resolves_height(points[a],points[b],points[c],2sqrt(3)*eps()) for (a,b,c) in triangles]
    any(valid_faces) || throw(ArgumentError("no triangle has resolvable area"))
    used = used_indices(points, view(triangles, findall(valid_faces)))
    coordinates = used_points(points, used)
    # Areas, products of normals and least-squares moments can underflow
    # even though every individual length is representable. Change units
    # before the first subtraction. An unused vertex must neither determine
    # the exponent nor overflow during the conversion.
    original = coordinates
    magnitude = largest_coordinate(coordinates)
    power = iszero(magnitude) ? 0 : -exponent(magnitude)
    extent = maximum(i -> maximum(x -> x[i], coordinates) - minimum(x -> x[i], coordinates), 1:3)
    if 2sqrt(3) * 2.0^-23 * magnitude >= extent
        # A nominal single-precision rounding radius can cover the whole
        # object when a coordinate has a large common offset.
        local_points, power = local_frame(coordinates)
        points = copy(points)
        coordinates = used_points(points, used)
        copyto!(coordinates, local_points)
    elseif abs(power) > 48
        points = copy(points)
        coordinates = used_points(points, used)
        for i in eachindex(coordinates)
            coordinates[i] = ldexp.(coordinates[i], power)
        end
    else
        power = 0
    end
    mesh, connection, across = connect(points, triangles, 4sqrt(3) * eps(largest_coordinate(coordinates)),
                                       ALLOWANCE * settings.steepest_turn, used; supplied, valid_faces, prefer_parallel, source, aperture, ray_junctions, straight=settings.straight)
    n = length(mesh.edges)
    inner = [e for e in 1:n if is_inner(mesh, e)]
    sensitivities = [is_inner(mesh, e) ? sensitivity(mesh, e) : 0.0 for e in 1:n]
    # The positions are known up to the rounding of the numbers and up to the distance of joined copies.
    # A caller that already measured the precision before changing the
    # frame supplies it in these units. Testing the shifted coordinates
    # for Float32 a second time makes that estimate depend on rotation.
    resolution = supplied > 0 ? supplied : position_error(coordinates)
    # The whole displacement of a bent wall can disappear when it is
    # saved far from the origin. Include even a now-constant axis.
    # Limit the positional tolerance to one box width on each axis.
    # Keep the full uncertainty when testing the turn of an edge.
    stored = 0.0
    if iszero(supplied) && coordinates !== original
        single = in_single_precision(original) ||
                 (magnitude < floatmin(Float32) && shifted_single_grid(original))
        step = single ? Float64(eps(Float32(magnitude))) : eps(magnitude)
        unit = printed_unit(original,magnitude)
        stored = sqrt(3)*max(ldexp(step,power-1),ldexp(unit,power))
        resolution = max(resolution,min(stored,sqrt(3)*largest_coordinate(coordinates)))
    end
    joined = maximum(norm(x - points[v]) for (x, v) in zip(points, connection.vertex))
    rounding = max(resolution, joined, min(stored,floatmax()))
    roundoff = rounding .* sensitivities .+ 1e-9
    flat = BitVector([is_inner(mesh, e) && abs(mesh.turns[e]) <= roundoff[e] for e in 1:n])

    walls = first_rows(mesh,inner,settings)
    look_at_both_sides!(walls, inner)
    hidden = [is_inner(mesh, e) ? hidden_crease(walls, e) : Inf for e in 1:n]
    distances = distances_from_wall(walls)
    curvatures = [largest_curvature(walls.views[e], settings) for e in 1:n]
    likely_curvatures = [clearest(walls.views[e]).curvature for e in 1:n]
    rows = copy(walls.rows)

    # The simplest body, and the walls that meet at joints. The points can have errors of their own.
    excess, errors = simplest_body!(walls, inner, flat, point_errors(walls, inner) .* sensitivities)
    # Its walls end at more edges, for example around a facet that cuts across a rim. They must be as near to the facets.
    distances = max.(distances, distances_from_wall(walls))
    curvatures = max.(curvatures, [largest_curvature(walls.views[e], settings) for e in 1:n])
    joints, joint_bends, partial_contact = turns_at_joints(walls, across, copy_radii(coordinates,supplied)[1]; paired_borders=supplied>0)
    surface_points = mesh.points[sort!(unique(v for t in mesh.facets for v in t))]
    # Use the original export for a turn check only. Inflating the
    # distance for merging copies can remove real openings. A closed
    # shell has other walls to compare and uses the plate checks.
    if !any(pair -> iszero(last(pair)),mesh.neighbors)
        storage = 0.
    elseif iszero(supplied)
        step = last(source_precision(original))
        storage = sqrt(3)*ldexp(step,power-1)
    end
    diameter = enclosing_diameter(surface_points)
    # A remote origin or a subnormal grid needs the extra check.
    # The local model already handles the usual single-precision scale.
    storage <= sqrt(3)*eps(Float32)*diameter && (storage = 0.)
    return Evidence(mesh, roundoff, flat, rows, hidden, distances, curvatures, likely_curvatures, walls.stops, excess, errors, joints, joint_bends, across, partial_contact,
        diameter, connection, edges_of_input(triangles, mesh, connection)..., settings, resolution, storage, power)
end

"""
The edges of the input, the edge at each side of its triangles, and the edges of the mesh that each
one consists of. A vertex stands for all of its copies.
"""
function edges_of_input(triangles, mesh::Surface, connection::Connection)
    number = Dict{NTuple{2,Int},Int}()
    edges = NTuple{2,Int}[]
    parts = NTuple{2,Int}[]
    foreach(x -> sizehint!(x, length(mesh.edges)), (number, edges, parts))
    ends(f, s) = (connection.vertex[triangles[f][s]], connection.vertex[triangles[f][next_side(s)]])
    belongs_to = zeros(Int, length(mesh.edges))
    for f in eachindex(mesh.facets), s in 1:3
        side = connection.side[f][s]
        side == 0 && continue
        e = ends(connection.facet[f], side)
        i = get!(number, minmax(e...), length(edges) + 1)
        i > length(edges) && push!(edges, e)
        # The two facets of an edge can see it as parts of different sides, if one of them was
        # divided.
        j = mesh.facet_edges[f][s]
        belongs_to[j] == i || push!(parts, (i, j))
        belongs_to[j] == 0 && (belongs_to[j] = i)
    end
    sides = [ntuple(s -> get(number, minmax(ends(f, s)...), 0), 3) for f in eachindex(triangles)]
    return edges, sides, parts
end

"Edges whose search may meet one of the edges in `changed`: those within a few facets."
function edges_near(mesh::Surface, changed, settings)
    reach = ceil(Int, sqrt(settings.view_facets)) + 1
    level = fill(typemax(Int), length(mesh.facets))
    queue = Int[]
    for e in changed, f in mesh.neighbors[e]
        level[f] > 0 || continue
        level[f] = 0
        push!(queue, f)
    end
    head = 1
    while head <= length(queue)
        f = queue[head]
        head += 1
        level[f] < reach || continue
        for e in mesh.facet_edges[f], g in mesh.neighbors[e]
            g > 0 && level[g] > level[f] + 1 || continue
            level[g] = level[f] + 1
            push!(queue, g)
        end
    end
    near(e) = minimum(f -> level[f], mesh.neighbors[e]) < typemax(Int)
    return [e for e in eachindex(mesh.edges) if is_inner(mesh, e) && near(e)]
end

"""
Edges that turn by at least as much as a smooth wall can bend from one facet to the next. They are creases of the
simplest body. There is one exception. Long and thin facets on a round wall can lean, and then they turn
at their edges by much more than the wall bends. The facets at an edge lean if the wall that the neighbors show explains the
turn, but bends by less than a third of it. The majority of the steep edges nearby decides.
"""
function steep_creases(mesh::Surface, inner, settings)
    n = length(mesh.edges)
    steep = falses(n)
    leaning = falses(n)
    none = falses(n)
    patch, fit = Patch(length(mesh.facets), settings.lateral), Fit()
    for e in inner
        turn = abs(mesh.turns[e])
        steep[e] = turn > settings.steepest_turn * (1 - 1e-6)
        steep[e] || continue
        v = views_both!(patch, fit, mesh, e, none, (settings.view_facets,), settings)[1]
        excess, error = excess_and_error(v, settings)
        bend = v.curvature * sum(f -> height_over(mesh, f, e), mesh.neighbors[e]) / 2
        leaning[e] = max(abs(excess) + error, bend) < turn / SIMILAR
    end
    any(leaning) || return steep
    seen = zeros(Int, length(mesh.facets))
    creases = copy(steep)
    for e in findall(steep)
        around = filter(j -> steep[j], push!(edges_around(mesh, e, 2, seen, e), e))
        creases[e] = 2count(j -> leaning[j], around) <= length(around)
    end
    return creases
end

"""
How far the points may lie beside the exact surface, from the turns alone. Errors of the coordinates bend
every edge at random. If they are normal, a tenth of the edges has an excess of less than 0.126 standard deviations.
The result stands for 4.5 standard deviations. A misfit of the walls only makes it larger. The turn itself bounds the error
at an edge of a flat wall. The value number `k` of a sample has the relative standard error `1/sqrt(k)`. Two of
them are added.
"""
function point_errors(walls::Walls, inner)
    mesh = walls.mesh
    shifts = [min(abs(walls.views[e][3].excess), abs(mesh.turns[e])) / sensitivity(mesh, e) for e in inner if !walls.stops[e]]
    k = max(length(shifts) ÷ 10, 1)
    return isempty(shifts) ? 0.0 : 4.5 / 0.126 * (1 + 2 / sqrt(k)) * partialsort!(shifts, k)
end

"""
Does `e` turn by more than smooth walls on both sides can cause? Then there is a crease at `e` or beside it
within its facets. The `allowance` is on the side of a wall.
"""
is_unexplained(mesh::Surface, rows, e; allowance=1.0) =
    abs(mesh.turns[e]) > allowance * (rows[e][1].bound + rows[e][2].bound) + 1e-9

"""
The largest crease that may hide at `e`, if the walls beside it are smooth. If the first rows on both
sides are flat, it is what they and the turn of the edge permit. Otherwise it is the excess over one
smooth wall for both sides, plus its error. One of the three walls can fit by accident, so two of them must
show that the crease is small, and the third must not contradict them.
"""
function hidden_crease(walls::Walls, e)
    turn = abs(walls.mesh.turns[e])
    readings = [excess_and_error(v, walls.settings) for v in walls.views[e] if v.used > 0]
    isempty(readings) && return turn
    bounds = sort!([abs(readings[i][1]) + error_among(readings, i) for i in eachindex(readings)])
    return min(turn + walls.rows[e][1].bound + walls.rows[e][2].bound, bounds[min(2, end)])
end

"""
For each edge the largest distance between a smooth wall and the facets that touch one of its ends. Up
to nine views show the wall at a facet, three at each of its edges. Each value is raised by the misfit of
the view. The median of the values counts, and `settings.spreads` times the median of their distances from it is
added as its error. If there is no view, the wall is not known, and the distance is infinite.
"""
function distances_from_wall(walls::Walls)
    mesh = walls.mesh
    seen = zeros(9, length(mesh.facets))
    number = zeros(Int, length(mesh.facets))
    for e in eachindex(mesh.edges), v in walls.views[e]
        is_inner(mesh, e) && !walls.stops[e] && v.used > 0 || continue
        for (f, d) in zip(mesh.neighbors[e], v.distances)
            seen[number[f]+=1, f] = misfit_factor(v, walls.settings) * d
        end
    end
    at_vertex = zeros(length(mesh.points))
    for (f, t) in enumerate(mesh.facets)
        distance = Inf
        if number[f] > 0
            values = view(seen, 1:number[f], f)
            middle = upper_median(values)
            values .= abs.(values .- middle)
            distance = middle + walls.settings.spreads * upper_median(values)
        end
        for v in t
            at_vertex[v] = max(at_vertex[v], distance)
        end
    end
    return [max(at_vertex[a], at_vertex[b]) for (a, b) in mesh.edges]
end
