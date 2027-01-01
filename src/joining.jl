# Which facets belong together?
#
# A mesh can share its vertices. It can also hold three vertices of its own for every facet, as
# every STL file does, or copies of the vertices along the borders of surfaces that were meshed one
# by one. So the numbers of the vertices do not show the connections. What counts is which sides of
# the facets belong together. Sides with the same two vertices are paired first. Only the sides that
# remain open are compared by position. A vertex is then what the paired sides connect, and two
# boxes that touch in a face, an edge or a corner stay two boxes.
#
# Side `s` of facet `f` has the number `side_number(f, s)`.
@inline side_number(f, s) = 3f - 3 + s
@inline facet_of(side) = (side + 2) ÷ 3
@inline position_of(side) = mod1(side, 3)

"Start, end and opposite corner of a side."
function side_corners(facets, side)
    t = facets[facet_of(side)]
    s = position_of(side)
    return t[s], t[next_side(s)], t[next_side(next_side(s))]
end

"Partner of each side by the numbers of its vertices, or 0 if a side has none or more than one."
function pair_by_number(facets::Vector{Triangle})
    mate = zeros(Int, 3length(facets))
    first_with = Dict{NTuple{2,Int},Int}()
    sizehint!(first_with, 2length(facets))
    for f in eachindex(facets), s in 1:3
        side = side_number(f, s)
        ends = minmax(facets[f][s], facets[f][next_side(s)])
        other = get!(first_with, ends, side)
        (other == side || other < 0) && continue
        if mate[other] == 0
            mate[other] = side
            mate[side] = other
        else                                                # a third facet: none of them has a partner
            mate[mate[other]] = 0
            mate[other] = 0
            first_with[ends] = -other
        end
    end
    return mate
end

# Parsing a decimal and rounding a binary number to that many digits
# can give adjacent values. Count significant digits in the shortest
# decimal representation that reproduces the *same* binary number.
function text_digits(values)
    digits, used = 0, 0
    for x in values
        mantissa = first(split(string(x),'e'; limit=2))
        n = length(strip(==('0'),replace(mantissa,"."=>"")))
        n > 7 && return 0
        if n > digits
            digits, used = n, 0
        end
        used += n == digits
    end
    return digits >= 6 && 4used >= 3length(values) ? digits : 0
end

"""
Unit of the last digit of the largest coordinate, if the numbers were printed with six or seven digits, or
zero. Few digits alone do not show that numbers were rounded. Of rounded numbers nine tenths use the last
digit, so at least three quarters must do it.
"""
function printed_unit(points, largest)
    values = unique(abs(c) for x in points for c in x if c != 0)
    digits = 0
    for n in 6:7
        all(c -> round(c; sigdigits=n) == c, values) || continue
        use_all = count(c -> round(c; sigdigits=n-1) != c, values)
        4use_all >= 3length(values) && (digits = n)
        break
    end
    # Each interpretation must cover every value on its own. Keep
    # the larger uncertainty if both exports could give these data.
    if digits != 6
        parsed = text_digits(values)
        parsed > 0 && (digits = parsed)
    end
    (iszero(digits) || iszero(largest)) && return 0.0
    # The nearest subnormal to e.g. 1e-316 is a little smaller than
    # that power of ten. Flooring its logarithm drops a whole digit.
    power = issubnormal(largest) ? parse(Int,last(split(string(largest),'e'))) : floor(log10(largest))
    return 10.0^(power + 1 - digits)
end
largest_coordinate(points) = maximum(x -> maximum(abs, x), points)
in_single_precision(points) = all(x -> all(c -> Float64(Float32(c)) == c, x), points)

"How far the rounding of the numbers can move a point: a few units in the last place of the number format."
function rounding_error(points)
    largest = largest_coordinate(points)
    unit = printed_unit(points, largest)
    unit > 0 && return sqrt(3) * unit
    return in_single_precision(points) ? 2sqrt(3) * 2.0^-23 * largest : 4sqrt(3) * eps(largest)
end

"""
Distances up to which two points can be copies of one, the largest first. They are the rounding
errors of the usual number formats, in all three coordinates and for the largest coordinate: two
units in the last place of single and of double precision, and one unit of the last digit if the
numbers were printed with six or seven digits.

If the numbers are not in single precision, a body far from the origin would get a large radius
without a reason. The radius is then at most a millionth of the size of the body, the usual
tolerance of CAD programs.
"""
function copy_radii(points, supplied=0.0)
    largest = largest_coordinate(points)
    extent = maximum(i -> maximum(x -> x[i], points) - minimum(x -> x[i], points), 1:3)
    # The assembly method already accounted for decimal export and
    # for single precision in a frame independent of the box corners.
    # Retain a tighter radius for copies that agree to roundoff.
    supplied > 0 && return [supplied, min(supplied,2sqrt(3)*eps(largest))]
    single = 2sqrt(3) * 2.0^-23 * largest
    radii = [in_single_precision(points) ? single : min(single, 1e-6extent), 2sqrt(3) * 2.0^-52 * largest]
    unit = printed_unit(points, largest)
    unit > 0 && push!(radii, sqrt(3) * unit)
    return sort!(radii; rev=true)
end

# Halve each path on lookup. Descending vertex numbers otherwise create
# a long chain that every face in the component has to traverse.
function find_root(parent, i)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end
function unite!(parent, i, j)
    a, b = find_root(parent, i), find_root(parent, j)
    a == b || (parent[max(a, b)] = min(a, b))
    return nothing
end

@inline cell_of(x, size) = (floor(Int, x[1] / size), floor(Int, x[2] / size), floor(Int, x[3] / size))
const NEIGHBOR_CELLS = [(i, j, k) for i in -1:1 for j in -1:1 for k in -1:1]

"""
For each vertex the first of its copies among the vertices `candidates`, and the number of points
that could not be assigned. All points of a group must lie within the radius of one another, and no
facet may lose a side. A chain, in which `a` is near `b` and `b` near `c` but `a` not near `c`, is
therefore not joined. It is tried again with the next smaller radius.
"""
function find_copies(points, facets, candidates, radii, refused_sites=Int[])
    first_copy = collect(1:length(points))
    same = Dict{Vec3,Int}()
    left = Int[]
    for v in candidates
        first_copy[v] = get!(same, points[v] .+ 0.0, v)             # + 0.0 makes -0.0 and 0.0 equal
        first_copy[v] == v && push!(left, v)
    end
    # A weld can flatten a thin face even when all three indices remain
    # distinct. If every displacement is below one quarter of the least
    # height h, the change in the area vector is at most 3Lh/4 + 3h²/16,
    # less than its length Lh (L is the longest side).
    motion = fill(Inf, length(points))
    for t in facets
        limit = norm(area_vector(points, t)) / (4longest_side(points, t))
        for i in t
            v = first_copy[i]
            motion[v] = min(motion[v], limit)
        end
    end
    parent = collect(1:length(points))
    cells = Dict{NTuple{3,Int},Vector{Int}}()
    groups = Dict{Int,Vector{Int}}()
    refused = 0
    for (level, radius) in enumerate(radii)
        isempty(left) && break
        empty!(cells)
        empty!(groups)
        for v in left
            push!(get!(Vector{Int}, cells, cell_of(points[v], radius)), v)
            parent[v] = v
        end
        for v in left
            c = cell_of(points[v], radius)
            for d in NEIGHBOR_CELLS, w in get(cells, c .+ d, ())
                w > v && norm(points[w] - points[v]) <= radius && unite!(parent, v, w)
            end
        end
        for v in left
            push!(get!(Vector{Int}, groups, find_root(parent, v)), v)
        end
        collapsed = Set{Int}()                                      # groups that hold both ends of a side
        active = Set(left)
        for t in facets, s in 1:3
            a, b = first_copy[t[s]], first_copy[t[next_side(s)]]
            a in active && b in active && a != b || continue
            find_root(parent, a) == find_root(parent, b) && push!(collapsed, find_root(parent, a))
        end
        later = Int[]
        for (g, group) in groups
            length(group) == 1 && continue
            # The extent is a quick test. It rules out most chains before all pairs are compared.
            extent = maximum(i -> maximum(v -> points[v][i], group) - minimum(v -> points[v][i], group), 1:3)
            limit = min(radius, minimum(v -> motion[v], group))
            if g in collapsed || extent > limit ||
               any(v -> any(w -> norm(points[v] - points[w]) > limit, group), group)
                append!(later, group)
            else
                m = minimum(group)
                for v in group
                    first_copy[v] = m
                end
            end
        end
        if level==1
            append!(refused_sites,later)
            refused = length(later)
        end
        left = later
    end
    for v in candidates
        first_copy[v] = first_copy[first_copy[v]]
    end
    return first_copy, refused
end

"The vertices `open_vertices` and all others that lie within the radius of one of them."
function with_neighbors(points, facets, open_vertices, radius)
    cells = Dict{NTuple{3,Int},Vector{Int}}()
    for v in open_vertices
        push!(get!(Vector{Int}, cells, cell_of(points[v], radius)), v)
    end
    known = falses(length(points))
    known[open_vertices] .= true
    found = copy(open_vertices)
    for t in facets, v in t
        known[v] && continue
        known[v] = true
        c = cell_of(points[v], radius)
        near(d) = any(w -> norm(points[w] - points[v]) <= radius, get(cells, c .+ d, ()))
        any(near, NEIGHBOR_CELLS) && push!(found, v)
    end
    return found
end

"""
Hanging vertices: the vertices of neighbors that lie on an open side, up to the rounding error
`radius`, in their order. They are found by a walk along open sides that leads from one end to the
other, or, if two borders are divided in different ways, as points on the line. Points on the line
that are nearer to each other than `SMALL_PART` of the side could also be copies. Such a side stays
open. If the points lie beside the line, as on a curved border, there is a gap (see `find_gaps`).

`open_sides` maps the number of each open side to its two vertices.
"""
function hanging_vertices(points, open_sides, radius, extra=nothing)
    found = Dict{Int,Vector{Int}}()
    linked = Dict{Int,Vector{Int}}()                                # open sides at each vertex, by their other end
    for (a, b) in values(open_sides)
        push!(get!(Vector{Int}, linked, a), b)
        push!(get!(Vector{Int}, linked, b), a)
    end
    for (side, (a, b)) in open_sides
        line = walk_along(points, linked, a, b, radius)
        isempty(line) || (found[side] = line)
    end
    rest = [side for side in keys(open_sides) if !haskey(found, side)]
    isempty(rest) && return found

    lengths = sort!([norm(points[b] - points[a]) for (a, b) in values(open_sides)])
    size = lengths[(length(lengths)+1)÷2]
    cells = Dict{NTuple{3,Int},Vector{Int}}()
    for v in keys(linked)
        push!(get!(Vector{Int}, cells, cell_of(points[v], size)), v)
    end
    on_line = Dict{Int,Vector{Int}}()
    for side in rest
        a, b = open_sides[side]
        l = norm(points[b] - points[a])
        d = (points[b] - points[a]) / l
        lo = cell_of(min.(points[a], points[b]) .- radius, size)
        hi = cell_of(max.(points[a], points[b]) .+ radius, size)
        hits = Tuple{Float64,Int}[]
        function inspect(v)
            t = dot(points[v] - points[a], d)
            v != a && v != b && radius < t < l - radius || return
            norm(points[v] - points[a] - t * d) <= radius && push!(hits, (t, v))
        end
        # Check the sparse list if the box of a long diagonal spans
        # many empty cells. Integer products of cell counts can overflow.
        if prod(Float64.(hi .- lo .+ 1)) > length(linked)
            foreach(inspect, keys(linked))
        else
            for i in lo[1]:hi[1], j in lo[2]:hi[2], k in lo[3]:hi[3]
                foreach(inspect, get(cells, (i, j, k), ()))
            end
        end
        sort!(hits)
        places = [0.0; first.(hits); l]
        too_close = any(i -> places[i+1] - places[i] < SMALL_PART * l, 1:length(places)-1)
        on_line[side] = too_close ? Int[] : last.(hits)
    end
    # A side is divided only if one of its parts then finds a partner.
    parts(a, line, b) = (w = [a; line; b]; [minmax(w[i], w[i+1]) for i in 1:length(w)-1])
    # A matching piece may itself come from a proposed division.
    # Count original endpoints on this piece separately. Otherwise
    # two offset runs with different subdivisions anchor each other.
    times = Dict{NTuple{2,Int},NTuple{3,Int}}()
    for (side, line) in on_line
        a,b = open_sides[side]
        for part in parts(a,line,b)
            n,l,r = get(times, part, (0,0,0))
            times[part] = (n+1,l+(first(part) in (a,b)),r+(last(part) in (a,b)))
        end
    end
    anchored(v,span) = times[span][v==first(span) ? 2 : 3] > 1
    for (side, line) in on_line
        isempty(line) && continue
        a,b = open_sides[side]
        spans = parts(a,line,b)
        any(part -> first(times[part]) > 1, spans) || continue
        # A split entirely inside this border has neither end to
        # anchor the other patch. The export radius can cover both
        # lips of a real slit. Require collinearity to arithmetic
        # precision here and leave offset rims to the gap test.
        if !anchored(a,first(spans)) && !anchored(b,last(spans))
            if any(v -> has_span(points[a],points[b],points[v]) &&
                        !ray_line(points[a],points[b],points[v]),line)
                isnothing(extra) || (extra[side] = line)
                continue
            end
        end
        found[side] = line
    end
    return found
end

"""
Vertices on the way from `a` to `b` along other open sides, if all of them lie on the line.
Otherwise none.
"""
function walk_along(points, linked, a, b, radius)
    l = norm(points[b] - points[a])
    d = (points[b] - points[a]) / l
    here = a
    place = 0.0
    line = Int[]
    # The projected position strictly increases at every accepted vertex.
    # A finite path therefore ends even on a highly subdivided boundary.
    while true
        best = 0
        straightest = 0.7
        for n in linked[here]
            (n == a || here == a && n == b) && continue
            step = points[n] - points[here]
            cosine = dot(step, d) / norm(step)
            cosine > straightest && ((best, straightest) = (n, cosine))
        end
        best == 0 && return Int[]
        best == b && return line
        t = dot(points[best] - points[a], d)
        place < t < l && norm(points[best] - points[a] - t * d) <= radius || return Int[]
        push!(line, best)
        here = best
        place = t
    end
end

"""
Pairs of facets around an edge that belongs to more than two. Seen along the edge from `a` to `b`,
the facets of solid bodies enter and leave the material in turn, and the two facets around the same
piece of material belong together. Of facets back to back, the one that leaves comes first, so that
they are not paired with each other. Returns nothing if the facets do not alternate, as at a fin or
where sheets cross.

`sides` holds for each facet the number of its side, its opposite corner, and whether it passes the
edge from `a` to `b`.
"""
function pairs_around_edge(points, a, b, sides, radius)
    isodd(length(sides)) && return nothing
    axis = normalize(points[b] - points[a])
    u = normalize(cross(axis, abs(axis[1]) < 0.6 ? Vec3(1, 0, 0) : Vec3(0, 1, 0)))
    v = cross(axis, u)
    around = map(sides) do (side, corner, along)
        w = points[corner] - points[a]
        x, y = dot(w, u), dot(w, v)
        (atan(y, x), along, side, 2radius / hypot(x, y))            # angle, sense, side, error of the angle
    end
    sort!(around; by=x -> (x[1], !x[2]))
    n = length(around)
    back_to_back(x, y) = abs(rem2pi(x[1] - y[1], RoundNearest)) <= x[4] + y[4] + 1e-9
    for i in 1:n
        j = mod1(i + 1, n)
        if back_to_back(around[i], around[j]) && !around[i][2] && around[j][2]
            around[i], around[j] = around[j], around[i]
        end
    end
    all(i -> around[i][2] != around[mod1(i + 1, n)][2], 1:n) || return nothing
    return [(around[i][3], around[mod1(i + 1, n)][3]) for i in 1:n if !around[i][2]]
end

"""
Open sides with a gap to another open side, where the mesh does not say whether the wall goes on: an
accident of the mesh, two different divisions of one border, or a narrow slot. A mesh resolves a
slot only if it is at least as wide as the facets beside it. So a gap in the wall counts if it is
narrower than these facets. In any other direction it counts below `SMALL_PART` of their size plus
the height of the arc of a curved border over its chord. If the two walls would turn by more than
`steepest` where they are joined, the edge is a crease with or without the gap.

`vertex` numbers the vertices, with a number for each surface that ends at a point. Returns for each such side
the nearest side beyond the gap.
"""
function find_gaps(points, facets, open_sides, vertex, steepest; prefer_parallel=true)
    found = Dict{Int,Int}()
    width = Dict{Int,Float64}()
    length(open_sides) < 2 && return found
    # The safety margin on a user's angle can carry it past a half
    # turn. Beyond pi the cosine reverses and the half-angle tangent
    # changes sign. Compare directions on the physical interval.
    limit = min(steepest, Float64(pi))
    turn_between(u, v) = atan(norm(cross(u, v)), -dot(u, v))
    corners = Dict(c => map(v -> points[v], side_corners(facets, c)) for c in open_sides)
    directions = Dict{Int,Vector{Vec3}}()                           # of the open sides at each vertex, away from it
    for c in open_sides
        a, b, _ = side_corners(facets, c)
        u = normalize(points[b] - points[a])
        push!(get!(Vector{Vec3}, directions, vertex[a]), u)
        push!(get!(Vector{Vec3}, directions, vertex[b]), -u)
    end
    function border_turn(v)
        d = directions[vertex[v]]
        length(d) == 2 || return 0.0
        turn = turn_between(d[1], d[2])
        return turn <= limit ? turn : 0.0                        # a larger one is a corner of the border
    end
    across(x, t) = x - dot(x, t) * t
    side_length(c) = norm(corners[c][2] - corners[c][1])
    inward = Dict(c => (q = corners[c]; across(q[3] - q[1], normalize(q[2] - q[1]))) for c in open_sides)
    facet_size = Dict(c => min(side_length(c), norm(inward[c])) for c in open_sides)
    arc_height = Dict(map(open_sides) do c
        a, b, _ = side_corners(facets, c)
        c => 1.1side_length(c) * tan(max(border_turn(a), border_turn(b)) / 4) / 2
    end)

    lengths = sort!([side_length(c) for c in open_sides])
    size = lengths[(length(lengths)+1)÷2]
    cells = Dict{NTuple{3,Int},Vector{Int}}()
    large = Int[]
    for c in open_sides
        p, q, _ = corners[c]
        reach = max(facet_size[c], arc_height[c])
        lo = cell_of(min.(p, q) .- reach, size)
        hi = cell_of(max.(p, q) .+ reach, size)
        if prod(Float64.(hi .- lo .+ 1)) > 10_000
            push!(large, c)
            continue
        end
        for i in lo[1]:hi[1], j in lo[2]:hi[2], k in lo[3]:hi[3]
            push!(get!(Vector{Int}, cells, (i, j, k)), c)
        end
    end

    "Width of the gap between the sides `c` and `d` if they overlap by half of the shorter one and the gap counts, or `Inf`."
    function beside(c, d)
        p, q, _ = corners[c]
        a, b, _ = corners[d]
        l = norm(q - p)
        t = (q - p) / l
        s, e = dot(a - p, t), dot(b - p, t)                         # both ends of d along c
        abs(e - s) > 1e-9l || return Inf
        lo, hi = max(0.0, min(s, e)), min(l, max(s, e))
        hi - lo >= (1 - TIE) * min(l, norm(b - a)) / 2 || return Inf
        u = normalize(inward[c])
        v = across(inward[d], t)
        norm(v) > 0 || return Inf
        v = normalize(v)
        turn_between(u, v) < limit || return Inf
        size = min(facet_size[c], facet_size[d]) * (1 + TIE)
        gaps = map(z -> across(a + (z - s) / (e - s) * (b - a) - (p + z * t), t), (lo, hi))         # from c to d
        # Two borders can be the opposite ends of the same short sheet.
        # The inwards directions then point at each other through rows
        # of material. Sag of a coarse border in its own plane cannot
        # justify counting this width as an open slit.
        if all(gap -> min(dot(gap,u), -dot(gap,v)) > max(size,0.99norm(gap)), gaps)
            return Inf
        end
        slack = SMALL_PART * size + max(arc_height[c], arc_height[d])
        # Does the gap lead out of the facet, in a direction in which a smooth wall can go on?
        function ahead(gap, u)
            out = -dot(gap, u)
            -slack <= out <= size || return false
            drift = norm(gap + out * u) - slack
            return drift <= 0 || (out > TIE * norm(gap) && atan(drift, out) <= limit / 2)
        end
        # Two small projections can describe arbitrarily distant
        # parallel strips. Check the actual width at both ends.
        span = maximum(norm, gaps)
        span <= max(size, slack) || return Inf
        return all(gap -> norm(gap) <= slack || ahead(gap, u) && ahead(-gap, v), gaps) ? span : Inf
    end
    # A side can be equally close to an oblique tip and to a parallel
    # continuation. Prefer the latter independently of cell traversal.
    function alignment(c,d)
        direction(j) = normalize(corners[j][2] - corners[j][1])
        parallel = abs(dot(direction(c),direction(d)))
        facing = -dot(normalize(inward[c]),normalize(inward[d]))
        return (round(parallel/TIE),round(facing/TIE))
    end
    function compare_gap(c, d)
        facet_of(c) == facet_of(d) && return
        gap = min(beside(c, d), beside(d, c))
        isfinite(gap) || return
        for (x, y) in ((c, d), (d, c))
            best = get(width, x, Inf)
            if gap < (1 - TIE) * best
                found[x], width[x] = y, gap
            elseif prefer_parallel && gap <= (1 + TIE) * best && y != found[x]
                alignment(x,y) > alignment(x,found[x]) && (found[x] = y)
                width[x] = min(gap,best)
            end
        end
    end
    for group in values(cells), i in eachindex(group), j in i+1:length(group)
        compare_gap(group[i], group[j])
    end
    # A large side can meet a short one anywhere along its length.
    for c in large, d in open_sides
        compare_gap(c, d)
    end
    return found
end

"How the facets of a `Surface` belong to the facets, sides and vertices of the input."
struct Connection
    facet::Vector{Int}                  # facet of the input that each facet belongs to
    side::Vector{NTuple{3,Int}}         # its side that each side belongs to, 0 for a side that divides it
    vertex::Vector{Int}                 # the copy that stands for each vertex of the input
    joined::Int                         # vertices that were joined to another copy
    refused::Int                        # points that lie close together, but could not be joined without a guess
    used::Union{Nothing,Vector{Int}}     # indices in the input facets, or nothing when they use every point
end

# Preserve input indices for every edge and for the vertex map. Only the
# coordinates referenced by a facet determine the scale and precision.
function used_indices(points, facets)
    used = falses(length(points))
    for t in facets, v in t
        used[v] = true
    end
    return all(used) ? nothing : findall(used)
end
used_points(points, indices) = isnothing(indices) ? points : view(points, indices)

"""
Surface with paired sides and one orientation, without repeated facets, unresolved facets and open
slits. `rounding` is the rounding error of the coordinates, `steepest` the largest turn of a smooth
wall at one edge. The third result holds the pairs of edges that lie on both sides of a gap.
"""
function connect(input_points, input_facets, rounding, steepest, used=used_indices(input_points, input_facets);
                 supplied=0.0, valid_faces=nothing, prefer_parallel=true, source=input_points, aperture=nothing, straight=0., ray_junctions=nothing)
    points = copy(input_points)
    has_area(t) = norm(area_vector(points, t)) > 2rounding * longest_side(points, t)
    keep = [(isnothing(valid_faces) || valid_faces[i]) && has_area(t) for (i,t) in enumerate(input_facets)]
    any(keep) || throw(ArgumentError("no triangle has resolvable area"))
    from = findall(keep)
    lost = input_facets[.!keep]
    facets = input_facets[from]
    sides = fill((1, 2, 3), length(facets))
    copy_of = collect(1:length(points))
    refused = 0
    radius = 0.0
    parent = collect(1:length(points))
    mate = pair_by_number(facets)
    if any(==(0), mate)
        is_open(side) = mate[side] == 0
        ends = Int[]
        for side in eachindex(mate)
            is_open(side) && append!(ends, side_corners(facets, side)[1:2])
        end
        radii = copy_radii(used_points(points, used), supplied)
        radius = radii[1]
        candidates = with_neighbors(points, facets, sort!(unique(ends)), radius)
        refused_sites = Int[]
        copy_of, refused = find_copies(points, facets, candidates, radii, refused_sites)
        near_border = falses(length(points))
        near_border[candidates] .= true

        keep = keep_once(facets, copy_of, near_border, parent)
        facets, from, sides = facets[keep], from[keep], sides[keep]
        mate = pair_by_number(facets)

        times = Dict{NTuple{2,Int},Int}()
        ends_of(side) = (c = side_corners(facets, side); (copy_of[c[1]], copy_of[c[2]]))
        for side in eachindex(mate)
            is_open(side) && (k = minmax(ends_of(side)...); times[k] = get(times, k, 0) + 1)
        end
        open_sides = Dict{Int,NTuple{2,Int}}()
        for side in eachindex(mate)
            is_open(side) && times[minmax(ends_of(side)...)] == 1 && (open_sides[side] = ends_of(side))
        end
        extra = Dict{Int,Vector{Int}}()
        hanging = isempty(open_sides) ? Dict{Int,Vector{Int}}() : hanging_vertices(points, open_sides, radius, extra)
        trial = nothing
        if !isempty(open_sides) && (!isnothing(aperture) || !isempty(extra))
            trial = check_shells!(facets,from,sides,open_sides,hanging,extra,points,copy_of,
                                  radius,rounding,source,aperture,straight,refused_sites,lost)
        end
        if !isnothing(trial)
            facets,from,sides,mate = trial
        elseif !isempty(hanging)
            divide!(facets, from, sides, hanging, points, copy_of, rounding)
            mate = pair_by_number(facets)
        end
    end

    corner(side, k) = copy_of[side_corners(facets, side)[k]]
    groups = pair_by_position!(mate, points, corner, radius; winding=isnothing(ray_junctions))
    turned, twisted = orient!(parent, facets, mate, corner, points)

    # One number and one place for all copies that the paired sides connect.
    vertex = [find_root(parent, v) for v in eachindex(points)]
    members = Dict{Int,Vector{Int}}()
    for v in eachindex(points)
        vertex[v] == v || push!(get!(() -> [vertex[v]], members, vertex[v]), v)
    end
    for (v, group) in members
        place = points[v]
        all(w -> points[w] == place, group) || (place = sum(points[w] for w in group) / length(group))
        for w in group
            points[w] = place
        end
    end

    key(side) = minmax(corner(side, 1), corner(side, 2))
    lost_sides = Set{NTuple{2,Int}}(minmax(copy_of[t[s]], copy_of[t[next_side(s)]]) for t in lost for s in 1:3)
    free = [side for side in eachindex(mate) if mate[side] == 0 && !(key(side) in lost_sides)]
    gaps = find_gaps(points, facets, free, vertex, steepest; prefer_parallel)

    edges = NTuple{2,Int}[]
    neighbors = NTuple{2,Int}[]
    edge_of = zeros(Int, length(mate))
    sizehint!(edges, 3length(facets) ÷ 2)
    sizehint!(neighbors, 3length(facets) ÷ 2)
    for side in eachindex(mate)
        edge_of[side] == 0 || continue
        f = facet_of(side)
        other = mate[side]
        a, b, _ = side_corners(facets, side)
        push!(edges, turned[f] ? (vertex[b], vertex[a]) : (vertex[a], vertex[b]))
        second = other < 0 ? JUNCTION :
                 other > 0 ? (min(side, other) in twisted ? TWISTED : facet_of(other)) :
                 haskey(gaps, side) ? GAP : key(side) in lost_sides ? HOLE : BORDER
        push!(neighbors, (f, second))
        edge_of[side] = length(edges)
        other > 0 && (edge_of[other] = length(edges))
        if other < 0
            for q in groups[key(side)]
                edge_of[q] = length(edges)
                # All these arms already share one segment. Keep its
                # endpoint correspondence for the ray list, without
                # orienting or averaging the incident walls together.
                isnothing(ray_junctions) && continue
                c,d,_ = side_corners(facets,q)
                copy_of[a] == copy_of[c] || ((c,d) = (d,c))
                vertex[a] == vertex[c] || push!(ray_junctions,(a,c))
                vertex[b] == vertex[d] || push!(ray_junctions,(b,d))
            end
        end
    end
    oriented_sides(f, x) = turned[f] ? (x[3], x[2], x[1]) : x
    function oriented_corners(f)
        t = map(v -> vertex[v], facets[f])
        return turned[f] ? (t[1], t[3], t[2]) : t
    end
    facet_edges = [oriented_sides(f, ntuple(s -> edge_of[side_number(f, s)], 3)) for f in eachindex(facets)]
    surface = Surface(points, oriented_corners.(eachindex(facets)), edges, neighbors, facet_edges)
    joined = count(v -> vertex[v] != v, eachindex(points))
    connection = Connection(from, [oriented_sides(f, sides[f]) for f in eachindex(facets)], vertex, joined, refused, used)
    return surface, connection, [(edge_of[side], edge_of[other]) for (side, other) in gaps]
end

"""
Which facets stay if repeated ones count once? Two facets are the same if they have the same corners
in the same sense. Facets back to back are the two sides of a thin sheet, or belong to two bodies,
and both stay.
"""
function keep_once(facets, copy_of, near_border, parent)
    seen = Dict{Tuple{Triangle,Bool},Int}()
    keep = trues(length(facets))
    for f in eachindex(facets)
        all(v -> near_border[v], facets[f]) || continue
        q = map(v -> copy_of[v], facets[f])
        i = argmin(q)
        a, b, c = q[i], q[next_side(i)], q[next_side(next_side(i))]
        g = get!(seen, ((a, min(b, c), max(b, c)), b < c), f)
        g == f && continue
        keep[f] = false
        for v in facets[f], w in facets[g]
            copy_of[v] == copy_of[w] && unite!(parent, v, w)
        end
    end
    return keep
end

"Divides the facets with hanging vertices. The new facets lie in the plane of the old one."
function divide!(facets, from, sides, hanging, points, copy_of, rounding)
    # A hanging vertex can be the opposite corner of this very face.
    # Check each proposed fan in the original normal direction, including
    # possible displacements within groups of copies that may join later.
    radius = zeros(length(points))
    for (v, i) in enumerate(copy_of)
        v == i || (radius[i] = max(radius[i], norm(points[v]-points[i])))
    end
    function valid_piece(t, n)
        δ = maximum(v -> radius[copy_of[v]], t)
        return dot(n, area_vector(points,t)) > max(2rounding, 8δ) * longest_side(points,t)
    end
    for f in sort!(unique(facet_of(side) for side in keys(hanging)))
        pieces = [(facets[f], sides[f])]
        for s in 1:3
            line = get(hanging, side_number(f, s), nothing)
            line === nothing && continue
            k = findfirst(piece -> s in piece[2], pieces)
            t, g = pieces[k]
            j = findfirst(==(s), g)
            a, b, o = t[j], t[next_side(j)], t[next_side(next_side(j))]
            w = [a; line; b]
            m = length(w) - 1
            n = normalize(area_vector(points,t))
            all(i -> valid_piece((w[i], w[i+1], o), n), 1:m) || continue
            deleteat!(pieces, k)
            for i in 1:m
                tags = (s, i == m ? g[next_side(j)] : 0, i == 1 ? g[next_side(next_side(j))] : 0)
                push!(pieces, ((w[i], w[i+1], o), tags))
            end
        end
        facets[f], sides[f] = pieces[1]
        for (t, g) in pieces[2:end]
            push!(facets, t)
            push!(sides, g)
            push!(from, from[f])
        end
    end
    return nothing
end

"""
Pairs the open sides that lie at the same place. An open side can also lie on an edge that two other
facets share, for example if a fin was meshed by itself. Then more than two walls meet there. The
sides of such a junction get the negative number of its first side. Returns the sides at each place.
"""
function pair_by_position!(mate, points, corner, radius; winding=true)
    groups = Dict{NTuple{2,Int},Vector{Int}}()
    key(side) = minmax(corner(side, 1), corner(side, 2))
    for side in eachindex(mate)
        mate[side] == 0 && push!(get!(Vector{Int}, groups, key(side)), side)
    end
    isempty(groups) && return groups
    for side in eachindex(mate)
        other = mate[side]
        other > side || continue
        group = get(groups, key(side), nothing)
        group === nothing && continue
        push!(group, side, other)
        mate[side] = mate[other] = 0
    end
    for ((a, b), group) in groups
        length(group) == 1 && continue
        around() = [(side, corner(side, 3), corner(side, 1) == a) for side in group]
        # MeshAnalysis sorts each triangle by coordinate order. The resulting
        # winding contains no information about which material sector is
        # inside. Pairing by that winding can insert a fold across a joint
        # or create an orientation conflict on a distant two-face side.
        matched = length(group) == 2 ? [(group[1], group[2])] :
                  winding ? pairs_around_edge(points, a, b, around(), radius) : nothing
        if matched === nothing
            for side in group
                mate[side] = -group[1]
            end
        else
            for (c, d) in matched
                mate[c] = d
                mate[d] = c
            end
        end
    end
    return groups
end

"""
Gives the facets of each connected part one orientation and unites the copies of the vertices that
paired sides connect. Returns the facets that must be turned over and the pairs of sides whose
facets cannot agree.
"""
function orient!(parent, facets, mate, corner, points)
    turned = falses(length(facets))
    seen = falses(length(facets))
    twisted = Set{Int}()
    queue = Int[]
    for start in eachindex(facets)
        seen[start] && continue
        seen[start] = true
        push!(empty!(queue), start)
        closed = true
        head = 1
        while head <= length(queue)
            f = queue[head]
            head += 1
            for s in 1:3
                side = side_number(f, s)
                other = mate[side]
                if other <= 0
                    closed = false
                    continue
                end
                g = facet_of(other)
                same_sense = corner(side, 1) == corner(other, 1)
                if !seen[g]
                    seen[g] = true
                    turned[g] = turned[f] ⊻ same_sense
                    push!(queue, g)
                elseif turned[g] != turned[f] ⊻ same_sense
                    closed = false
                    push!(twisted, min(side, other))
                end
                a, b, _ = side_corners(facets, side)
                c, d, _ = side_corners(facets, other)
                same_sense || ((c, d) = (d, c))
                a == c || unite!(parent, a, c)
                b == d || unite!(parent, b, d)
            end
        end
        # Relative winding alone leaves the sign of every turn up to the first triangle.
        # Choose outward normals on each closed orientable shell by its signed volume.
        # Use a local origin and leave zero-volume double sheets in their original sense.
        if closed
            origin = points[corner(side_number(start, 1), 1)]
            volume = magnitude = 0.0
            for f in queue
                side = side_number(f, 1)
                a, b, c = ntuple(i -> points[corner(side, i)] - origin, 3)
                term = dot(a, cross(b, c))
                volume += turned[f] ? -term : term
                magnitude += abs(term)
            end
            if volume < -eps(Float64) * length(queue) * magnitude
                for f in queue
                    turned[f] = !turned[f]
                end
            end
        end
    end
    return turned, twisted
end
