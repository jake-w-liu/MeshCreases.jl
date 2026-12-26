# Triangle meshes of bodies with known creases. The truth comes from the surfaces and never from the
# method.
using LinearAlgebra, Random, StaticArrays

const Point = SVector{3,Float64}

"""
A mesh, the smooth wall of each triangle, and the pairs of walls that continue each other without a
crease.
"""
struct Body
    points::Vector{Point}
    triangles::Vector{NTuple{3,Int}}
    walls::Vector{Int}
    smooth::Set{NTuple{2,Int}}
end
Body(smooth=()) = Body(Point[], NTuple{3,Int}[], Int[], Set(minmax(p...) for p in smooth))

function vertex!(body::Body, seen, x)
    key = round.(x; digits=9) .+ 0.0
    return get!(() -> (push!(body.points, x); length(body.points)), seen, key)
end
function triangle!(body, seen, wall, corners...)
    t = map(x -> vertex!(body, seen, Point(x)), corners)
    allunique(t) || return
    push!(body.triangles, t)
    push!(body.walls, wall)
end

"""
    Dice(seed)

Numbers between 0 and 1 that are the same in every version of Julia, so that the irregular meshes of
the tests are always the same.
"""
mutable struct Dice
    state::UInt64
    Dice(seed) = (d = new(UInt64(seed)); foreach(_ -> roll!(d), 1:4); d)
end
roll!(d::Dice) = (d.state = d.state * 0x5851f42d4c957f2d + 0x14057b7ef767814f; (d.state >> 33) / 2.0^31)

"""
Adds the wall `f(u, v)` over the grid of the nodes `us` and `vs`. The normal points to the side from
which `u` and `v` run counterclockwise, or to the other one with `flip`. With `irregular`, the
numbers of a `Dice` move the inner nodes by up to 0.2 cells and turn the diagonals.
"""
function wall!(body, seen, wall, f, us, vs; flip=false, irregular=nothing)
    n, m = length(us), length(vs)
    nodes = [(us[i], vs[j]) for i in 1:n, j in 1:m]
    if irregular !== nothing
        for i in 2:n-1, j in 2:m-1
            du, dv = 0.4roll!(irregular) - 0.2, 0.4roll!(irregular) - 0.2
            nodes[i, j] = (us[i] + du * (us[i+1] - us[i-1]) / 2, vs[j] + dv * (vs[j+1] - vs[j-1]) / 2)
        end
    end
    at(i, j) = f(nodes[i, j]...)
    add(a, b, c) = flip ? triangle!(body, seen, wall, a, c, b) : triangle!(body, seen, wall, a, b, c)
    for i in 1:n-1, j in 1:m-1
        a, b, c, d = at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)
        if irregular === nothing ? iseven(i + j) : roll!(irregular) < 0.5
            add(a, b, c)
            add(a, c, d)
        else
            add(a, b, d)
            add(b, c, d)
        end
    end
end
steps(a, b, n) = collect(range(a, b; length=n + 1))

"Box with `n` cells along each side."
function box(size, n; irregular=nothing)
    body, seen = Body(), Dict{Point,Int}()
    for axis in 1:3, end_ in 0:1
        other, third = mod1(axis + 1, 3), mod1(axis + 2, 3)
        f(u, v) = Point(ntuple(k -> size[k] * (k == axis ? end_ : k == other ? u : v), 3))
        wall!(body, seen, 2axis + end_, f, steps(0, 1, n), steps(0, 1, n); flip=end_ == 0, irregular)
    end
    return body
end

"""
Body of revolution. The profile consists of walls `(r(t), z(t))` with `cells` along the axis each.
Radii of 0 close the body.
"""
function revolved(profile, around; smooth=(), angles=steps(0, 2pi, around), irregular=nothing)
    body, seen = Body(smooth), Dict{Point,Int}()
    for (wall, (curve, cells)) in enumerate(profile)
        f(t, a) = ((r, z) = curve(t); Point(r * cos(a), r * sin(a), z))
        wall!(body, seen, wall, f, steps(0, 1, cells), angles; flip=true, irregular)
    end
    return body
end
line(a, b) = t -> (1 - t) .* a .+ t .* b

"Cylinder with flat ends. `rings` cells lead from the center of an end to its rim."
cylinder(R, H, around, along, rings; kw...) = revolved([(line((0.0, 0.0), (R, 0.0)), rings), (line((R, 0.0), (R, H)), along), (line((R, H), (0.0, H)), rings)], around; kw...)

"Sphere with `n` rings from pole to pole."
sphere(R, around, n; kw...) = revolved([(t -> (R * sinpi(t), -R * cospi(t)), n)], around; kw...)

"Two spherical caps that meet at the crease angle `turn`: a lens of the radius `a`."
function lens(a, turn, around, n; kw...)
    half = turn / 2                                        # each cap meets the plane of the rim at the angle pi/2 - turn/2
    b = pi / 2 - half
    R = a / sin(b)
    cap(t) = (R * sin(b * t), R * (cos(b) - cos(b * t)))
    top(t) = ((r, z) = cap(1 - t); (r, -z))
    return revolved([(cap, n), (top, n)], around; kw...)
end

"""
Sheet over the square from -1 to 1, with the height `f(x, y)` and a crease wherever the walls
between the `breaks` meet at an angle.
"""
function sheet(f, breaks, cells, across; kw...)
    body, seen = Body(), Dict{Point,Int}()
    for (wall, (a, b)) in enumerate(zip(breaks[1:end-1], breaks[2:end]))
        wall!(body, seen, wall, (x, y) -> Point(x, y, f(x, y)), steps(a, b, cells[wall]), steps(-1, 1, across); kw...)
    end
    return body
end

"Is the edge between two vertices a crease? Free edges are."
function true_creases(body::Body)
    sides = Dict{NTuple{2,Int},Vector{Int}}()
    for (f, t) in enumerate(body.triangles), k in 1:3
        push!(get!(Vector{Int}, sides, minmax(t[k], t[mod1(k + 1, 3)])), f)
    end
    crease(fs) = length(fs) != 2 || (w = minmax(body.walls[fs[1]], body.walls[fs[2]]); w[1] != w[2] && !(w in body.smooth))
    return Dict(e => crease(fs) for (e, fs) in sides)
end

"""
Largest angle between two triangles at a line that is no crease. On a mesh that is folded, for example
near a pole, it is above 90 degrees, and the truth about its edges is not known.
"""
function steepest_seam(body::Body)
    normal(t) = normalize(cross(body.points[t[2]] - body.points[t[1]], body.points[t[3]] - body.points[t[1]]))
    truth = true_creases(body)
    sides = Dict{NTuple{2,Int},Vector{Point}}()
    for t in body.triangles, k in 1:3
        push!(get!(Vector{Point}, sides, minmax(t[k], t[mod1(k + 1, 3)])), normal(t))
    end
    angles = [acos(clamp(dot(n[1], n[2]), -1, 1)) for (e, n) in sides if length(n) == 2 && !truth[e]]
    return isempty(angles) ? 0.0 : maximum(angles)
end

"Numbers of missed creases, false creases, wrong proofs, proven edges, and edges without a proof by their reason."
function compare(body::Body, result)
    truth = true_creases(body)
    missed = false_ = wrong_proofs = proven = 0
    reasons = Dict{Symbol,Int}()
    for (e, label, sure, reason) in zip(result.edges, result.label, result.proven, result.reason)
        crease = truth[minmax(e...)]
        missed += crease && label === :seam
        false_ += !crease && label === :crease
        wrong_proofs += sure && crease != (label === :crease)
        proven += sure
        sure || (reasons[reason] = get(reasons, reason, 0) + 1)
    end
    return (; missed, false_, wrong_proofs, proven, all=length(result.edges), reasons)
end

# -------------------------------------------------------------------------------------------------------------- the same body in another form
"A rotation by a random angle about a random axis."
function random_rotation(rng)
    q = normalize(randn(rng, SVector{4,Float64}))
    w, x, y, z = q
    return SMatrix{3,3}(1 - 2(y^2 + z^2), 2(x * y + z * w), 2(x * z - y * w), 2(x * y - z * w), 1 - 2(x^2 + z^2), 2(y * z + x * w),
        2(x * z + y * w), 2(y * z - x * w), 1 - 2(x^2 + y^2))
end
moved(body, f) = Body(map(x -> Point(f(x)), body.points), body.triangles, body.walls, body.smooth)

"""
The same mesh with other numbers of the vertices, another order of the triangles and other first
corners. Also returns the new numbers.
"""
function renumbered(body, rng)
    new = shuffle(rng, 1:length(body.points))
    points = similar(body.points)
    points[new] = body.points
    order = shuffle(rng, 1:length(body.triangles))
    turn(t, k) = ntuple(i -> t[mod1(i + k, 3)], 3)
    triangles = [turn(map(v -> new[v], body.triangles[f]), rand(rng, 0:2)) for f in order]
    return Body(points, triangles, body.walls[order], body.smooth), new
end

"""
Every triangle with three vertices of its own, as in an STL file. `change` alters each copy. Also
returns the vertex that each copy stands for.
"""
function facet_soup(body, rng=Xoshiro(1); change=identity)
    points, triangles, stands_for = Point[], NTuple{3,Int}[], Int[]
    order = shuffle(rng, 1:length(body.triangles))
    for f in order
        n = length(points)
        for v in body.triangles[f]
            push!(points, change(body.points[v]))
            push!(stands_for, v)
        end
        push!(triangles, (n + 1, n + 2, n + 3))
    end
    return points, triangles, stands_for
end

"Two meshes as one, without any connection between them."
together(a, b) = ([a.points; b.points], [a.triangles; [t .+ length(a.points) for t in b.triangles]])

"Does the edge run parallel to the axis on the wall of a cylinder with the radius `R`?"
is_vertical(body, (a, b), R) = (p = body.points[a]; q = body.points[b]; hypot(p[1], p[2]) ≈ R && norm(p[SOneTo(2)] - q[SOneTo(2)]) < 1e-9)
