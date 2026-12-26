# The simplest body, where the mesh does not prove a label.

@testset "polygon or circle" begin
    # A tube with seven sides is taken for a round one, and a tube with six sides is not.
    for (sides, label) in ((4, :crease), (5, :crease), (6, :crease), (7, :seam), (8, :seam), (12, :seam))
        found = chosen(tube(1.0, 1.0, sides, 4), 0.1, along_axis)
        @test all(l -> l[1] === label, found)
    end
    @test !any(l -> l[2], chosen(tube(1.0, 1.0, 6, 4), 0.1, along_axis))
    @test !any(l -> l[2], chosen(tube(1.0, 1.0, 8, 4), 0.1, along_axis))
end

@testset "facets that lean against a round wall" begin
    # Every second ring of vertices is turned by half a cell. The facets then lie like the folds of a lantern: their edges
    # turn by up to 90 degrees, although the vertices lie on the wall and the wall bends by 15 degrees from one to the next.
    R, around, rings, H = 1.0, 24, 80, 1.0
    lantern = Body()
    seen = Dict{Point,Int}()
    at(i, j) = (a = 2pi * (j + (isodd(i) ? 0.5 : 0.0)) / around; Point(R * cos(a), R * sin(a), H * i / rings))
    for i in 0:rings-1, j in 0:around-1
        a, b = at(i, j), at(i, j + 1)
        c, d = at(i + 1, isodd(i) ? j : j - 1), at(i + 1, isodd(i) ? j + 1 : j)      # d lies above the middle between a and b
        triangle!(lantern, seen, 1, a, b, d)
        triangle!(lantern, seen, 1, a, d, c)
    end
    result = select_edges(lantern.points, lantern.triangles, 0.2)
    inside(e) = all(v -> 0.2 < lantern.points[v][3] < 0.8, e)
    turned = maximum(abs, Evidence(lantern.points, lantern.triangles).mesh.turns)
    @test turned > deg2rad(60)
    @test all(((e, l),) -> !inside(e) || l === :seam, zip(result.edges, result.label))
end

@testset "creases between coarse walls" begin
    # Two arcs of radius 1 that meet at an angle, with cells of 10 degrees. The crease is found if it leaves more
    # than half of the turn.
    for degrees in (15, 30, 45)
        d = deg2rad(degrees)
        ridge = sheet((x, y) -> sqrt(1 - x^2 / 4) - 1 - tan(d / 2) * abs(x), [-1, 0, 1], [6, 6], 8; irregular=Dice(30))
        check(ridge, (0.02, 0.1, 0.3))
    end
end

@testset "a crease is a line" begin
    # Errors of the points let single edges look like creases. They end inside a wall and are dropped.
    rng = Xoshiro(31)
    rough = moved(sheet((x, y) -> -0.2x^2, [-1, 1], [16], 16; irregular=Dice(32)), x -> x + 2e-3 * (2rand(rng, Point) .- 1))
    check(rough, (0.05, 0.2); labels=true)
end

@testset "a crease that fades" begin
    # The angle of the crease falls from 20 degrees to zero inside the sheet. The creases at its end have no proof, but
    # they continue the line of proven ones.
    slope(y) = tan(deg2rad(10)) * max(0.0, (0.4 - y) / 1.4)^2
    fading = sheet((x, y) -> -abs(x) * slope(y), [-1, 0, 1], [8, 8], 20; irregular=Dice(33))
    result = select_edges(fading.points, fading.triangles, 0.05)
    found = missed = wrong = 0
    for (e, label) in zip(result.edges, result.label)
        a, b = fading.points[e[1]], fading.points[e[2]]
        any(k -> abs(abs(a[k]) - 1) + abs(abs(b[k]) - 1) < 1e-9, 1:2) && continue
        if abs(a[1]) + abs(b[1]) > 1e-9
            wrong += label === :crease
        elseif 2atan(slope((a[2] + b[2]) / 2)) > deg2rad(1)
            found += label === :crease
            missed += label === :seam
        end
    end
    @test (missed, wrong) == (0, 0)
    @test found >= 10
end

"""
Labels of the bent lines on a folded sheet, each with the mark whether it is proven. The sheet consists of flat strips with the
given widths, each one cell wide, and strip `i` meets strip `i + 1` at the angle `turns[i]` in degrees.
"""
function marks_on_folds(turns, widths; cells=12, wavelength=0.5)
    x = z = direction = 0.0
    profile = [(x, z)]
    for (i, w) in enumerate(widths)
        x, z = x + w * cosd(direction), z - w * sind(direction)
        push!(profile, (x, z))
        i <= length(turns) && (direction += turns[i])
    end
    n = length(profile)
    points = [Point(x, j, z) for j in 0:cells for (x, z) in profile]
    at(i, j) = j * n + i
    triangles = NTuple{3,Int}[]
    for j in 0:cells-1, i in 1:n-1
        a, b, c, d = at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)
        append!(triangles, iseven(i + j) ? [(a, b, c), (a, c, d)] : [(a, b, d), (b, c, d)])
    end
    found = labels(select_edges(points, triangles, wavelength))
    return [found[(at(i + 1, j), at(i + 1, j + 1))] for j in 0:cells-1 for i in eachindex(turns) if turns[i] != 0]
end
labels_on_folds(turns, widths) = first.(marks_on_folds(turns, widths))

@testset "chamfers and round edges" begin
    # The label must not depend on the width of the strips compared with the flat walls beside them.
    flat, wide = zeros(5), ones(6)
    for total in (60, 90), width in (0.1, 0.3, 1.0, 3.0)
        chamfer = labels_on_folds([flat; total / 2; total / 2; flat], [wide; width; wide])
        @test all(==(:crease), chamfer)
        for n in 2:4
            round_edge = labels_on_folds([flat; total / 2n; fill(total / n, n - 1); total / 2n; flat], [wide; fill(width, n); wide])
            @test all(==(:seam), round_edge)
        end
    end
    # The two creases of a chamfer can have different angles.
    @test all(==(:crease), labels_on_folds([flat; 25; 50; flat], [wide; 0.4; wide]))
end

@testset "a narrow strip between plane walls" begin
    # Two creases with one cell between them. For some waves, a smooth wall that bends only in this cell and in its neighbors is as
    # good. The lines are then seams, but nothing proves it. For shorter waves they are creases.
    flat, wide = zeros(5), ones(6)
    for turn in (2, 8), width in (0.3, 1.0), wavelength in (0.2, 0.8, 1.5, 3.0, 6.0)
        found = marks_on_folds([flat; turn; turn; flat], [wide; width; wide]; wavelength)
        wavelength == 0.2 && @test all(==(:crease), first.(found))
        @test !any(((label, proven),) -> proven && label === :seam, found) || deg2rad(turn) < wavelength / (2pi * 16)
    end
end

@testset "one weak edge in a ring" begin
    # A ring crease on a round wall. At one place the points are moved, so that this edge hardly shows the crease. The line must not
    # fall apart.
    n = 24
    barrel = Body(((1, 1),))
    seen = Dict{Point,Int}()
    slope = tan(deg2rad(8))
    ring(u, z) = (r = 1 - slope * abs(z) - 0.1z^2; Point(r * cospi(2u), r * sinpi(2u), z))
    wall!(barrel, seen, 1, ring, steps(0, 1, n), steps(-1, 0, 8))
    wall!(barrel, seen, 2, ring, steps(0, 1, n), steps(0, 1, 8))
    k = findfirst(x -> abs(x[3]) < 1e-9 && x[1] > 0.99, barrel.points)
    barrel.points[k] = 0.985 * barrel.points[k]
    result = select_edges(barrel.points, barrel.triangles, 0.1)
    on_ring(e) = all(v -> abs(barrel.points[v][3]) < 1e-9, e)
    found = [label for (e, label) in zip(result.edges, result.label) if on_ring(e)]
    @test length(found) == n
    @test count(==(:crease), found) >= n - 2
end

@testset "a proven label never changes" begin
    # A line of creases with a hole of one edge. The hole is closed, but not if the mesh proves that this edge is a seam.
    ridge = sheet((x, y) -> -tan(deg2rad(10)) * abs(x), [-1, 0, 1], [5, 5], 9)
    evidence = Evidence(ridge.points, ridge.triangles)
    mesh = evidence.mesh
    line = [e for e in eachindex(mesh.edges) if MC.is_inner(mesh, e) && all(v -> abs(mesh.points[v][1]) < 1e-9, mesh.edges[e])]
    @test length(line) == 9
    hole = line[5]
    for is_proven in (true, false)
        crease, proven = falses(length(mesh.edges)), falses(length(mesh.edges))
        crease[line] .= true
        crease[hole] = false
        proven[hole] = is_proven
        MC.mend_ends!(crease, proven, falses(length(mesh.points)), evidence, 0.0)
        @test crease[hole] == !is_proven
        @test all(crease[line[[1, 2, 3, 4, 6, 7, 8, 9]]])
    end
end
