# Meshes whose triangles do not share their vertices, and surfaces that touch, overlap or leave a
# gap.

"The labels of a mesh with several copies of its vertices, as those of the shared mesh."
function shared_labels(result, triangles, stands_for)
    found = Dict{NTuple{2,Int},Tuple{Symbol,Bool}}()
    for (t, sides) in zip(triangles, result.sides), k in 1:3
        e = minmax(stands_for[t[k]], stands_for[t[mod1(k + 1, 3)]])
        label = (result.label[sides[k]], result.proven[sides[k]])
        @test get!(found, e, label) === label
    end
    return found
end

@testset "copies of vertices" begin
    for body in (box((1, 0.6, 0.4), 3), cylinder(0.5, 1.0, 24, 6, 3), lens(0.5, 1.0, 24, 6; irregular=Dice(4)), sheet((x, y) -> -0.3x^2, [-1, 1], [8], 6))
        rng = Xoshiro(5)
        expected = labels(select_edges(body.points, body.triangles, 0.2))
        points, triangles, stands_for = facet_soup(body, rng)
        result = select_edges(points, triangles, 0.2)
        @test shared_labels(result, triangles, stands_for) == expected
        @test result.joined == length(points) - length(body.points)
        @test result.refused == result.gaps == 0
        # Copies that differ by the rounding of single precision, in the file format and in double
        # precision.
        noisy(x) = x .* (1 .+ 1e-7 .* (2 .* rand(rng, Point) .- 1))
        for change in (x -> Point(Float32.(x)), noisy)
            points, triangles, stands_for = facet_soup(body, rng; change)
            result = select_edges(points, triangles, 0.2)
            @test result.joined == length(points) - length(body.points)
            @test result.gaps == 0
            truth = true_creases(body)
            found = shared_labels(result, triangles, stands_for)
            @test all(((e, (l, p)),) -> (l === :crease) == truth[e], found)
        end
    end
end

"Two flat sheets side by side with a gap, `n` and `m` cells along the common border."
function two_sheets(gap; n=6, m=n, turn=0.0, number=Float64)
    a = sheet((x, y) -> 0.0, [-1, 1], [6], n)
    b = moved(sheet((x, y) -> 0.0, [-1, 1], [6], m), x -> Point(1 + gap + (x[1] + 1) * cos(turn), x[2], -(x[1] + 1) * sin(turn)))
    points, triangles = together(a, b)
    border = [k for (k, p) in enumerate(points) if (k <= length(a.points) ? abs(p[1] - 1) < 1e-12 : abs(p[1] - 1 - gap) < 1e-12 && abs(p[3]) < 1e-12)]
    result = select_edges([Point(number.(p)) for p in points], triangles, 0.1)
    on_border = [(l, p, r) for (e, l, p, r) in zip(result.edges, result.label, result.proven, result.reason) if all(v -> v in result.vertex[border], e)]
    return result, on_border
end

@testset "gaps, slots and hanging vertices" begin
    cell = 2 / 6
    # A duplicated border must give the same answer as a shared
    # row once the copies have joined. A complete row of six or more
    # sides can hide a narrow groove. The binary choice stays flat.
    for gap in (0.,1e-8), n in (5,6,9)
        result,border = two_sheets(gap;n)
        @test result.joined == n+1
        @test result.gaps == 0
        @test length(border) == n
        expected = n < 6 ? (:seam,true,:none) : (:seam,false,:facets)
        @test all(==(expected),border)
        a = sheet((x,y) -> 0.,[-1,1],[6],n)
        b = moved(a,p -> Point(1+gap+(p[1]+1),p[2],0.))
        P,F = together(a,b)
        E = Evidence(P,F)
        fit = MC.local_decision(E,.1,0.)
        on_row(p) = abs(p[1]-1) < 2e-8
        idx = findall(e -> all(v -> on_row(P[v]),e),fit.edges)
        @test length(idx) == n
        @test all(==(:seam),decisions(fit)[idx])
        @test all(==(:none),fit.reason[idx])
        @test result.label == fit.label
        @test isequal(result.angle,fit.angle)
        roots = unique(result.vertex)
        pos = Dict(v=>i for (i,v) in enumerate(roots))
        Q = P[roots]
        T = [map(i -> pos[result.vertex[i]],t) for t in F]
        compact = select_edges(Q,T,.1)
        ix = findall(e -> all(v -> on_row(Q[v]),e),compact.edges)
        @test length(ix) == n
        @test all(i -> (compact.label[i],compact.proven[i],compact.reason[i])==expected,ix)
    end
    # The rounding error of these coordinates is 1.2e-6 in single precision. A wider gap can be a slot or an
    # accident of the mesh, and it is not closed.
    for gap in (2e-6, 1e-5, 1e-3, 0.5cell, 0.95cell), number in (Float64, Float32)
        result, border = two_sheets(gap; number)
        @test length(border) == result.gaps == 12
        @test all(==((:seam, false, :joint)), border)                  # the simplest body has no slot
    end
    result, border = two_sheets(1.05cell)                           # as wide as the triangles: a slot
    @test length(border) == 12 && all(==((:crease, true, :none)), border)
    result, border = two_sheets(0.5cell; turn=deg2rad(80))          # a crease with or without the gap
    @test length(border) == 12 && all(==((:crease, true, :none)), border)
    result, border = two_sheets(0.5cell; turn=deg2rad(50))
    @test length(border) == 12 && all(l -> l[1] === :crease, border)
    # Borders with different vertices. On a straight border they lie on each other.
    result, border = two_sheets(0.0; n=6, m=9)
    @test result.gaps == 0 && all(l -> l[1] === :seam && l[2], border)
    # On a curved border the chords of the coarser side leave gaps.
    rows(n, z0, z1) = revolved([(line((0.5, z0), (0.5, z1)), 3)], n)
    points, triangles = together(rows(12, 0.0, 0.5), rows(24, 0.5, 1.0))
    result = select_edges(points, triangles, 0.1)
    @test result.gaps == 36
    middle = [(l, p) for (e, l, p) in zip(result.edges, result.label, result.proven) if all(v -> abs(points[v][3] - 0.5) < 1e-12, e)]
    @test length(middle) == 36 && all(==((:seam, false)), middle)
    # Two rings of a cone and a cylinder that meet at 20 degrees, with a gap: the walls are straight across the border, so the angle is that of a crease.
    # On a sphere that is cut in two, the turn at the gap is the bend of the wall.
    turned = revolved([(line((0.5, 0.0), (0.5 + 0.5sind(20), 0.5cosd(20))), 3)], 24)
    points, triangles = together(rows(24, -0.5, -1e-3), turned)
    result = select_edges(points, triangles, 0.1)
    @test result.gaps == 48
    at_gap(points, e, z) = all(v -> abs(points[v][3] - z) < 2e-3, e)
    @test all(((e, l),) -> !at_gap(points, e, 0.0) || l === :crease, zip(result.edges, result.label))
    half(sign) = revolved([(t -> (0.5cospi(t / 2), sign * (0.5sinpi(t / 2) + 5e-4)), 8)], 24)
    points, triangles = together(half(1), half(-1))
    result = select_edges(points, triangles, 0.1)
    @test result.gaps == 48 && all(((e, l),) -> !at_gap(points, e, 0.0) || l === :seam, zip(result.edges, result.label))
end
