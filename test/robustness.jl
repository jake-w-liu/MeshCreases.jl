@testset "angle gradient under independent vertex displacements" begin
    t = [(1, 2, 3), (2, 1, 4)]
    function turn(x)
        a, b, c, d = x
        u = normalize(b - a)
        n, m = normalize(cross(b - a, c - a)), normalize(cross(a - b, d - b))
        return atan(dot(cross(n, m), u), dot(n, m))
    end
    function difference(x, h)
        sum(1:4) do i
            norm(map(1:3) do j
                d = [Point(ntuple(l -> k == i && j == l ? h : 0.0, 3)) for k in 1:4]
                (turn(x + d) - turn(x - d)) / (2h)
            end)
        end
    end
    for p in (Point(0, 0, 1), Point(0, -1, 0), Point(1.1, -0.2, -0.3))
        x = Point[(0, 0, 0), (1, 0, 0), (2, 1, 0), p]
        mesh = Evidence(x, t).mesh
        edge = only(e for e in eachindex(mesh.edges) if MC.is_inner(mesh, e))
        sensitivity = MC.sensitivity(mesh, edge)
        if p == Point(0, 0, 1)
            @test sensitivity ≈ 4 + sqrt(2)
        end
        @test sensitivity ≈ difference(x, 1e-6) rtol=1e-8
        @test sensitivity ≈ difference(x, 5e-7) rtol=1e-8
    end
end

@testset "outward winding of each closed component" begin
    a = box((1, 1, 1), 3)
    b = moved(a, x -> x + Point(5, -3, 1))
    points, triangles = together(a, b)
    flip(t) = (t[1], t[3], t[2])
    for flip_at in (i -> true, isodd, i -> i <= length(a.triangles))
        facets = [flip_at(i) ? flip(t) : t for (i, t) in enumerate(triangles)]
        s = select_edges(points, facets, 0.3)
        @test count(==(:crease), s.label) == 72
        @test all(x -> x ≈ pi / 2, s.angle[s.label .== :crease])
    end
end

@testset "a partial contact can miss the edge midpoint" begin
    for (n, m) in ((24, 42), (31, 24), (36, 26), (30, 30))
        a = cylinder(1.0, 1.0, n, 5, 4)
        b = moved(cylinder(1.0, 1.0, m, 5, 4), x -> x + Point(0, 0, 1))
        points, triangles = together(a, b)
        s = select_edges(points, triangles, 0.25)
        rim(e, z) = all(v -> points[v][3] == z && norm(points[v][1:2]) ≈ 1.0, e)
        middle = findall(e -> rim(e, 1.0), s.edges)
        outer = findall(e -> rim(e, 0.0) || rim(e, 2.0), s.edges)
        @test length(middle) == length(outer) == n + m
        @test all(==(:joint), s.reason[middle])
        @test all(==(:undecided), decisions(s)[middle])
        @test all(==(:crease), decisions(s)[outer])
        @test all(i -> (s.proven[i] ? s.label[i] : :undecided) == decisions(s)[i], eachindex(s.label))
    end
end

@testset "finite inputs in working precision and valid settings" begin
    a = box((1, 1, 1), 2)
    evidence = Evidence(a.points, a.triangles)
    for w in (big"1e500", big"1e-500")
        @test_throws ArgumentError select_edges(a.points, a.triangles, w)
        @test_throws ArgumentError decide(evidence, w)
    end
    for config in (Settings(tolerance=NaN), Settings(crease_part=-1.0), Settings(passes=0),
                   Settings(alignment=1.1), Settings(view_facets=2), Settings(misfits=-1),
                   Settings(steepest_turn=4.0), Settings(spreads=Inf))
        @test_throws ArgumentError Evidence(a.points, a.triangles; settings=config)
    end
end
