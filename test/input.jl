@testset "forms of the input" begin
    body = lens(0.5, 1.0, 12, 4)
    expected = select_edges(body.points, body.triangles, 0.2)
    matrix = reduce(hcat, body.points)
    corners = [t[k] for k in 1:3, t in body.triangles]
    same(r) = r.edges == expected.edges && r.label == expected.label && r.proven == expected.proven && r.reason == expected.reason && r.angle == expected.angle
    @test same(select_edges(matrix, corners, 0.2))
    @test same(select_edges(Tuple.(body.points), [collect(t) for t in body.triangles], 0.2))
    @test same(select_edges(big.(matrix), Int32.(corners), big"0.2"))
    @test same(select_edges(collect.(body.points), SVector{3,Int}.(body.triangles), 1 // 5))
    # In single precision the points themselves differ, but not enough to change a label.
    single = select_edges(Float32.(matrix), corners, 0.2f0)
    @test single.edges == expected.edges
    @test single.label == expected.label
    # The points and triangles of the user are not changed.
    copy_ = deepcopy(body.points)
    select_edges(body.points, body.triangles, 0.2)
    @test body.points == copy_
    # Several wavelengths from one evidence.
    evidence = Evidence(body.points, body.triangles)
    for w in (0.05, 0.2, 1)
        a, b = decide(evidence, w), select_edges(body.points, body.triangles, w)
        @test all(f -> isequal(getfield(a, f), getfield(b, f)), fieldnames(CreaseSelection))
    end
    # A stricter tolerance proves less.
    strict = select_edges(body.points, body.triangles, 0.2; settings=Settings(tolerance=1 / 64))
    @test count(strict.proven) <= count(expected.proven)
    @test occursin("proven", sprint(show, expected))
end

@testset "errors in the input" begin
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    triangles = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (1, 4, 3)]
    message(f) = try
        f()
        ""
    catch err
        @test err isa ArgumentError
        err.msg
    end
    @test occursin("no triangles", message(() -> select_edges(points, NTuple{3,Int}[], 1)))
    @test occursin("no points", message(() -> select_edges(NTuple{3,Float64}[], triangles, 1)))
    @test occursin("triangle 2 refers to vertex 5", message(() -> select_edges(points, [(1, 3, 2), (1, 2, 5)], 1)))
    @test occursin("vertex 0", message(() -> select_edges(points, [(0, 1, 2)], 1)))
    @test occursin("point 3", message(() -> select_edges([points[1:2]; (NaN, 1, 0); points[4:4]], triangles, 1)))
    @test occursin("point 1", message(() -> select_edges([(Inf, 0, 0); points[2:4]], triangles, 1)))
    @test occursin("point 2 has 2 coordinates", message(() -> select_edges(Any[(0, 0, 0), (1, 0), (0, 1, 0)], [(1, 2, 3)], 1)))
    @test occursin("triangle 1 has 4 corners", message(() -> select_edges(points, [(1, 2, 3, 4)], 1)))
    @test occursin("no integer", message(() -> select_edges(points, [(1, 2, 3.5)], 1)))
    @test occursin("3 rows", message(() -> select_edges(zeros(4, 3), triangles, 1)))
    @test occursin("3 rows", message(() -> select_edges(points, ones(Int, 2, 3), 1)))
    @test occursin("area", message(() -> select_edges(points, [(1, 1, 2)], 1)))
    # One sliver fails the local height test. The other passes it but
    # falls below the resolution of the coordinates during joining.
    for h in (2.0^-54, 2.0^-50)
        X = [(0.,0.,0.), (1.,0.,0.), (.5,h,0.)]
        @test facet_edges(X, [(1,2,3)]).kind == fill(:boundary,3)
        for f in (select_edges, profile_edges)
            @test message(() -> f(X, [(1,2,3)], .2)) == "no triangle has resolvable area"
            s = f(vcat(X, [(0.,-1.,0.)]), [(2,1,4),(1,2,3)], .2)
            @test s.sides[2] == (s.sides[1][1],0,0)
        end
    end
    for w in (0, -1, NaN, Inf)
        @test occursin("wavelength", message(() -> select_edges(points, triangles, w)))
        @test occursin("wavelength", message(() -> decide(Evidence(points, triangles), w)))
    end
end

@testset "Vertex indices, flags and single traversal" begin
    X = [(0,0,0),(1,0,0),(0,1,0)]
    T = [(1,2,3)]
    for f in (facet_edges,mesh_issues,Evidence,MeshAnalysis,ProfileEvidence,
              (x,t) -> convex_chords(x,t; exact_boundary=true),
              (x,t) -> analyze_edges(x,t,.3), (x,t) -> profile_edges(x,t,.3),
              (x,t) -> select_edges(x,t,.3))
        for bad in ([(true,2,3)], [(1,false,3)], [(1,2,true)], trues(3,1))
            @test_throws ArgumentError f(X,bad)
        end
    end
    for f in (select_edges,profile_edges,analyze_edges), flag in (false,true)
        @test_throws ArgumentError f(X,T,flag)
    end
    # Ordinary integer coordinates and logical corner coordinates can
    # both describe a binary grid. Only indices must be non-Boolean.
    F = [(Int8(1),UInt64(2),big(3))]
    @test facet_edges(X,T).edges == facet_edges([Bool.(p) for p in X],F).edges
    coord = Ref(0)
    vertex = Ref(0)
    points = [((coord[]+=1; v) for v in p) for p in X]
    triangles = [((vertex[]+=1; v) for v in only(T))]
    @test facet_edges(points,triangles).edges == facet_edges(X,T).edges
    @test (coord[],vertex[]) == (9,3)
end
