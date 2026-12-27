@testset "points outside all triangles" begin
    # The same six rulings belong to a prism and a sampled round tube.
    # A stray point past either rim cannot settle this ambiguity.
    n = 6
    rim(i, j) = 1 + mod(i, n) + n * j
    for capped in (false, true)
        X = Point[(cospi(2i/n), sinpi(2i/n), 0.625j) for j in 0:1 for i in 0:n-1]
        F = NTuple{3,Int}[]
        for i in 0:n-1
            a, b, c, d = rim(i, 0), rim(i+1, 0), rim(i+1, 1), rim(i, 1)
            append!(F, [(a, b, c), (a, c, d)])
        end
        if capped
            push!(X, Point(0, 0, 0), Point(0, 0, 0.625))
            for i in 0:n-1
                push!(F, (rim(i+1, 0), rim(i, 0), 2n+1), (rim(i, 1), rim(i+1, 1), 2n+2))
            end
        end
        baseline = profile_edges(X, F, 0.25)
        @test count(baseline.ruling) == n
        @test !any(baseline.ray[baseline.ruling])
        for z in (-0.0625, 0.6875, 1e18)
            Y = [X; [Point(0.25, 0.125, z)]]
            got = profile_edges(Y, F, 0.25)
            @test got.vertex == [baseline.vertex; length(Y)]
            @test all(k -> getfield(got, k) == getfield(baseline, k),
                      (:edges, :sides, :decision, :reason, :ray, :ruling))
        end
        @test_throws ArgumentError profile_edges([X; [Point(0, 0, NaN)]], F, 0.25)
    end

    # Two loose triangles must join along the diagonal regardless of the
    # storage precision and extent suggested by the two unused columns.
    X = [0.0 1 1 0 1 0; 0.0 0 1 0 1 1; 0.0 0 0 0 0 0]
    F = [1 4; 2 5; 3 6]
    for scale in (2.0^-14, 1.0, 2.0^14), shift in (0.0, 8192.0)
        points = (X .+ shift) .* scale
        baseline = Evidence(points, F)
        expected = decide(baseline, 0.25scale)
        @test expected.joined == 2
        Y = hcat([0., 0., 1/3], points, [0., 0., 1e18scale])
        other = Evidence(Y, F .+ 1)
        got = decide(other, 0.25scale)
        @test other.roundoff == baseline.roundoff
        @test got.vertex == [1; expected.vertex .+ 1; size(Y, 2)]
        @test got.edges == [e .+ 1 for e in expected.edges]
        @test all(k -> isequal(getfield(got, k), getfield(expected, k)),
                  (:sides, :label, :angle, :proven, :reason, :joined, :refused, :gaps))
    end
end
