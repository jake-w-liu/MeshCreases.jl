@testset "Stable panel data across geometry scales" begin
    @testset "Real matrix entries and index validation" begin
        X = Any[0.0 1 0f0; 0//1 0 1; 0 0 0]
        F = reshape(Any[1, UInt32(2), big(3)], 3, 1)
        @test facet_edges(X,F).kind == fill(:boundary,3)
        for f in (select_edges, profile_edges, analyze_edges)
            s = f(X,F,1//4)
            @test decisions(s) == fill(:crease,3)
            @test s.sides == [(1,2,3)]
            @test_throws ArgumentError f(X, [(1,2,typemax(UInt64))], 0.1)
            @test_throws ArgumentError f(X, [(1,2,big(10)^100)], 0.1)
            @test_throws ArgumentError f(X, [missing], 0.1)
            @test_throws ArgumentError f([nothing], F, 0.1)
        end
        @test_throws ArgumentError facet_edges(X, reshape(Any[1,2,3.5],3,1))
        X[2,1] = missing
        @test_throws ArgumentError facet_edges(X,F)
    end

    @testset "Turn of a narrow fold" begin
        for z in (nextfloat(0.), 1.23e-20, 1.23e-9, -1.23e-7, floatmax())
            X = Point[(0,0,0),(1,0,0),(0,1,0),(.3,-1,z)]
            for bits in (8, 256)
                s = setprecision(BigFloat, bits) do
                    facet_edges(X,[(1,2,3),(1,2,4)])
                end
                @test s.kind[1] === :crease
                @test s.turn[1] ≈ atan(abs(z)) rtol=4eps()
            end
        end
    end

    @testset "An opposite corner is not a hanging vertex" begin
        for h in (1e-6,1e-7,1e-12), f in ((1,2,3),(1,3,2),(3,1,2))
            X = Point[(0,0,0),(1,0,0),(.5,h,0)]
            m = Evidence(X,[f]).mesh
            @test length(m.facets) == 1
            @test all(>(0),only(m.heights))
            @test all(isfinite,only(m.heights))
            @test all(==(0) ∘ last, m.neighbors)
            s = analyze_edges(X,[f],0.2)
            @test s.decision == fill(:crease,3)
            @test all(s.ray)
        end
        # Joining these two apexes would flatten both sides.
        X = Point[(0,0,0),(1,0,0),(.5,1e-7,0),(.5,-1e-7,0)]
        m = Evidence(X,[(1,2,3),(2,1,4)]).mesh
        @test length(m.facets) == 2
        @test length(m.edges) == 5
        @test all(h -> all(>(0), h), m.heights)
        # A real split remains possible. Both parts of the long side
        # are paired, and their areas add to the original area.
        X = Point[(0,0,0),(1,0,0),(0,1,0),(.5,0,0),(.5,-1,0)]
        e = Evidence(X,[(1,2,3),(1,4,5),(4,2,5)])
        side = e.sides_of_input[1][1]
        parts = [i for (j,i) in e.parts if j == side]
        @test length(parts) == 2
        @test all(i -> MC.is_inner(e.mesh,i), parts)
        @test sum(t -> norm(MC.area_vector(e.mesh.points,t)), e.mesh.facets) ≈ 2.0
    end

    @testset "A long side shared with many short sides" begin
        for k in (65,66,128), z in (0.,1.)
            X = Point[(i/k,0,0) for i in 0:k]
            append!(X, Point[(.5,1,0),(.5,-1,z)])
            F = [(1,k+1,k+2)]
            append!(F, [(i+1,i,k+3) for i in 1:k])
            e = Evidence(X,F)
            parts = [i for (j,i) in e.parts if j == e.sides_of_input[1][1]]
            @test length(parts) == k
            @test all(i -> MC.is_inner(e.mesh,i), parts)
            @test all(i -> abs(e.mesh.turns[i]) ≈ atan(z), parts)
            # An off-line vertex interrupts the chain.
            X[div(k,2)] += Point(0,1e-3,0)
            broken = Evidence(X,F)
            @test count(p -> p[1] == broken.sides_of_input[1][1], broken.parts) == 1
        end
    end

    @testset "Offsets and inactive facets" begin
        for d in (nextfloat(0.), 1e-200, 1.0), z in (0., floatmax())
            X = Point[(0,0,z),(d,0,z),(0,d,z)]
            for f in (select_edges, profile_edges, analyze_edges)
                @test decisions(f(X,[(1,2,3)],d)) == fill(:crease,3)
            end
        end
        for large in (2.0^52, floatmax()), h in (0., 1.)
            X = Point[(0,0,0),(1,0,0),(0,1,0),(large,0,0),(large,h,0)]
            F = [(1,2,3),(1,4,5)]
            s = analyze_edges(X,F,.2)
            @test s.decision[1:3] == fill(:crease,3)
            @test all(==(:undecided), s.decision[4:end])
            @test length(s.sides) == 2
            @test (s.sides[2][2] == 0) == iszero(h)
            @test all(==(iszero(h) ? :degenerate : :boundary), s.kind[4:end])
            for f in (select_edges, profile_edges)
                r = f(X,F,.2)
                @test decisions(r) == fill(:crease,3)
                @test r.sides[2] == (0,0,0)
            end
        end
        # Dropping the sliver can remove the only point at the origin.
        # In the second case only the group crosses the power-of-two
        # threshold, so the face is resolved in isolation.
        for (x,h) in ((1.,2e-14), (2-1e-9,4e-14))
            X = Point[(x,0,0),(x+1e-8,0,0),(x,1e-8,0),(0,0,0),(x,h,0)]
            for f in ((1,4,5),(5,1,4),(4,5,1))
                s = analyze_edges(X,[(1,2,3),f],1e-9)
                @test s.decision[1:3] == fill(:crease,3)
                @test s.reason[4:end] == fill(:errors,3)
            end
        end
        # Floating-point overflow in a box width must not make its
        # clearance infinite and join these widely separated triangles.
        a = floatmax()
        X = Point[(-a,0,0),(a,0,0),(0,a/4,0),(0,0,a/2),(1,0,a/2),(0,1,a/2)]
        b = MeshAnalysis(X,[(1,2,3),(4,5,6)])
        @test length(b.groups) == 2
        @test decisions(decide(b,.2)) == fill(:crease,6)
    end
end

@testset "Missing faces constrain the same subspans for labels and rays" begin
    # The inactive face has sides 1, h and sqrt(1+h²). Only h can
    # overlap the vertical border. Its length must strictly exceed
    # 128 eps times the longest side. The middle pose scales by 3.
    for k in (96.,prevfloat(128.),128.,nextfloat(128.),192.), pose in 1:3
        turn(x,y,z) = pose==1 ? Point(x,y,z) :
            pose==2 ? Point(2x+2y-z,-x+2y+2z,2x-y+2z) : Point(z,-x,y)
        X = [turn(0.,0.,0.),turn(16.,0.,0.),turn(0.,1.,0.),
             turn(-1.,0.,0.),turn(0.,k*eps(),0.)]
        a = MeshAnalysis(X,[(1,2,3),(1,4,5)])
        s = decide(a,.01)
        h = ray_segments(a,.01)
        split = k > 128
        @test s.reason[4:6] == fill(:errors,3)
        @test s.ray[3]
        @test s.decision[3] === (split ? :undecided : :crease)
        @test s.reason[3] === (split ? :errors : :none)
        @test [e for (e,v) in zip(h.edges,h.sources) if 3 in v] ==
              [split ? (3,5) : (1,3)]
        @test ray_segments(a,s.ray).edges == [(1,2),(1,3),(2,3)]
    end
end
