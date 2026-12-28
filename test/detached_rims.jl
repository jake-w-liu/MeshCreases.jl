@testset "An exposed sheet near a wall interior" begin
    # Every measured small triangle lies strictly above or below the
    # support. Its projected midpoint may lie on the support's diagonal.
    for d in (-2.0^-22,2.0^-22), tilt in (false,true), split in (false,true)
        X = Point[(-2,-2,0),(2,-2,0),(0,2,0),(-1/8,-1/8,d),(1/8,-1/8,d),
                  (0,1/8,tilt ? 2d : d)]
        F = [(1,2,3),(4,5,6)]
        if split
            push!(X,Point(0,-2,0))
            F = [(1,7,3),(7,2,3),(4,5,6)]
        end
        for pose in (identity,x -> Point(2-x[1],x[3]+7,x[2]-3))
            Y = pose.(X)
            G = pose === identity ? F : reverse(reverse.(F))
            @test isempty(mesh_issues(Y,G).intersections)
            a = MeshAnalysis(Y,G)
            rim = [(4,5),(5,6),(4,6)]
            I = findall(in(rim),a.panels.edges)
            @test length(I) == 3
            for w in (1/4,1e-5)
                s = decide(a,w)
                @test all(==(:boundary),s.kind[I])
                @test all(==(:undecided),s.decision[I])
                @test all(==(:joint),s.reason[I])
                @test all(s.ray[I])
                seg = ray_segments(a,w)
                @test all(k -> seg.sources[only(findall(==(s.edges[k]),seg.edges))] == [k], I)
            end
            # An explicit mask always wins, including a selective omission.
            keep = BitVector(e in rim[1:2] for e in a.panels.edges)
            @test Set(ray_segments(a,keep).edges) == Set(rim[1:2])
            design = [e => (k ? :crease : :seam) for (e,k) in zip(a.panels.edges,keep)]
            @test confirmed_segments(a,design) == ray_segments(a,keep)
        end
    end
    # Moving the panel onto the host creates an actual overlap.
    X = Point[(-2,-2,0),(2,-2,0),(0,2,0),(-1/8,-1/8,0),(1/8,-1/8,0),(0,1/8,0)]
    F = [(1,2,3),(4,5,6)]
    @test mesh_issues(X,F).interior_intersections == [(1,2)]
    a = MeshAnalysis(X,F)
    g = only(a.groups)
    E = g.profile.base
    I = [e for (j,e) in E.parts if minimum(i -> g.original[i],E.edges[j]) > 3]
    @test length(I) == 3 && all(isfinite,E.joints[I])
    @test all(==(:joint),decide(a,.25).reason[4:6])

    # Two separately divided lips on one smooth sheet still face
    # each other across a gap. Neither supplies a through-wall contact.
    u,d = 2.0^-18,2.0^-22
    X = Point[(-1,0,0),(1,0,0),(0,1,0),(-1+u,0,d),(1+u,0,d),(u,-1,d)]
    s = analyze_edges(X,F,.25)
    @test all(==(:joint),s.reason[[1,4]])
    @test !any(s.ray[[1,4]])
end
