@testset "Panel contact under changes of units" begin
    # Faces 1 and 3 form a sheet in z=x. Only the first corner of
    # face 2 approaches its interior. Its signed distance is d/sqrt(2).
    # The large neighbor sets the assembly scale, not the local gap.
    F = [(1,2,3),(4,5,6),(3,2,7)]
    panels(d) = Point[(0,0,0),(1,0,1),(0,1,0),
                      (1/4,1/4,1/4+d),(1/2,1/4,3/4),(1/4,1/2,1/2),(4,4,4)]
    pose(p) = Point(3p[1]-4p[2]+2,4p[1]+3p[2]-1,5p[3]+3)
    for k in (-640,0,16,640), unit in (1.,1.5,.001)
        X = panels(k*eps()) .* unit
        @test mesh_issues(X,F).intersections == (k <= 0 ? [(1,2)] : Tuple{Int,Int}[])
        near = k <= 16
        # Reversing the order and winding, rotating and translating
        # the panels must not change the contact test.
        for Y in (X,pose.(X)), G in (F,reverse.(reverse(F)))
            Z,_ = MC.local_frame(Y)
            expected = [near,near,false]
            @test MC.contact_faces(Z,G,128eps()) == (G == F ? expected : reverse(expected))
        end
        # A separate, much larger component should have its own frame.
        for remote in (false,true)
            Y,G = copy(X),copy(F)
            if remote
                append!(Y,Point[(9,7,5),(9,11,9),(15,7,5)] .* (1e6unit))
                push!(G,(8,9,10))
            end
            a = MeshAnalysis(Y,G)
            @test length(a.groups) == 1 + remote
            s = decide(a,unit/5)
            i = s.sides[1][2]
            @test s.edges[i] == (2,3)
            @test a.reason[i] === (near ? :joint : :none)
            @test (s.reason[i] === :joint) == near
            near && @test s.decision[i] === :undecided
            @test !s.ray[i]
        end
    end

    # When both panels are small and far from the frame origin,
    # keep enough room for roundoff in the two projections.
    for k in (1,64)
        X = [Point(1,1,1) + 2.0^-18 * p for p in panels(0.)[1:6]]
        X[4] += Point(0,0,k*eps())
        @test isempty(mesh_issues(X,F[1:2]).intersections)
        @test all(MC.contact_faces(X,F[1:2],128eps())) == (k == 1)
    end
end
