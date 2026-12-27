@testset "Assembly contacts" begin
    @testset "Crossing sides next to a common side" begin
        # The sides BC and AD meet at (4/5,1/5). Neither midpoint lies
        # on the other panel. A third panel can meet AB transversely.
        X = Point[(0,0,0),(1,0,0),(0,1,0),(4,1,0),(0,0,1)]
        F = [(1,2,3),(4,2,1),(1,2,5)]
        for n in 2:3
            s = analyze_edges(X,F[1:n],.2)
            @test s.kind[1] === (n == 2 ? :overlap : :junction)
            @test all(==(:joint),s.reason[1:5])
            @test all(==(:undecided),s.decision[1:5])
        end
        @test MC.contact_faces(X,F,128eps()) == [true,true,false]
        X[4] = Point(4,-1,0)
        @test !any(MC.contact_faces(X,F,128eps()))
        X[4] = Point(4,1,1e-10)
        @test !any(MC.contact_faces(X,F,128eps()))
    end

    @testset "A flat exterior on thin panels" begin
        # Projected perpendicular to v, the outside arms are w and -w.
        # The other two faces are copies of the same internal triangle.
        v = Point(31198103,146415485,121562396)
        w = Point(-3,2,2)
        X = [zero(v),8v,v+w,6v-w,Point(v[2],-v[1],0)]
        F = [(1,2,3),(2,1,4),(1,2,5),(2,1,5)]
        for Y in (X,X[[2,1,3,4,5]])
            @test facet_edges(Y,F[1:2]).kind[1] === :seam
            s = analyze_edges(Y,F,.2)
            @test s.kind[1] === :junction && s.reason[1] === :joint
            @test !s.ray[1]
        end
        X[4] += Point(0,1,0)
        @test isempty(MeshAnalysis(X,F).flat_joints)
    end

    @testset "Six-digit coordinates in an offset plane" begin
        F = [(1,2,3),(4,3,2)]
        for x in (0.,1e6,1e25)
            X = Point[(x,1.12345,1.12345),(x,1.23456,1.12345),
                      (x,1.12345,1.34567),(x,1.23456,1.34567)]
            a = MeshAnalysis(X,F)
            group = only(a.groups)
            @test group.profile.base.resolution ≈ ldexp(sqrt(3)*1e-5,group.power)
            @test decide(a,.2).decision == [:crease,:seam,:crease,:crease,:crease]
        end
    end
end
