@testset "Exact incidence and physical estimates" begin
    @testset "Two incident triangles" begin
        faces = [(1,2,3),(4,5,6)]
        for z in (0., nextfloat(0.), 2.0^-500, 1., 2.0^800)
            X = Point[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,0.,0.),(-0.,0.,0.),(0.,-1.,z)]
            s = facet_edges(X,faces)
            @test s.vertex == [1,2,3,2,1,6]
            @test length(s.edges)==5
            @test s.sides[1][1]==s.sides[2][1]
            i = s.sides[1][1]
            @test s.kind[i] === (iszero(z) ? :seam : :crease)
            @test s.turn[i] ≈ atan(z)
            @test count(isnan,s.turn)==4
        end
        # In a skew plane the floating-point triple product can lose
        # the last bit of an input coordinate.
        X = Point[(1,1,1),(4,2,1),(1,3,4),(4,0,-2)]
        @test facet_edges(X,[(1,2,3),(1,2,4)]).kind[1] === :seam
        X[4]=setindex(X[4],nextfloat(-2.),3)
        s=facet_edges(X,[(1,2,3),(1,2,4)])
        @test s.kind[1] === :crease
        @test 0 < s.turn[1] < eps()
        @test facet_edges(X,[(1,2,3),(2,1,3)]).kind == fill(:overlap,3)
        @test facet_edges(X,[(1,2,3),(2,1,4),(1,2,4)]).kind[1] === :junction
        t=analyze_edges(X,[(1,2,3),(2,1,1)],0.4)
        @test t.decision[1]===:undecided && t.kind[1]===:degenerate
        @test t.sides[2][2]==0
        @test_throws ArgumentError analyze_edges(X,faces,0.1)
        @test_throws ArgumentError analyze_edges(X,[(1,2,3)],Inf)
        @test_throws ArgumentError facet_edges(X,NTuple{3,Int}[])
    end

    @testset "Exact rational control across scales" begin
        rng = Xoshiro(498172)
        for i in 1:80, kind in 1:4
            u,v,w,z=ntuple(k->Point(rand(rng,-1000:1000,3)),4)
            s=kind==2 ? 2.0^rand(rng,-1074:1010) : 1.
            a,b,c,d=u*s,v*s,w*s,(kind==1 ? z : (u+v-w))*s
            if kind==3
                d=setindex(d,nextfloat(d[2]),2)
            elseif kind==4
                a,b,c,d=map(x->ldexp.(x,rand(rng,-1074:1010,3)),(u,v,w,z))
            end
            A,B,C,D=map(p->map(Rational{BigInt},p),(a,b,c,d))
            f,g=cross(B-A,C-A),cross(B-A,D-A)
            answer=iszero(f) || iszero(g) ? :degenerate :
                !iszero(dot(f,D-A)) ? :crease : dot(f,g)<0 ? :seam : :overlap
            @test (MC.has_span(a,b,c) && MC.has_span(a,b,d) ?
                MC.panel_kind(a,b,c,d) : :degenerate) === answer
        end
    end

    @testset "Local scales and inactive vertices" begin
        B=box((2.,1.,1.),4)
        X,F=B.points,B.triangles
        for k in (-970,-500,0,510,970)
            unit=ldexp(1.,k)
            P=push!([x*unit for x in X],Point(floatmax(),0,0))
            @test count(==(:crease),select_edges(P,F,unit/3).label)==48
            @test count(profile_edges(P,F,unit/3).ray)==48
            a=MeshAnalysis(P,F)
            s=decide(a,unit/3)
            @test count(s.ray)==48
            @test count(==(:seam),s.kind)==240
            @test length(s.ray)==288
            @test decisions(s)==s.decision
            @test all((s.decision .=== :undecided).==(s.reason .!== :none))
            @test length(decide(a,floatmax()).ray)==288
            @test length(decide(a,nextfloat(0.)).ray)==288
        end
        Q,G=together(B,moved(B,p->p.+2.0^49))
        s=analyze_edges(Q,G,0.15)
        @test length(s.edges)==576
        @test count(s.ray)==96
        @test count(==(:seam),s.kind)==480
        @test count(==(:seam),s.decision)==480
    end

    @testset "Partial crossings and coplanar neighbors" begin
        for x in (-0.01,1e-8,0.02,0.8,1.001), z in (0.,0.5)
            P=Point[(0,0,0),(1,0,0),(0,1,0),(x,-.01,-z),(x,.01,z),(x+.0001,1,z)]
            @test all(MC.contact_faces(P,[(1,2,3),(4,5,6)],2e-13))==(0<x<1)
        end
        for B in (box((1,2,3),8),cylinder(1.,1.,29,4,3),sphere(1.,48,17))
            @test !any(MC.contact_faces(B.points,B.triangles,2e-12))
        end
        P=Point[(0,0,0),(1,0,0),(0,1,0),(0.2,0.1,0),(0.1,0.2,0)]
        s=analyze_edges(P,[(1,2,3),(1,4,5)],.2)
        @test all(==(:joint),s.reason)
        @test all(==(:undecided),s.decision)
    end

    @testset "Small distant facets cannot remove a near partner" begin
        X=Point[(0,0,0),(1,0,0),(.5,1,0),(0,-.035,0),(1,-.035,0),(.5,-1,0),
                (5,1,0),(5.01,1,0),(5,1.01,0),(8,1,0),(8.01,1,0),(8,1.01,0),
                (9,1,0),(9.01,1,0),(9,1.01,0)]
        F=[(1,2,3),(4,5,6),(7,8,9),(10,11,12),(13,14,15)]
        P=Point[(0,0,0),(1,1,1),(.5,.5,.5),(5,1,0),(5.01,1,0),(8,1,0),(8.01,1,0),(9,1,0),(9.01,1,0)]
        for n in (2,5)
            g=MC.find_gaps(X,F[1:n],collect(1:3n),collect(1:length(X)),1.1)
            @test g[1]==4 && g[4]==1
            edges=Dict(i=>p for (i,p) in enumerate(((1,2),(1,3),(4,5),(6,7),(8,9))) if i<=n)
            @test MC.hanging_vertices(P,edges,1e-8)[1]==[3]
        end
    end
end
