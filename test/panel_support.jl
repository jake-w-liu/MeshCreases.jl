@testset "Four corners alone cannot confirm the shape between them" begin
    F = [(1,2,3),(2,1,4)]
    for slope in (0.,0x1p-13,.125,1.), q in (-90,0,95), raw in (false,true)
        sites = [(-1.,0.),(1.,0.),(.25,1.),(-.125,-1.)]
        smooth = [(x,y,slope*y^2) for (x,y) in sites]
        # At y = 0 the second surface has a nonzero derivative jump,
        # even when the four samples are coplanar.
        folded = [(x,y,slope*y^2 + .125*(abs(y)-y^2)) for (x,y) in sites]
        @test smooth == folded
        X = [ldexp.(p,q) for p in smooth]
        X,G = raw ? (X[[2,1,4,1,2,3]],[(2,1,3),(4,5,6)]) : (X,F)
        a = MeshAnalysis(X,G)
        for wave in (.125,2.)
            r = decide(a,ldexp(wave,q))
            k = only(findall(t->t!==:boundary,r.kind))
            @test r.decision[k] === :undecided
            @test r.reason[k] !== :none
            @test r.ray[k] == (slope>0)
            @test count(r.ray) == 4+(slope>0)
            @test Set(ray_segments(a,r.ray).edges) == Set(r.edges[r.ray])
        end
    end
    # A regular tetrahedron has minimum width 2 between opposite
    # edges, smaller than the height of any of its four faces.
    for q in (-1073,0,1000)
        u = ldexp(1.,q)
        A,B,C,D = [MC.Vec3(ldexp.(p,q)) for p in
                   ((1.,1.,1.),(1.,-1.,-1.),(-1.,1.,-1.),(-1.,-1.,1.))]
        for corners in ((A,B,C,D),(C,A,B,D),(D,C,B,A))
            @test !MC.outside_flat_slab(corners...,u)
            @test MC.outside_flat_slab(corners...,prevfloat(u))
        end
        # The right tetrahedron has a supporting face at distance
        # u/sqrt(3) from the fourth corner.
        O=zero(A)
        X,Y,Z = MC.Vec3(u,0.,0.),MC.Vec3(0.,u,0.),MC.Vec3(0.,0.,u)
        @test MC.outside_flat_slab(O,X,Y,Z,u/4)
        @test !MC.outside_flat_slab(O,Y,Z,X,u/2)
    end
end

@testset "Exact support for unresolved components" begin
    for h in (nextfloat(0.),0x1p-70,0x1p-50), x in (0.,.25,.5), soup in (false,true)
        P = [(0.,0.,0.),(1.,0.,0.),(x,h,0.),(.375,0.,h)]
        X,F = soup ? (P[[1,2,3,2,1,4]],[(1,2,3),(4,5,6)]) : (P,[(1,2,3),(2,1,4)])
        a = MeshAnalysis(X,F)
        r = decide(a,.2)
        @test count(==(:crease),r.kind) == 1
        @test all(==(:errors),r.reason)
        @test all(==(:undecided),r.decision)
        @test length(r.ray)==5 && all(r.ray)
        h1 = ray_segments(a,.2)
        @test Set(h1.edges)==Set(r.edges)
        @test all(h1.edges[k]==r.edges[only(g)] for (k,g) in enumerate(h1.sources))
        h2 = confirmed_segments(a,[e=>:crease for e in r.edges])
        @test h2==h1
    end

    # A working face and a disconnected, extremely thin rectangular plate.
    h = 0x1p-58
    X = [(0.,0.,0.),(1.,0.,0.),(1.,h,0.),(0.,h,0.),
         (4.,0.,0.),(5.,0.,0.),(4.,1.,0.)]
    F = [(1,2,3),(1,3,4),(5,6,7)]
    a = MeshAnalysis(X,F)
    r = decide(a,1.)
    @test count(r.ray)==7
    @test !r.ray[only(findall(==(:seam),r.kind))]
    @test count(==(:crease),r.decision)==3
    @test Set(ray_segments(a,1.).edges)==Set(r.edges[r.ray])
    for T in ([(1,2,3),(1,2,3)],[(1,2,3),(2,3,3)],[(1,2,3),(2,1,4)])
        b=MeshAnalysis(X,T)
        @test !any(decide(b,.3).ray)
        @test isempty(ray_segments(b,.3).edges)
    end
end

@testset "Rectangular diagonals in the input frame" begin
    # The two controls break one condition each. A skew parallelogram
    # has unequal diagonals. A translated diagonal keeps its length.
    for p in (-300,0,300), flip in (false,true), raw in (false,true)
        origin,u,v = Point(0,8,-4),Point(1,2,-2),Point(2,0,1)
        for mode in (:rectangle,:skew,:shift,:fold)
            h = mode === :skew ? v + u/8 : v
            X = [origin,origin+u,origin+u+h,origin+h]
            i,j = flip ? (1,3) : (2,4)
            if mode === :shift
                X[i] += u/8
                X[j] += u/8
            elseif mode === :fold
                X[i] += cross(u,v)/32
            end
            Y = [ldexp.(x,p) for x in X]
            a,b,c,d = flip ? (2,4,1,3) : (1,3,2,4)
            @test MC.rectangular_cell(Y[a],Y[b],Y[c],Y[d]) == (mode === :rectangle)
            Q,T = raw ? (Y[[b,a,d,c,a,b]],[(1,2,3),(4,5,6)]) :
                        (Y,[(a,b,c),(b,a,d)])
            s = analyze_edges(Q,T,ldexp(.25,p))
            k = only(findall(!=(:boundary),s.kind))
            @test s.ray[k] == (mode === :fold)
            @test s.decision[k] === (mode === :rectangle ? :seam : :undecided)
            @test (s.reason[k] === :none) == (mode === :rectangle)
        end
    end
    # A deviation can disappear after subtracting the group center.
    @test !MC.rectangular_cell(Point(0,0,0),Point(1,1,0),
                               Point(1,0,0),Point(nextfloat(0.),1,0))
end
