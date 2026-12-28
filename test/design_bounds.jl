@testset "Declared seams complete a folded fan" begin
    # z=|x|(5-y)/8. The normal gap on x=0 at y=-1,0,1
    # is 12/10, 10/sqrt(89), 8/sqrt(80). The last is below
    # one, so (1,2) must attain its minimum at the center.
    # The tangent-plane departure for a chord (dx,dy,dz)
    # is at most |dx dy|/8 <= |chord|^2/16 on either patch.
    X=[(0.,0.,0.),(0.,1.,0.),(-1/8,1.,1/16),(1/8,1.,1/16),(0.,-1.,0.)]
    F=[(1,2,3),(2,1,4),(1,3,5),(1,5,4)]
    for G in (F, reverse.(reverse(F))), r in (4,fill(8.,4))
        a=MeshAnalysis(X,G)
        limits=(;radius=r,minimum_jump=1.)
        seams=[(3,1)=>:seam,(1,4)=>:seam]
        drawing=[e=>:crease for e in a.panels.edges if 1 ∉ e]
        base=bounded_edges(a;limits...)
        w=only(findall(==((1,5)),base.edges))
        @test base.decision[w]===:undecided
        @test_throws ArgumentError confirmed_mask(a,drawing;limits...)
        b=bounded_edges(a;limits...,design=seams)
        @test isequal(b,bounded_edges(X,G;limits...,design=seams))
        @test b.decision[w]===:crease
        @test b.lower[w][1]==1.0
        @test b.lower[w][1]<=10/hypot(8.,5.)<=b.upper[w][1]
        @test b.lower[w][2]<=1.2<=b.upper[w][2]
        labels=[drawing;seams]
        mask=confirmed_mask(a,labels;limits...)
        @test mask==[i!=1 || j in (2,5) for (i,j) in b.edges]
        @test Set(confirmed_segments(a,labels;limits...).edges)==Set(b.edges[mask])
        @test_throws ArgumentError bounded_edges(a;limits...,design=[seams;(1,5)=>:seam])
    end
end

@testset "A crease cannot be overwritten by fan closure" begin
    X=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    F=[(1,2,3),(2,1,4),(1,3,4),(2,4,3)]
    for G in (F,reverse.(reverse(F)))
        a=MeshAnalysis(X,G)
        seams=[e=>:seam for e in a.panels.edges if e != (1,2)]
        crease=[(2,1)=>:crease]
        design=[seams;crease]
        @test count(confirmed_mask(a,design;radius=.125))==1
        for m in (0.5,2.0^-60,nextfloat(0.))
            kw=(;radius=.125,minimum_jump=m)
            @test_throws ArgumentError bounded_edges(a;kw...,design)
            @test_throws ArgumentError bounded_edges(X,G;kw...,design)
            for method in (confirmed_mask,confirmed_segments)
                @test_throws ArgumentError method(a,design;kw...)
                @test_throws ArgumentError method(a,seams;kw...,exact_convex_boundary=true,
                                                  constraints=crease)
            end
        end
    end
end

@testset "Reused analysis and malformed design labels" begin
    a=MeshAnalysis([(0.,0.,0.),(1.,0.,0.),(0.,1.,0.)],[(1,2,3)])
    design=[(1,2)=>:seam,(2,3)=>:seam,(3,1)=>:crease]
    b=bounded_edges(a;radius=1,design)
    for key in (:edges,:kind,:turn,:sides,:vertex)
        @test isequal(getproperty(b,key),getproperty(a.panels,key))
        @test getproperty(b,key)!==getproperty(a.panels,key)
    end
    sort!(b.edges)
    @test only(ray_segments(a,confirmed_mask(a,design)).edges)==(1,3)
    @test only(confirmed_segments(a,design;radius=1).edges)==(1,3)
    for bad in (nothing,1,[(1,2)=>:unknown],[(2,3)=>:interior],[(true,3)=>:crease],
                [(1,4)=>:seam],[design;(1,3)=>:seam])
        @test_throws ArgumentError bounded_edges(a;radius=1,design=bad)
    end
    @test_throws ArgumentError confirmed_mask(a,design;minimum_jump=1)
    @test_throws ArgumentError confirmed_segments(a,design;position_error=1)
end

@testset "A partial drawing can contradict a longer side" begin
    for offset in (-950,0,950)
        P=[ldexp.(x,offset) for x in ((0.,0.,0.),(2.,0.,0.),(1.,0.,0.),(0.,1.,0.),
                                    (0.,0.,1.),(3.,0.,0.),(1.,0x1p-53,0.),(0.,0x1p-53,0.))]
        radius=ldexp(.01,offset)
        for (edge,conflict) in (((1,3),true),((3,6),true),((2,6),false),((7,8),false))
            F=[(1,2,4),(edge[2],edge[1],5)]
            d=[(1,2)=>:crease,edge=>:seam]
            if conflict
                @test_throws ArgumentError bounded_edges(P,F;radius,design=d)
                @test_throws ArgumentError bounded_edges(MeshAnalysis(P,F);radius,design=reverse(d))
            else
                b=bounded_edges(P,F;radius,design=d)
                @test count(==(:crease),b.decision)==count(==(:seam),b.decision)==1
            end
            b=bounded_edges(P,F;radius,design=[(1,2)=>:crease,edge=>:crease])
            @test count(==(:crease),b.decision)==2
            b=bounded_edges(P,F;radius,design=[(1,2)=>:crease])
            @test count(==(:crease),b.decision)==1
            @test b.decision[findfirst(==(edge),b.edges)]===:undecided
        end
    end
end
