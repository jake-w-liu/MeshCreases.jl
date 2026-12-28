@testset "Roundoff is local to paths with common ends" begin
    function partition(x,edges)
        pieces=MC.split_ray_overlaps(Dict(minmax(i,j)=>[k] for (k,(i,j)) in enumerate(edges)),x)
        return Dict(e=>sort(v) for (e,v) in pieces)
    end

    # Both intervals have their own exact midpoint. They share only
    # the origin, even when their directions differ by just a few ulps.
    d=eps()
    p=Point[(0,0,0),(.5,0,0),(1,0,0),(.375,d,0),(.75,2d,0)]
    pin=[(1,2),(2,3),(1,3),(1,4),(4,5),(1,5)]
    split=Dict((1,2)=>[1,3],(2,3)=>[2,3],(1,4)=>[4,6],(4,5)=>[5,6])
    @test partition(p,pin)==split

    # Two exactly parallel intervals or two skew lines. A single
    # joining edge does not create two paths with the same ends.
    bridge=[(1,2),(2,3),(1,3),(4,5),(5,6),(4,6),(3,6)]
    sides=Dict((1,2)=>[1,3],(2,3)=>[2,3],(4,5)=>[4,6],(5,6)=>[5,6])
    isolated=merge(sides,Dict((3,6)=>[7]))
    for z in (0.,d), exponent in (-460,0,460)
        x=Point[(0,0,0),(.5,0,0),(1,0,0),(.25,d,0),(.75,d,z),(1.25,d,2z)]
        y=[ldexp.(v,exponent) for v in x]
        @test partition(y,bridge[1:6])==sides
        @test partition(y,bridge)==isolated
    end
    # True overlap must still split even across separate blocks.
    x=Point[(0,0,0),(.5,0,0),(1,0,0),(.25,0,0),(.75,0,0),(1.25,0,0)]
    @test partition(x,bridge)==Dict((1,4)=>[1,3],(2,4)=>[1,3,4,6],
        (2,5)=>[2,3,4,6],(3,5)=>[2,3,5,6],(3,6)=>[5,6,7])

    # A true T joint and a free extension. An exact partial overlap
    # on that extension must not veto the rounded split to the left.
    x=Point[(0,0,0),(1,0,0),(.5,d,0),(.5,.75,.25),(1.75,0,0),
            (1.25,0,0),(1.5,0,0)]
    t=[(1,2),(1,3),(2,3),(3,4),(2,5),(6,7)]
    rail=Dict((1,3)=>[1,2],(2,3)=>[1,3],(3,4)=>[4])
    @test partition(x,t[1:4])==rail
    @test partition(x,t)==merge(rail,Dict((2,6)=>[5],(5,7)=>[5],(6,7)=>[5,6]))

    # Each interval below has a rounded split. The two corrections
    # may coexist at a common pin without crossing between intervals.
    bent=copy(p)
    bent[2]+=Point(0,0,d)
    bent[4]+=Point(0,0,-d)
    @test partition(bent,pin)==split

    # Two distinct midpoint samples project to the same station.
    # Do not choose an ordering for the two paths.
    tied=Point[(0,0,0),(1,0,0),(.5,d,0),(.5,-d,0)]
    paths=[(1,3),(2,3),(1,4),(2,4)]
    @test partition(tied,paths)==Dict(e=>[i] for (i,e) in enumerate(paths))

    # End-to-end with two incident panels per selected parent.
    # The open sides of the panels do not subdivide those parents.
    y=Point[(0,0,0),(.5,0,0),(1,0,0),(.25,d,0),(.75,d,0),(1.25,d,0)]
    for (X,edges,want) in ((p,pin,split),(y,bridge,isolated))
        X=copy(X)
        F=NTuple{3,Int}[]
        for (k,(a,b)) in enumerate(edges)
            m=(X[a][1]+X[b][1])/2
            push!(X,Point(m,1+.055k,.03k),Point(m,.024k,1+.072k))
            push!(F,(a,b,length(X)-1),(b,a,length(X)))
        end
        analysis=MeshAnalysis(X,F)
        ids=[analysis.panels.sides[j][1] for j in 1:2:length(F)]
        @test analysis.panels.edges[ids]==edges
        mask=falses(length(analysis.panels.edges))
        mask[ids].=true
        h=ray_segments(analysis,mask)
        source=Dict(id=>k for (k,id) in enumerate(ids))
        @test Dict(edge=>sort([source[i] for i in v]) for (edge,v) in zip(h.edges,h.sources))==want
        s=decide(analysis,.1)
        auto=ray_segments(analysis,.1)
        @test auto==ray_segments(analysis,s.ray)
        @test all(v->isempty(intersect(v,ids[1:3])) || isempty(intersect(v,ids[4:6])),auto.sources)
    end
end
