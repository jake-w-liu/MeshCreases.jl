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

@testset "Rounded subdivisions, order and new exact overlaps" begin
    function pieces(X,edges)
        input = Dict(e=>[j] for (j,e) in enumerate(edges))
        return Dict(e=>sort!(unique!(v)) for (e,v) in MC.split_ray_overlaps(input,X))
    end
    d = eps()
    arms = [(1,3),(2,3),(1,4),(2,4)]
    path = [arms;(5,6)]
    X = Point[(0,0,0),(1,0,0),(.25,d,0),(.75,d,0),(.375,d,0),(.625,d,0)]
    # (3,4) is generated only after the two paths are partitioned.
    # It now lies on the exact line through the independent (5,6).
    common = Dict((1,3)=>[1,3],(2,4)=>[2,4])
    split = merge(common,Dict((3,5)=>[2,3],(4,6)=>[2,3],(5,6)=>[2,3,5]))
    separate = merge(common,Dict((3,4)=>[2,3],(5,6)=>[5]))
    @test pieces(X,path) == split
    nearby = copy(X)
    nearby[5:6] = Point[(.375,nextfloat(d),0),(.625,nextfloat(d),0)]
    @test pieces(nearby,path) == separate
    crossing = copy(X)
    crossing[5:6] = Point[(.5,d,-1),(.5,d,1)]
    @test pieces(crossing,path) == separate

    # A single bridge cannot support another approximate merge.
    bridge = [arms;[(i+6,j+6) for (i,j) in arms];(2,7)]
    for h in (0.,d)
        Y = [X;Point[(.125,0,0),(.875,0,0),(.375,d+h,0),(.625,d+h,0)]]
        expected = merge(common,Dict((2,7)=>[9],(7,9)=>[5,7],(8,10)=>[6,8]))
        if h==0
            merge!(expected,Dict((3,9)=>[2,3],(4,10)=>[2,3],(9,10)=>[2,3,6,7]))
        else
            merge!(expected,Dict((3,4)=>[2,3],(9,10)=>[6,7]))
        end
        @test pieces(Y,bridge) == expected
    end

    # Near-tied midpoints on a diagonal can exchange order when
    # one shorter side sorts on its second coordinate.
    edges = [(1,2);arms;(1,5);(2,5)]
    raw = Dict(e=>[j] for (j,e) in enumerate(edges))
    whole = Dict((1,3)=>[1,2,4,6],(3,4)=>[1,3,4,6],
                 (4,5)=>[1,3,5,6],(2,5)=>[1,3,5,7])
    Y = Point[(0,0,0),(1,1,0),(.5,.5+d,0),(nextfloat(.5),.5-d,0),(.75,.75+d,0)]
    @test pieces(Y,edges) == raw
    @test pieces([Point(y,x,z) for (x,y,z) in Y],edges) == raw
    safe = copy(Y)
    safe[4] = Point(.625,.625-d,0)
    @test pieces(safe,edges) == whole
    y = 2.0^24
    drift = Point[(0,y,0),(1,y,0),(.5,y+eps(y),0),
                  (.5+2.0^-34,y-eps(y),0),(.75,y+eps(y),0)]
    @test pieces(drift,edges) == raw
    drift[4] = Point(.5+2.0^-20,y-eps(y),0)
    @test pieces(drift,edges) == whole
    cluster = Point[(0,0,0),(1,0,0),(.5,d,0),(.5+2.0^-28,-d,0),(.5+2.0^-27,d,0)]
    @test pieces(cluster,edges) == whole
    exact = Point[(0,0,0),(1,0,0),(.5,0,0),(nextfloat(.5),0,0),(.75,0,0)]
    @test pieces(exact,edges) == whole

    # Two incident panels on each target side. Confirmed geometry
    # preserves the input, whereas both stitched APIs share sources.
    for (points,parents,want) in ((X,path,split),(nearby,path,separate),(Y,edges,raw))
        V = copy(points)
        F = NTuple{3,Int}[]
        for (k,(a,b)) in enumerate(parents)
            m = (V[a]+V[b])/2
            push!(V,m+Point(.01k,1+.055k,.03k),m+Point(.04k,.024k,1+.072k))
            push!(F,(a,b,length(V)-1),(b,a,length(V)))
        end
        analysis = MeshAnalysis(V,F)
        ids = [analysis.panels.sides[j][1] for j in 1:2:length(F)]
        @test analysis.panels.edges[ids] == parents
        source = Dict(id=>k for (k,id) in enumerate(ids))
        viewof(h) = Dict(e=>sort([source[i] for i in v]) for (e,v) in
            zip(h.edges,h.sources) if any(in(ids),v))
        design = [e=>(e in parents ? :crease : :seam) for e in analysis.panels.edges]
        mask = confirmed_mask(analysis,design)
        @test Set(findall(mask)) == Set(ids)
        @test viewof(confirmed_segments(analysis,design)) ==
              Dict(e=>[j] for (j,e) in enumerate(parents))
        @test viewof(ray_segments(analysis,mask)) == want
        @test viewof(ray_segments(analysis,.1)) == want
        if parents == path
            design[last(ids)] = (5,6)=>:seam
            if points == X
                @test_throws ArgumentError confirmed_mask(analysis,design)
            else
                @test count(confirmed_mask(analysis,design)) == 4
            end
        end
    end
end
