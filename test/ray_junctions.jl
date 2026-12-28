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

@testset "One ray endpoint on every arm of a stitched junction" begin
    F = [(1,2,3),(2,1,4),(5,6,7)]
    for d in (2.0^-35,-2.0^-35,2.0^-6), flip in (false,true)
        X = [(-2.,0.,0.),(2.,0.,0.),(0.,1.,0.),(0.,-1.,0.),
             (-2.,0.,d),(2.,0.,d),(0.,0.,sign(d)+d)]
        a = flip ? MeshAnalysis([(-x,y,-z) for (x,y,z) in X],reverse(reverse.(F))) :
                   MeshAnalysis(X,F)
        p = a.panels
        design = [e=>:crease for e in p.edges]
        original = confirmed_segments(a,design)
        @test Set(original.edges)==Set(p.edges)
        mask = confirmed_mask(a,design)
        joined = ray_segments(a,mask)
        # The two fin vertices are the copies closer to the group center.
        base = only(findall(==((5,6)),joined.edges))
        if abs(d)<2.0^-6
            @test Set(p.edges[joined.sources[base]])==Set([(1,2),(5,6)])
            @test (1,2) ∉ joined.edges
        else
            @test p.edges[joined.sources[base]]==[(5,6)]
            @test (1,2) in joined.edges
        end
        for sides in p.sides
            selected = falses(length(mask))
            selected[collect(sides)] .= true
            h = ray_segments(a,selected)
            @test Set(Iterators.flatten(h.sources))==Set(sides)
            @test length(h.edges)==3
            @test all(v -> count(e -> v in e,h.edges)==2,Iterators.flatten(h.edges))
        end
    end

    # One arm is divided at vertex 5. The fin side must connect to
    # the same end as the nearest subdivision and both adjacent panels.
    X = [(-6.,0.,0.),(6.,0.,0.),(0.,5.,0.),(-3.,0.,0.),(2.,0.,0.),
         (-2.,-3.,0.),(nextfloat(-3.),0.,0.),(4.,0.,0.),(3.,0.,3.)]
    a = MeshAnalysis(X,[(1,2,3),(5,4,6),(7,8,9)])
    fin = falses(length(a.panels.edges))
    fin[collect(last(a.panels.sides))] .= true
    @test Set(ray_segments(a,fin).edges)==Set([(5,7),(5,8),(7,9),(8,9)])
    literal = confirmed_segments(a,[e=>:crease for e in a.panels.edges])
    @test (4,7) in literal.edges
end

@testset "Resolved overlap before a junction endpoint changes" begin
    e=2.0^-27
    X=[(-2.,0.,0.),(2.,0.,0.),(0.,1.,-2.),(0.,-1.,-2.),
       (-2.,0.,e),(2.,0.,e),(0.,0.,1+e),(-1.5,0.,.25+e),(-.5,0.,.75+e),(-1.,0.,1.25+e)]
    F=[(1,2,3),(2,1,4),(5,6,7),(8,9,10)]
    for reflect in (false,true)
        a=reflect ? MeshAnalysis([(-x,y,-z) for (x,y,z) in X],reverse(reverse.(F))) :
                    MeshAnalysis(X,F)
        p=a.panels
        parents(h,e)=Set(p.edges[h.sources[only(findall(==(e),h.edges))]])
        drawing=[edge=>:crease for edge in p.edges]
        literal=confirmed_segments(a,drawing)
        stitched=ray_segments(a,confirmed_mask(a,drawing))
        for h in (literal,stitched)
            @test parents(h,(8,9))==Set([(5,7),(8,9)])
            @test parents(h,(7,9))==Set([(5,7)])
        end
        @test parents(literal,(5,8))==Set([(5,7)])
        @test parents(stitched,(1,8))==Set([(5,7)])
        @test (1,7) ∉ stitched.edges
        # The same pieces must remain on the fin when only its
        # three sources are active.
        fin = ray_segments(a,[all(in(5:7),edge) for edge in p.edges])
        @test parents(fin,(8,9))==Set([(5,7)])
        @test parents(fin,(1,8))==Set([(5,7)])
        @test parents(fin,(7,9))==Set([(5,7)])
        automatic=ray_segments(a,1.)
        @test (8,9) ∉ automatic.edges
        @test parents(automatic,(1,8))==Set([(5,7)])
        @test parents(automatic,(7,9))==Set([(5,7)])
    end
end

@testset "An unresolved step cannot move a cut through the next one" begin
    e=2.0^-27
    for start in (0.,4.)
        next=start==0. ? 1. : -1.
        x=MeshCreases.Vec3[(start,0,0),(4-start,0,0),(start+next*e/8,0,0),
                           (start+next*3,0,0),(start+next*e,e,0)]
        @test isnothing(MeshCreases.junction_path(x,[1,3,4,2],Dict(1=>5)))
    end
end

@testset "Transfer a subdivision through a shorter junction" begin
    # Three long copies meet three short copies on their common arm
    # at z=e. Only the short copy at z=3e has an interior overlap of
    # its own. Every mask must preserve both levels of the subdivision.
    e=2.0^-28
    for flat in (false,true)
        X=[(-6.,0.,0.),(6.,0.,0.),(-1.,5.,-5.),
           (-6.,0.,e),(6.,0.,e),(.5,-3.,-4+e),
           (-6.,0.,2e),(6.,0.,2e),(.25,0.,2+2e),
           (-4.,0.,e),(4.,0.,e),(-2.,1.,1+e),
           (-4.,0.,3e),(4.,0.,3e),(-1.,2.,1+3e),
           (-4.,0.,4e),(4.,0.,4e),(0.,0.,-3+4e),
           (-1.,0.,3e),(-2.,0.,3e),flat ? (-1.5,-2.,-1+3e) : (-1.5,1.,-2+3e)]
        F=[(i,i+1,i+2) for i in 1:3:length(X)]
        a=MeshAnalysis(X,F)
        ids=first.(a.panels.sides)
        source=Dict(id=>k for (k,id) in enumerate(ids))
        bases(h)=Dict(key=>sort!([source[i] for i in src]) for (key,src) in
            zip(h.edges,h.sources) if any(in(ids),src))
        edges=[(1,10),(10,20),(19,20),(11,19),(2,11)]
        long=collect(1:3)
        both=collect(1:6)
        allarms=collect(1:7)
        covered=[long,both,allarms,both,long]
        for arm in (long,both,allarms,[1],[4],[7])
            mask=falses(length(a.panels.edges))
            mask[ids[arm]].=true
            want=Dict(s=>intersect(arm,c) for (s,c) in zip(edges,covered) if !isdisjoint(arm,c))
            @test bases(ray_segments(a,mask))==want
        end
        expected=Dict(zip(edges,covered))
        flat && (expected[(19,20)]=[1,2,3,4,6])
        @test bases(ray_segments(a,.001))==expected
        layout=facet_segments(X,F)
        lit=bases(confirmed_intervals(a,(s=>:crease for s in layout.edges)))
        @test lit==Dict((1,2)=>[1],(4,10)=>[2],(5,11)=>[2],(7,8)=>[3],(10,11)=>[2,4],
            (13,20)=>[5],(14,19)=>[5],(16,17)=>[6],(19,20)=>[5,7])
    end
end

@testset "Cuts of different arms on one assembled base" begin
    # Three full copies, with finite transverse displacement. The last
    # two triangles each share part of a different original copy.
    e = 2.0^-28
    f = [(i,i+1,i+2) for i in 1:3:15]
    for h in (-1.,1.), flip in (true,false)
        x = [(-4.,0.,0.),(4.,0.,0.),(0.,3.,-2.),
             (-4.,0.,e),(4.,0.,e),(0.,-3.,-2+e),
             (-4.,0.,2*e),(4.,0.,2*e),(0.,0.,2+2*e),
             (-3.,0.,e),(h,0.,e),((h-3)/2,2.,-1+e),
             (-h,0.,2*e),(3.,0.,2*e),((3-h)/2,1.,1+2*e)]
        y = flip ? [(-u,v,-w) for (u,v,w) in x] : x
        a = MeshAnalysis(y,flip ? reverse(reverse.(f)) : f)
        parents = [only(findall(==((i,j)),a.panels.edges)) for (i,j,_) in f]
        # Each open interval must have exactly the selected parents.
        # Test the two short arms alone, with a full arm, and the
        # automatic path. A masked child still supplies its cuts.
        for take in ([2], [4,5], [1,2,3,4,5], nothing)
            mask = falses(length(a.panels.edges))
            chosen = isnothing(take) ? (1:5) : take
            mask[parents[chosen]] .= true
            s = isnothing(take) ? ray_segments(a,0.001) : ray_segments(a,mask)
            base = [i for (i,p) in enumerate(s.sources) if !isdisjoint(parents,p)]
            ranges = [minmax(x[u][1],x[v][1]) for (u,v,_) in f]
            for t in (-3.5,-2.,0.,2.,3.5)
                want = sort([parents[i] for i in chosen if ranges[i][1]<t<ranges[i][2]])
                spans(u,v) = min(x[u][1],x[v][1]) < t < max(x[u][1],x[v][1])
                @test [s.sources[i] for i in base if spans(s.edges[i]...)] ==
                      (isempty(want) ? Vector{Int}[] : [want])
            end
            if 2 in chosen
                @test length(base)==5
                @test length(Set(Iterators.flatten(s.edges[base])))==6
            end
        end
    end
end

@testset "An exact subdivision and a narrow gap on different arms" begin
    e = 2.0^-28
    f = [(i,i+1,i+2) for i in 1:3:15]
    for dx in (0.,2.0^-36), flip in (true,false)
        x = [(-4.,0.,0.),(4.,0.,0.),(0.,3.,-2.),
             (-4.,0.,e),(4.,0.,e),(0.,-3.,-2+e),
             (-4.,0.,2*e),(4.,0.,2*e),(0.,0.,2+2*e),
             (-3.,0.,e),(0.,0.,e),(-1.5,2.,-1+e),
             (dx,0.,2*e),(3.,0.,2*e),((dx+3)/2,1.,1+2*e)]
        y = flip ? [(-u,v,-w) for (u,v,w) in x] : x
        a = MeshAnalysis(y,flip ? reverse(reverse.(f)) : f)
        ids = [only(findall(==((i,j)),a.panels.edges)) for (i,j,_) in f]
        select = falses(length(a.panels.edges))
        select[ids] .= true
        for s in (ray_segments(a,select),ray_segments(a,.001))
            base = [i for (i,p) in enumerate(s.sources) if !isdisjoint(ids,p)]
            tips = intersect(Set(Iterators.flatten(s.edges[base])),Set((11,13)))
            if iszero(dx)
                @test length(tips)==1
                @test length(base)==4
                @test sort(length.(s.sources[base]))==[3,3,4,4]
            else
                @test tips==Set((11,13))
            end
        end
        # The assembly does not change the literal drawing.
        layout = facet_segments(y,f)
        lit = confirmed_intervals(a,[s=>:crease for s in layout.edges])
        @test (10,11) in lit.edges
        @test (13,14) in lit.edges
        @test y==Tuple.(a.points)
    end
end

@testset "Guards for transfers between displaced copies" begin
    U = SVector{3,Float64}
    mesh = (facets=[(1,2,3)],)
    for p in (-600,0,600)
        w = ldexp(1.,p)
        q = ldexp(w,-28)
        x = U[(0.,0.,0.),(w,0.,0.),(w/2,w,0.),(0.,0.,q)]
        @test MC.safe_stations(x,mesh,[1,2,3],[1,2,3],[4,2,3])
        x[3] = U(w/2,q,0.)
        @test !MC.safe_stations(x,mesh,[1,2,3],[1,2,3],[4,2,3])
        y = U[(0.,0.,0.),(w,0.,0.),(w/2,0.,0.),
              (q,0.,q),(w+q,0.,q),(w/2+q,0.,q)]
        moved = Dict(4=>1,5=>2)
        @test MC.interior_pairs(y,[[1,3,2],[5,6,4]],moved)==[(3,6)]
        y[6] = U(w/2,0.,q)
        @test isempty(MC.interior_pairs(y,[[1,3,2],[5,6,4]],moved))
    end
end

@testset "A bad transfer cannot veto a separate resolved station" begin
    # Two disjoint junctions in the same search box. Prohibit the
    # second transfer by a small altitude or a nearly coincident cut.
    e = 2.0^-28
    X = [(-4.,0.,0.),(4.,0.,0.),(0.,3.,-2.),
         (-4.,0.,e),(4.,0.,e),(0.,-3.,-2+e),
         (-4.,0.,2e),(4.,0.,2e),(0.,0.,2+2e),
         (-3.,0.,e),(0.,0.,e),(-1.5,2.,-1+e),
         (0.,0.,2e),(3.,0.,2e),(1.5,1.,1+2e)]
    for thin in (true,false)
        Y = vcat(X,[(x+8.5,y,z) for (x,y,z) in X])
        if thin
            Y[30] = (10.,e,2e)
        else
            Y[25] = (4.5+3e,0.,e)
        end
        a = MeshAnalysis(Y,[(i,i+1,i+2) for i in 1:3:length(Y)])
        @test length(a.groups)==1
        ids = first.(a.panels.sides)
        bases = ids[1:5]
        mask = [i in ids for i in eachindex(a.panels.edges)]
        expected = Dict((1,10)=>ids[1:3], (2,14)=>ids[1:3],
                        (10,11)=>ids[1:4], (11,14)=>ids[[1,2,3,5]])
        for h in (ray_segments(a,mask),ray_segments(a,.001))
            first_join = Dict(s=>p for (s,p) in zip(h.edges,h.sources) if !isdisjoint(p,bases))
            @test first_join == expected
        end
        # The unsafe junction still needs both distinct tips.
        @test issubset((26,28),Set(Iterators.flatten(ray_segments(a,mask).edges)))
    end
end
