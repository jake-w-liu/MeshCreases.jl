@testset "A flat contact removes only its own interval" begin
    for e in (-48,-42,-20,-2), copies in (false,true)
        u = ldexp(1.,e)
        X = [(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),
             (-u,0.,0.),(u,0.,0.),(0.,-u,0.)]
        F = [(1,2,3),(5,4,6)]
        copies && append!(F,reverse.(F))
        a = MeshAnalysis(X,F)
        for wave in (1.,u/16)
            s = decide(a,wave)
            @test all(==(:undecided),s.decision[[1,4]])
            @test s.ray[1] && !s.ray[4]
            auto = ray_segments(a,wave)
            @test [(e,v) for (e,v) in zip(auto.edges,auto.sources) if 1 in v || 4 in v] ==
                  [((1,4),[1]),((2,5),[1])]
            @test length(auto.edges)==6
            # A drawing can request the seam explicitly.
            mask = falses(length(s.ray))
            mask[4] = true
            @test ray_segments(a,mask) == (edges=[(4,5)],sources=[[4]])
            @test ray_segments(a,wave) == auto
        end
    end

    X = [(0.,0.,0.),(6.,0.,0.),(1.,2.,0.),(2.,0.,0.),(4.,0.,0.),
         (3.,-2.,0.),(5.,-2.,2.)]
    F = [(1,2,3),(5,4,6),(2,5,7)]
    a = MeshAnalysis(X,F)
    s = decide(a,.25)
    h = ray_segments(a,.25)
    @test s.ray[[1,4,7]] == [true,false,true]
    @test [(e,v) for (e,v) in zip(h.edges,h.sources) if 1 in v] ==
          [((1,4),[1]),((2,5),[1,7])]
    @test all(i -> s.ray[i] == any(v -> i in v,h.sources),eachindex(s.ray))

    # A thin gap, a point, an overlap on the same side of the
    # line, an internal side and a three-sheet junction are different.
    for kind in (:gap,:point,:same,:internal,:third)
        Y = copy(X)
        G = F[1:2]
        if kind === :gap
            Y[4:6] = [(x,y,eps()) for (x,y,z) in Y[4:6]]
        elseif kind === :point
            Y[5] = (4.,-1.,0.)
        elseif kind === :same
            Y[6] = (3.,2.,0.)
        elseif kind === :internal
            push!(G,(2,1,7))
        else
            push!(G,(4,5,7))
        end
        @test isempty(MeshAnalysis(Y,G).rims)
    end
end

@testset "A partial join needs supported sources and distinct incident faces" begin
    u = 0x1p-48
    X = [(-1.,0.,0.),(0.,0.,0.),(-.5,1.,0.),
         (-u,0.,0.),(u,0.,0.),(0.,-u,0.),(2.,-1.,0.),(1.,-2.,1.)]
    for attached in (true,false), copies in (false,true)
        F = [(1,2,3),(5,4,6)]
        attached && push!(F,(6,7,8))
        copies && append!(F,reverse.(F))
        a = MeshAnalysis(X,F)
        for wave in (u/16,1.)
            s = decide(a,wave)
            g = ray_segments(a,wave)
            @test s.ray[1] && s.ray[4] == !attached
            @test [(e,v) for (e,v) in zip(g.edges,g.sources) if 1 in v] == [((1,4),[1])]
            @test ((2,5) in g.edges) == !attached
            @test Set(Iterators.flatten(g.sources)) == Set(findall(s.ray))
            full = ray_segments(a,s.ray)
            @test Set(Iterators.flatten(full.sources)) == Set(findall(s.ray))
            if attached
                mask = copy(s.ray)
                mask[4] = true
                @test_throws ArgumentError ray_segments(a,mask)
            end
        end
    end

    # A short fin is tall enough in isolation. After losing it at
    # group scale, a recount leaves only one supported face on (1,2).
    b = 0x1p-15
    Y = [(-b,0.,0.),(b,0.,0.),(0.,b,0.),(-b/2,0.,0.),(b/2,0.,0.),
         (0.,-b,0.),(1.,1.,0.),(-1.,1.,.5),(0.,0.,u)]
    for extra in ((1,2,9),(2,1,2),(5,4,9),(3,2,1))
        a = MeshAnalysis(Y,[(1,2,3),(5,4,6),(3,7,8),extra])
        regular = extra in ((3,2,1),(2,1,2))
        @test isempty(a.rims) == !regular
        if !regular
            @test ray_segments(a,u/16) == ray_segments(a,decide(a,u/16).ray)
        end
    end
end

@testset "Partial rays use the representatives of stitched vertices" begin
    u = 0x1p-34
    F = [(1,2,3),(5,4,6),(7,8,9)]
    for z in (0.,2.), outside in (true,false)
        X = [(0.,0.,0.),(6.,0.,0.),(1.,2.,0.),(2.,0.,0.),(4.,0.,0.),(3.,-2.,z)]
        append!(X,outside ? [(0.,u,0.),(1.,2+u,0.),(-2.,1.,0.)] :
                            [(2.,-u,0.),(3.,-2-u,z),(1.,-1.,z/2)])
        a = MeshAnalysis(X,F)
        auto = ray_segments(a,.5)
        @test (7,9) in auto.edges
        @test (outside ? (4,7) : (1,7)) in auto.edges
        @test all(e -> !((outside ? 1 : 4) in e),auto.edges)
        @test allunique(auto.edges) && all(allunique,auto.sources)
        @test Set(Iterators.flatten(auto.sources)) == Set(findall(decide(a,.5).ray))
    end
    # Both end remainders can collapse while a central fold
    # retains both sources on the same pair of representatives.
    for z in (0.,2.), copies in (false,true)
        X = [(0.,0.,0.),(6.,0.,0.),(1.,2.,0.),(u,0.,0.),(6+u,0.,0.),(3.,-2.,z)]
        G = F[1:2]
        copies && append!(G,reverse.(G))
        a = MeshAnalysis(X,G)
        s = decide(a,.5)
        @test s.ray[[1,4]] == fill(z>0,2)
        auto = ray_segments(a,.5)
        @test all(e -> 1 ∉ e && 5 ∉ e,auto.edges)
        @test all(e -> e[1] != e[2],auto.edges)
        @test allunique(auto.edges) && all(allunique,auto.sources)
        @test Set(Iterators.flatten(auto.sources)) == Set(findall(s.ray))
        want = falses(length(s.ray))
        want[[1,4]] .= true
        @test ray_segments(a,want) == (edges=[(2,4)],sources=[[1,4]])
        if z>0
            @test auto.sources[only(findall(==((2,4)),auto.edges))] == [1,4]
        end
    end
end

@testset "Exposure at a partial positive gap" begin
    # No supported crease mark follows from a possible manufacturing
    # split. The longer rim has a free tail even at the coarse wave.
    for e in (-38,-9), k in (-990,0,990), rotated in (false,true)
        u = ldexp(1.,e)
        g = u/128
        pose(x,y,z) = ldexp.(rotated ? (z-1.5,x+1,y+2) : (x,y,z),k)
        X = [pose(-1.,0.,0.),pose(1.,0.,0.),pose(0.,1.,0.),
             pose(-u,0.,g),pose(u,0.,g),pose(0.,-u,g)]
        T = [(1,2,3),(5,4,6)]
        a = MeshAnalysis(X,T)
        @test isempty(a.rims)
        for (wave,tiny) in ((8g,true),(16g,false),(1.,false))
            w = ldexp(wave,k)
            s = decide(a,w)
            @test all(==(:undecided),s.decision[[1,4]])
            @test s.ray[[1,4]] == [true,tiny]
            h = ray_segments(a,w)
            @test h == ray_segments(a,s.ray)
            @test ((1,2) in h.edges) && (((4,5) in h.edges)==tiny)
        end
    end
    # A smaller declared distance tolerance resolves the same gap.
    u = 1/16
    g = u/128
    X = [(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),(-u,0.,g),(u,0.,g),(0.,-u,g)]
    T = [(1,2,3),(5,4,6)]
    @test analyze_edges(X,T,32g).ray[[1,4]] == [true,false]
    @test all(analyze_edges(X,T,32g;settings=Settings(tolerance=1/128)).ray[[1,4]])
    # Complete corresponding lips remain under the gap model.
    X[4:6] = [(-1.,0.,g),(1.,0.,g),(0.,-1.,g)]
    @test !any(analyze_edges(X,T,8g).ray[[1,4]])
end

@testset "Changing either end of an open projection" begin
    # Two equal chords meet a laterally varying slot. Neither can
    # supply a unique longest direction. For the skew case, choosing
    # one displacement can change the ray when the order reverses.
    for kind in (:equal,:skew)
        a,g,s=1/64,1/16,1/8
        if kind===:equal
            X=[(-1.,-a,0.),(1.,a,0.),(0.,1.,0.),(s-1,-g+a,0.),(s+1,-g-a,0.),(s,-1.,0.)]
            wave=2.
        else
            X=[(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),(s-.5,-.005,.015),(s+.5,-.023,.027),(s,-1.,0.)]
            wave=.244
        end
        selected=Vector{Bool}[]
        for tag in 0:3
            turn(x,y,z) = tag==0 ? (x,y,z) : tag==1 ? (-x,-y,z) :
                            tag==2 ? (y,-x,z) : (-y,x,z)
            T = [(1,2,3),(5,4,6)]
            isodd(tag) && (T=reverse(reverse.(T)))
            r=analyze_edges([turn(p...) for p in X],T,wave)
            indices=[only(findall(==(e),r.edges)) for e in ((1,2),(4,5))]
            @test all(==(:undecided),r.decision[indices])
            push!(selected,r.ray[indices])
        end
        @test allequal(selected)
    end
end

@testset "A slot of unequal width at its two ends" begin
    X=[(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),(-.375,-.018,.010),(.625,-.018,.024),(.125,-1.,.017)]
    F=[(1,2,3),(5,4,6)]
    # The displacement at the first endpoint alone gives two
    # different answers when the input is turned through 180 degrees.
    for w in (.316,1.)
        a = analyze_edges(X,F,w)
        b = analyze_edges([(-x,-y,z) for (x,y,z) in X],F,w)
        @test a.ray[1] && a.ray==b.ray
        @test a.ray[4]==(w==.316)
        @test all(==(:undecided),a.decision[[1,4]])
    end
end
