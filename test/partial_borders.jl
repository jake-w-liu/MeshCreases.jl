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

@testset "Flat and folded partial joins with two free ends" begin
    x = Point[(0,0,0),(4,0,0),(1,2,0),(1,0,0),(2,0,0),(1.25,-2,0),
              (3,0,0),(2.5,-2,1)]
    parents = [(1,2),(4,5),(5,7)]
    for faces in ([(1,2,3),(5,4,6),(7,5,8)],[(8,5,7),(6,4,5),(3,2,1)])
        a = MeshAnalysis(x,faces)
        ids = [only(findall(==(e),a.panels.edges)) for e in parents]
        address = Dict(id=>k for (k,id) in enumerate(ids))
        spans(h) = Dict(e=>sort([address[i] for i in v]) for (e,v) in
            zip(h.edges,h.sources) if any(in(ids),v))
        design = [e=>(e in parents ? :crease : :seam) for e in a.panels.edges]
        m = confirmed_mask(a,design)
        @test Set(findall(m)) == Set(ids)
        whole = Dict((1,4)=>[1],(2,7)=>[1],(4,5)=>[1,2],(5,7)=>[1,3])
        @test spans(confirmed_segments(a,design)) == whole
        @test spans(ray_segments(a,m)) == whole
        auto = ray_segments(a,.125)
        @test Set(Iterators.flatten(auto.sources)) == Set(findall(decide(a,.125).ray))
        @test spans(auto) == Dict((1,4)=>[1],(2,7)=>[1],(5,7)=>[1,3])
        for i in 2:3
            onlychild = falses(length(m))
            onlychild[ids[i]] = true
            @test spans(ray_segments(a,onlychild)) == Dict(parents[i]=>[i])
        end
        design[ids[2]] = (4,5)=>:seam
        @test_throws ArgumentError confirmed_mask(a,design)
        @test ray_segments(a,.125) == auto
    end
end

@testset "Slit tolerance follows the shorter rim" begin
    F = [(1,2,3),(5,4,6)]
    # The long host can dwarf both the neighboring panel and
    # the opening. Only the separation across the runs matters.
    for (u,g) in ((2.0^-38,2.0^-48),(2.0^-42,2.0^-49))
        for perm in ((1,2,3),(2,3,1),(3,1,2)), p in (-960,0,960)
            pose(a,b,c) = ntuple(i -> ldexp((a,b,c)[perm[i]],p),3)
            X = [pose(-1.,0.,0.),pose(1.,0.,0.),pose(0.,1.,0.),
                 pose(-u,0.,g),pose(u,0.,g),pose(0.,-u,g)]
            A = MeshAnalysis(X,F)
            for (factor,expected) in ((8.,[true,true]),(32.,[true,false]))
                w = ldexp(factor*g,p)
                s = decide(A,w)
                @test s.ray[[1,4]] == expected
                @test all(==(:undecided),s.decision[[1,4]])
                @test ray_segments(A,w)==ray_segments(A,s.ray)
            end
        end
    end
    # Either slit can represent a single straight joint after
    # export. The same absolute opening is much wider compared
    # with the shorter of the two guest borders.
    for g in (2.0^-22,2.0^-19), half in (0.75,0.03125)
        X = [(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),
             (-half,-g,0.),(half,-g,0.),(0.,-half,0.)]
        A = MeshAnalysis(X,F)
        wide = g > 2e-6*(2half)
        @test decide(A,8g).ray[[1,4]] == [wide,wide]
        @test decide(A,32g).ray[[1,4]] == [wide,false]
    end
end

@testset "Mutual subdivisions do not anchor separated borders" begin
    for (u,v,t,slope) in ((2,3,.11,0.),(3,5,.11,0.),(3,5,.12,.33))
        X = NTuple{3,Float64}[]
        F = NTuple{3,Int}[]
        g = 1.4e-7
        for (n,l,r,y,h,s) in ((u,-1.,1.,0.,.8125,0.),
                              (v,1-2t-1.25,1-2t,-g,-.671875,slope))
            k = length(X)
            append!(X,[(l+(r-l)*i/n,y,0.) for i in 0:n])
            push!(X,((l+r)/2,y+h,h*s))
            for i in 1:n
                a,b = k+i,k+i+1
                push!(F,iszero(k) ? (a,b,length(X)) : (b,a,length(X)))
            end
        end
        a = MeshAnalysis(X,F)
        # Each original border was subdivided differently. No original
        # endpoint of one side lies on or belongs to the other.
        @test length(only(a.groups).profile.base.mesh.facets) == length(F)
        for wave in (.26,2.5e-8)
            d = decide(a,wave)
            rims = first.(d.sides)
            @test all(==(:undecided),d.decision[rims])
            @test all(==(:joint),d.reason[rims])
            if !iszero(slope)
                @test all(d.ray[rims])
            end
        end
    end
end

@testset "Fitting a shared border after a split leaves its source in doubt" begin
    for g in (0.,1.33e-7), slope in (0.,.27)
        # Shared ends with a possible opening in the middle.
        X = [(-1.,0.,0.),(1.,0.,0.),(0.,.8125,0.),
             (0.,-g,0.),(0.,-.671875-g,-.671875slope)]
        a = MeshAnalysis(X,[(1,2,3),(4,1,5),(2,4,5)])
        for wave in (.26,2.5e-8)
            d = decide(a,wave)
            rims = first.(d.sides)
            @test all(==(:undecided),d.decision[rims])
            @test all(==(:joint),d.reason[rims])
            @test all(==(!iszero(slope)),d.ray[rims])
        end
    end
    # Connecting the fans by other faces does not close this slit.
    g = 1.4e-7
    X = [(-1.,0.,0.),(1.,0.,0.),(0.,.8125,0.),(-.59,-g,0.),
         (.66,-g,0.),(.035,-.671875-g,0.),(-1.,-.5,0.)]
    a = MeshAnalysis(X,[(1,2,3),(5,4,6),(1,7,4),(4,7,6)])
    for wave in (.26,2.5e-8)
        d = decide(a,wave)
        rims = first.(d.sides[1:2])
        @test all(==(:undecided),d.decision[rims])
        @test all(==(:joint),d.reason[rims])
    end
end

@testset "A slit sees the opposite wall through subdivisions" begin
    # Rotating and renumbering the panels can change the nearest
    # partner within one rim. Its inward direction stays the same.
    for mode in (:fan,:filled,:tip,:ridge,:third), slope in (0.,.375,-.375)
        g = 2.0^-23
        X = Point[(-1,0,0),(1,0,0),(0,.8125,0),
                  (-.625,-g,0),(0,-g,0),(.625,-g,0),
                  (-.5,-g-.625,-.625slope),(.5,-g-.625,-.625slope)]
        F = [(1,2,3),(5,4,7),(6,5,8)]
        if mode === :fan
            X[5] += Point(.08,0,0)
            F[3] = (6,5,7)
            pop!(X)
        elseif mode !== :tip
            push!(F,(5,7,8))
            mode === :ridge && (X[8] += Point(0,0,.12))
            if mode === :third
                append!(X,Point[(-.42,-g/2,0),(.52,-g/2,0),(.1,-g/2,.6)])
                push!(F,(9,10,11))
            end
        end
        for spin in (false,true)
            rot(p) = Point(6p[1]+2p[2]-3p[3],2p[1]+3p[2]+6p[3],-3p[1]+6p[2]-2p[3])/7
            pts = spin ? [rot(p)+Point(2,1,-3) for p in X] : X
            A = MeshAnalysis(pts,spin ? reverse(reverse.(F)) : F)
            b = only(A.groups)
            E = b.profile.base
            s = decide(A,.26)
            i = only(findall(==((1,2)),s.edges))
            k = only(q for (id,q) in b.mapping if id==i)
            edge = only(q for (id,q) in E.parts if id==k)
            @test s.decision[i] === :undecided
            @test s.reason[i] === :joint
            if mode in (:ridge,:third)
                @test E.joints[edge] == Inf
                @test s.ray[i]
            else
                @test E.joints[edge] ≈ atan(abs(slope)) atol=1e-13
                @test s.ray[i] == !iszero(slope)
            end
        end
    end
end

@testset "Thin panels at the midpoint of a split rim" begin
    # A dyadic construction and two exact rotations. The narrow
    # triangle lies on the same plane as both neighbors unless a
    # single corner is raised, independently of the tilt of the plane.
    u = ldexp.(Point(11325871,15242423,-7350003),-24)
    v = ldexp.(Point(14000432,-7497241,4423440),-24)
    g = 0x1p-23
    for kind in (:flat,:tilt,:kink,:third), pose in (1,2)
        d,h = 0x1p-16,.625
        slope = kind === :tilt ? 0x1p-22 : 0.
        bump = kind === :kink ? 0x1p-42 : 0.
        X = Point[-u,u,.8125v,-.625u-g*v,-g*v,.625u-g*v,
                  -d*u-(h+g)*v+Point(0,0,slope),
                   d*u-(h+g)*v+Point(0,0,slope+bump)]
        F = [(1,2,3),(5,4,7),(6,5,8),(5,7,8)]
        if kind === :third
            append!(X,[-.25u-g*v/2,.25u-g*v/2,Point(0,0,.5)-g*v/2])
            push!(F,(9,10,11))
        end
        Y = [pose==1 ? Point(-p[1],p[2],-p[3]) : Point(p[2],p[3],p[1]) for p in X]
        a = MeshAnalysis(Y,F)
        m = only(a.groups).profile.base.mesh
        _,faces = MC.gap_runs(m)
        @test isempty(faces) == (kind === :kink)
        i = only(findall(==((1,2)),a.panels.edges))
        for w in (.26,2.5e-8)
            s = decide(a,w)
            @test s.decision[i] === :undecided
            @test s.ray[i] == any(v -> i in v,ray_segments(a,w).sources)
            @test s.ray[i] == (kind in (:third,:kink) || (kind === :tilt && w==2.5e-8))
        end
    end
end

@testset "Separate thin panels sharing the tip of a slit" begin
    u = ldexp.(Point(11325871,15242423,-7350003),-24)
    v = ldexp.(Point(14000432,-7497241,4423440),-24)
    g,h = 0x1p-23,0x1p-16
    for pose in (1,2), kink in (false,true)
        # Raise both tips together for one tilted half-plane.
        # Moving just one by a much smaller distance breaks it.
        z,t = kink ? (0.,0x1p-42) : (0x1p-22,0x1p-22)
        X = Point[-u,u,.8125v,-.625u-g*v,-g*v,.625u-g*v,
                  -.3125u-(h+g)*v+Point(0,0,z),.125u-(h+g)*v+Point(0,0,t)]
        Y = [pose==1 ? Point(-p[1],p[2],-p[3]) : Point(p[2],p[3],p[1]) for p in X]
        a = MeshAnalysis(Y,[(1,2,3),(5,4,7),(6,5,8)])
        group = only(a.groups)
        E = group.profile.base
        side(p) = only(findall(==(p),a.panels.edges))
        piece(p) = only(e for (j,e) in E.parts if j==Dict(group.mapping)[side(p)])
        e,l,r = piece((1,2)),piece((4,5)),piece((5,6))
        found = [first(E.mesh.neighbors[i]) for i in (e,l,r)]
        facing = Dict(e=>l,l=>e,r=>e)
        @test MC.gap_tip(E.mesh,facing,e,l,found) === (kink ? :split : :uniform)
        if kink
            @test E.joints[e] == Inf
            @test decide(a,.26).ray[side((1,2))] && decide(a,2.5e-8).ray[side((1,2))]
        end
        i = side((1,2))
        @test decide(a,.26).decision[i] === :undecided
        if !kink
            @test !decide(a,.26).ray[i]
            @test decide(a,2.5e-8).ray[i]
        end
    end
end

@testset "A common strip can run parallel to neither rim" begin
    # Both lines miss the opposite lip by over two parts per million
    # of its shorter length. The x axis fits all four ends to one.
    X = Point[(-1.,-1.425e-6,0.),(1.,1.425e-6,0.),(0.,.937498575,0.),
              (.25,.225e-6,0.),(1.75,-1.425e-6,0.),(1.,-1.171874775,0.)]
    a = MeshAnalysis(X,[(1,2,3),(5,4,6)])
    @test isempty(only(a.groups).reaches)
    @test !any(decide(a,.44).ray[[1,4]])
    @test all(decide(a,6e-7).ray[[1,4]])

    # Both chords pass through the narrow band, but the two
    # interior vertices push the required width above 2e-6.
    X = Point[(-1.375,0,0),(.07,6e-7,0),(1.125,0,0),(-.125,.9375,0),
              (-.34375,-1e-6,0),(.22,-1.75e-6,0),(.65625,-1e-6,0),(.15625,-.781251,0)]
    F = [(1,2,4),(2,3,4),(6,5,8),(7,6,8)]
    v = cross(X[2]-X[1],X[6]-X[1])
    @test norm(v) > 2e-6*maximum(norm,(X[2]-X[1],X[6]-X[1],X[6]-X[2]))
    for R in (X, [Point(-p[3],p[2],p[1]) for p in X])
        a = MeshAnalysis(R,F)
        @test length(only(a.groups).reaches)==4
        for w in (.44,4e-7)
            s = decide(a,w)
            ids = first.(s.sides)
            @test all(==(:undecided),s.decision[ids])
            @test s.ray[ids] == [true,true,w<.44,w<.44]
        end
    end
end

@testset "Collapsed sides and narrow fins beside mixed partial joins" begin
    X = [(0.,0.,0.),(24.,0.,0.),(12.,6.,0.),
         (1.,0.,0.),(4.,0.,0.),(2.5,-2.,0.),
         (6.,0.,0.),(12.,0.,0.),(9.,-4.,3.)]
    F = [(1,2,3),(5,4,6),(8,7,9)]
    # A flat contact on [1,4] and a fold on [6,12]. Adding an
    # unrelated collapsed triangle cannot open the flat interval.
    for tail in ([(17.,0.,0.),(18.,0.,0.),(18.,0.,0.)],
                 [(17.,0.,0.),(18.,0.,0.),(17.5,0.,0.)],
                 [(1.5,0.,0.),(3.25,0.,0.),(2.25,0.,0.)])
        a = MeshAnalysis(vcat(X,tail),vcat(F,[(10,11,12)]))
        @test all(haskey(a.rims,i) for i in (1,4,7))
        for wave in (1/16,128.)
            h = ray_segments(a,wave)
            # [6,12] reaches the midpoint. Its inclination
            # atan(3/4) exceeds the short-wave cutoff only.
            want = Set([(1,4),(5,7),(2,8)])
            wave == 1/16 && push!(want,(7,8))
            @test Set(e for (e,v) in zip(h.edges,h.sources) if 1 in v) == want
            @test any(7 in v for v in h.sources) == (wave==1/16)
            @test all(v -> 4 ∉ v,h.sources)
            @test Set(Iterators.flatten(h.sources)) == Set(findall(decide(a,wave).ray))
            want = falses(length(a.panels.edges))
            want[4] = true
            @test ray_segments(a,want) == (edges=[(4,5)],sources=[[4]])
        end
    end

    # Local width 3 normalizes to 1.5. The height of the fin in
    # that frame is 1.5k eps, compared with 3k eps / 16 for the
    # assembly. A third wall resolved locally excludes the join.
    for k in (64,96,196,256,320,960)
        Y = vcat(X,[(2.5,0.,3k*eps())])
        a = MeshAnalysis(Y,vcat(F,[(4,5,10)]))
        @test isempty(a.rims) == (1.5k > 128)
        h = ray_segments(a,1/16)
        @test any(1 in v && first(e)==1 for (e,v) in zip(h.edges,h.sources))
        opens = any(1 in v && min(Y[p][1],Y[q][1]) < 2.5 < max(Y[p][1],Y[q][1])
                    for ((p,q),v) in zip(h.edges,h.sources))
        @test opens == (1.5k > 128)
    end
end

@testset "A longer side can face different rims at its midpoint" begin
    # Two remote creases have angles atan(1/2) and pi/4.
    # At the midpoint the opposite panel is flat, even if the
    # nearest gap partner is a different panel.
    X = [(0.,0.,0.),(24.,0.,0.),(12.,6.,0.),
         (1.,0.,0.),(4.,0.,0.),(2.5,-2.,0.),
         (5.,0.,0.),(9.,0.,0.),(7.,-2.,1.),
         (13.,0.,0.),(11.,-3.,0.),
         (15.,0.,0.),(16.,0.,0.),(15.5,-1.,-1.),
         (19.,0.,0.),(22.,0.,0.),(20.5,-2.,0.)]
    arms = [(1,2,3),(4,5,6),(7,8,9),(8,10,11),(12,13,14),(15,16,17)]
    for spin in (false,true)
        sim(x,y,z) = (2x+2y-z+81,-x+2y+2z-39,2x-y+2z+11)
        Y = spin ? [sim(p...) for p in X] : X
        F = spin ? reverse(reverse.(arms)) : arms
        a = MeshAnalysis(Y,F)
        ids = [only(findall(==((i,j)),a.panels.edges)) for (i,j,k) in arms]
        for (w,keep) in ((1/16,[3,5]),(96.,[5]),(128.,Int[]))
            wave = (spin ? 3 : 1)*w
            s = decide(a,wave)
            h = ray_segments(a,wave)
            @test all(==(:undecided),s.decision[ids])
            @test all(==(:joint),s.reason[ids])
            @test findall(s.ray[ids]) == [1;keep]
            @test Set(e for (e,v) in zip(h.edges,h.sources) if first(ids) in v) ==
                  Set([(1,4),(5,7),(10,12),(13,15),(2,16)])
            for j in keep
                e = a.panels.edges[ids[j]]
                @test only(v for (q,v) in zip(h.edges,h.sources) if q==e) == [ids[j]]
            end
        end
    end
end

@testset "Apertures in a plate" begin
    function check_opening(X,F,small,large)
        counts = Dict{Tuple{Int,Int},Int}()
        for t in F, k in 1:3
            e = minmax(t[k],t[mod1(k+1,3)])
            counts[e] = get(counts,e,0)+1
        end
        rim = Set(e for (e,n) in counts if n==1)
        a = MeshAnalysis(X,F)
        s = decide(a,small)
        r = ray_segments(a,small)
        @test Set(s.edges[s.kind .== :boundary]) == rim
        @test Set(s.edges[s.ray]) == Set(r.edges) == rim
        @test Set(Iterators.flatten(r.sources)) == Set(findall(s.ray))
        @test all(i -> s.decision[i] === :undecided ||
                  (s.edges[i] in rim)==(s.decision[i] === :crease),eachindex(s.edges))
        t = decide(a,large)
        @test Set(t.edges[t.ray]) == Set(ray_segments(a,large).edges)
        return Set(t.edges[t.ray])
    end

    # Subdivide the two lips independently. The four outer sides
    # and the ends of the slot remain exposed at both wavelengths.
    for (top,bottom) in ((8,1),(1,8),(1,1),(8,8),(19,3),(64,1))
        X = Point.([(-1,-1,0),(9,-1,0),(9,1.125,0),(-1,1.125,0)])
        append!(X,[Point(8i/bottom,0,0) for i in 0:bottom])
        append!(X,[Point(8*(1-i/top),.125,0) for i in 0:top])
        e,f = 5,5+bottom
        g,h = f+1,f+1+top
        F = [(1,2,e),(2,3,f),(4,3,g),(1,4,h),(1,e,h),(3,g,f)]
        append!(F,[(2,i,i+1) for i in e:f-1])
        append!(F,[(4,i,i+1) for i in g:h-1])
        @test check_opening(X,F,1.,4.) == Set([(1,2),(2,3),(3,4),(1,4),(e,h),(f,g)])
    end

    # An island leaves a thin gap on all four sides. Both rims
    # must change together at the width of this gap.
    square(a,b) = Point.([(a,a,0),(b,a,0),(b,b,0),(a,b,0)])
    for gap in (1/128,1/1024)
        X = vcat(square(-1,2),square(0,1),square(gap,1-gap))
        F = [(9,10,11),(11,12,9)]
        for i in 1:4
            j = mod1(i+1,4)
            push!(F,(i,j,i+4),(j,j+4,i+4))
        end
        @test check_opening(X,F,.01,1.) == Set([(1,2),(2,3),(3,4),(1,4)])
    end

    # Neither this L nor the U has its average boundary point
    # opposite all the panels around the hole.
    for extra_arm in (false,true)
        x = [-2.,-1.,0.,.5,1.5,2.5,3.5,4.,5.,6.]
        y = [-2.,-1.,0.,.5,1.5,2.5,3.5,4.5,5.5,6.5]
        X = [Point(p,q,0) for p in x for q in y]
        F = NTuple{3,Int}[]
        for i in 0:8,j in 0:8
            (2<=i<7 && j==2 || 2<=j<7 && (i==2 || extra_arm && i==6)) && continue
            a = 10i+j+1
            b,c,d = a+10,a+11,a+1
            isodd(i+j) ? push!(F,(a,b,c),(a,c,d)) : push!(F,(a,b,d),(b,c,d))
        end
        long = check_opening(X,F,.01,16.)
        @test length(long) == (extra_arm ? 42 : 40)
    end
end

function tilted_ring(n,gap,slope)
    points = Point[]
    faces = NTuple{3,Int}[]
    for (a,b,h) in ((-1.,2.,0.),(0.,1.,0.),(gap,1-gap,slope))
        corners = Point.([(a,a,h*a),(b,a,h*b),(b,b,h*b),(a,b,h*a)])
        for i in 1:4, j in 0:n-1
            push!(points,corners[i]+(j/n)*(corners[mod1(i+1,4)]-corners[i]))
        end
    end
    push!(points,Point(.5,.5,slope/2))
    for j in 1:4n
        k = mod1(j+1,4n)
        push!(faces,(j,k,j+4n),(k,k+4n,j+4n),(j+8n,k+8n,12n+1))
    end
    return points,faces
end

@testset "Printed plate around a separate insert" begin
    # Both projected widths exceed half the nominal gap at
    # these tilts. Neither projection reaches twice the gap.
    R = (@SMatrix [2. 2. -1.; -1. 2. 2.; 2. -1. 2.])/3
    offset = Point(.1125,-.02218,.076)
    gap = 1/256
    for n in (1,4,16), slope in (0.,.003,-.003), power in (-22,0,22)
        X,F = tilted_ring(n,gap,slope)
        outer = Set(minmax(i,mod1(i+1,4n)) for i in 1:4n)
        inner = Set(minmax(i+j,mod1(i+1,4n)+j) for i in 1:4n for j in (4n,8n))
        points = [ldexp.(round.(R*x+offset;sigdigits=6),power) for x in X]
        faces = power==0 ? F : reverse(reverse.(F))
        a = MeshAnalysis(points,faces)
        for factor in (8,32)
            wave = ldexp(factor*gap,power)
            s = decide(a,wave)
            expected = factor==8 ? union(outer,inner) : outer
            @test Set(s.edges[s.ray]) == expected
            @test all(i -> s.decision[i]===:undecided,findall(in(inner),s.edges))
            @test Set(Iterators.flatten(ray_segments(a,wave).sources)) == Set(findall(s.ray))
        end
    end
end
