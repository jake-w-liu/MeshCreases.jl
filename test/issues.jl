@testset "Contacts beyond local panel incidence" begin
    F = [(1,2,3),(4,5,6)]
    T = Point[(0,0,0),(6,0,0),(0,6,0)]
    samples = [
        ([(0,0,0),(6,0,0),(0,6,0)], true),     # duplicate
        ([(0,0,0),(6,0,0),(1,2,0)], true),     # overlap on one side
        ([(0,0,0),(6,0,0),(1,-2,0)], false),   # continuation
        ([(0,0,0),(6,0,0),(1,0,2)], false),    # fold
        ([(0,0,0),(-1,1,0),(-1,-2,0)], false), # only the origin
        ([(0,0,0),(2,1,0),(2,-1,0)], true),
        ([(0,0,0),(3,1,1),(3,1,-1)], true),
        ([(0,0,0),(-3,1,1),(-3,1,-1)], false),
        ([(-1,2,0),(7,2,0),(7,3,0)], true),    # no vertex inside
        ([(3,0,0),(3,1,1),(3,-1,1)], true),    # hanging node
        ([(5,5,0),(1,2,1),(2,1,1)], false),
        ([(-2,1,0),(9,1,0),(9,1,1)], true),
        ([(1,1,1),(3,1,1),(2,4,1)], false)]
    for (U,hit) in samples, power in (-1074,0,1020), order in (F,reverse.(reverse(F)))
        X = [ldexp.(p,power) for p in vcat(T,Point.(U))]
        s = mesh_issues(X,order)
        @test isempty(s.degenerate_faces)
        @test s.intersections == (hit ? [(1,2)] : Tuple{Int,Int}[])
        @test s.panels.kind == facet_edges(X,order).kind
    end
    # A one-unit clearance is distinct from contact, even when the
    # exponents of the coordinates span the entire Float64 range.
    lo,hi = nextfloat(0.),floatmax()
    for z in (0.,lo)
        X = Point[(-hi,0,0),(hi,0,0),(0,hi,0),(1,1,z),(1,2,z),(2,1,z)]
        @test isempty(mesh_issues(X,F).intersections) == (z>0)
    end
    X = Point[(0,0,0),(1,0,0),(0,1,0),(0,0,-0.),(-1,0,0),(0,-1,0)]
    s = mesh_issues(X,[F; (2,1,5); (1,4,4)])
    @test s.disconnected_vertices == [1]
    @test s.degenerate_faces == [3,4]
    @test isempty(s.intersections)
    @test s.panels.vertex[4] == 1
    # Joining the two fans by a third triangle closes the gap at 1.
    @test isempty(mesh_issues(X,[F; (1,3,5)]).disconnected_vertices)
    @test mesh_issues(X,[(1,1,1)]).degenerate_faces == [1]
    for b in (box((1.,2.,3.),3),cylinder(1.,2.,13,3,3))
        s = mesh_issues(b.points,b.triangles)
        @test isempty(s.degenerate_faces)
        @test isempty(s.disconnected_vertices)
        @test isempty(s.intersections)
    end
end

@testset "Automatic rays always have a supporting segment" begin
    P = Point[(0,0,0),(1,0,0),(.5,0,0),(0,1,0),(0,2,0),(.5,1e-17,0)]
    a = MeshAnalysis(P,[(1,2,3),(1,2,4),(2,3,6),(4,4,5)])
    s = decide(a,1.)
    @test Set(findall(s.ray)) == Set(a.panels.sides[2])
    @test ray_segments(a,1.) == ray_segments(a,s.ray)
    @test all(==(:undecided),s.decision[.!s.ray])
    @test count(==(:boundary),s.kind[.!s.ray]) == 2
end

@testset "Subnormal triangles are not straight paths" begin
    for q in (-1074,-1072,-1070,-1024,-1022,0,1000), n in (4,5,8,16), side in (-1,0,1)
        X = [ldexp.(x,q) for x in Point[(0,0,0),(1,0,0),(n,side,0)]]
        D = Dict((1,2)=>[1],(1,3)=>[2],(2,3)=>[3])
        h = MC.split_ray_overlaps(D,X)
        if iszero(side)
            @test Dict(e=>sort(v) for (e,v) in h) == Dict((1,2)=>[1,2],(2,3)=>[2,3])
        else
            @test h == D
        end
    end
    X = [ldexp.(x,-1074) for x in Point[(0,0,0),(1,0,0),(4,1,0)]]
    a = MeshAnalysis(X,[(1,2,3)])
    s = decide(a,nextfloat(0.))
    @test all(s.ray)
    @test Set(ray_segments(a,s.ray).edges) == Set(s.edges)
end

@testset "Distinguish crossings from boundary contact" begin
    P = Point[(0,0,0),(4,0,0),(0,4,0)]
    for (Q,inside) in (([(1,1,0),(1,2,0),(2,1,0)],true),
                       ([(1,1,0),(2,2,1),(3,1,1)],false),
                       ([(2,-1,0),(2,1,0),(2,1,1)],false),
                       ([(2,-1,0),(2,1,0),(2,-1,-1)],false),
                       ([(1,1,-1),(1,1,1),(2,1,0)],true))
        X = vcat(P,Point.(Q))
        @test MC.extra_contact(X,(1,2,3),(4,5,6))
        @test MC.extra_contact(X,(1,2,3),(4,5,6);interior=true) == inside
    end
    # The first sheet crosses both neighbors. Reorienting these
    # open panels cannot define a new exterior through the overlap.
    X = Point[(2,-2,0),(0,1,0),(-2,2,0),(2,0,0),(1,0,0),(0,-2,0),
              (-2,0,0),(-2,-2,0),(-1,0,0),(0,0,0)]
    F = [(1,2,3),(4,5,6),(6,6,7),(4,4,7),(8,9,10)]
    r = analyze_edges(X,F,1.)
    @test length(mesh_issues(X,F).intersections)==2
    @test all(r.ray[r.kind.===:boundary])
    for q in (-1074,0,1020)
        Y = [ldexp.(Point(x[2],-x[3],-x[1]),q) for x in X]
        s = analyze_edges(Y,F,ldexp(1.,q))
        @test s.decision == r.decision
        @test s.ray == r.ray
        @test s.reason == r.reason
    end
end

@testset "The exact input check retains contacts within the rim allowance" begin
    F = [(1,2,3),(4,5,6)]
    for d in (1,2,3), q in (-1074,0,1010)
        P = Point[(0,0,0),(1000,0,0),(0,1000,0),(0,d,0),(1000,d,0),(0,d-1000,0)]
        X = [ldexp.(x,q) for x in P]
        r = mesh_issues(X,F)
        @test r.intersections == r.interior_intersections == [(1,2)]
        @test MC.crosses_cores(X,F...) == (d>2)
        @test all(==(d>2), MeshAnalysis(X,F).crossed)
    end
    X = Point[(0,0,0),(4,0,0),(0,4,0),(2,0,0),(1,-1,0),(3,-1,0)]
    h = mesh_issues(X,[F;reverse(F[1])])
    @test h.intersections == [(1,2),(1,3),(2,3)]
    @test h.interior_intersections == [(1,3)]
end

@testset "A tip touching the midpoint leaves the side exposed" begin
    X = Point[(-1,1,0),(1,1,0),(-2,2,0),(-1,0,0),(0,1,0),(2,0,0)]
    F = [(1,2,3),(4,5,6)]
    for e in (-1,1), s in (-1,1), k in 1:3
        Y = [circshift(x .* Point(e,s,e*s),k) for x in X]
        r = analyze_edges(Y,F,1.)
        i = r.sides[1][1]
        @test r.kind[i] == :boundary
        @test r.decision[i] == :undecided && r.reason[i] == :joint
        @test r.ray[i]
        @test isempty(mesh_issues(Y,F).interior_intersections)
    end
end

@testset "A half-side projection stays a gap after rotations" begin
    X = Point[(1,0,0),(2,-1,0),(2,0,0),(1,-1,0),(0,2,0),(-2,0,0)]
    for e in (-1,1), s in (-1,1), k in 1:3
        Y = [circshift(x .* Point(e,s,e*s),k) for x in X]
        for F in ([(1,2,3),(4,5,6)],[(2,1,3),(5,4,6)],[(1,2,3),(5,4,6)],[(2,1,3),(4,5,6)])
            gaps = MC.find_gaps(Y, F, collect(1:6), collect(1:6), MC.ALLOWANCE*pi/3)
            @test get(gaps,1,0) == 4
        end
    end
end

@testset "Prefer a parallel continuation to an equally near oblique side" begin
    X = Point[(0,4,0),(1,3,0),(0,1,0),(1,4,0),(4,0,0),(4,1,0),(3,3,0)]
    F = [(1,2,3),(2,4,5),(6,4,7)]
    for t in (1,2,3), orient in (-1,1), o in ([1,4,7], [1,7,4], [4,7,1], [7,4,1])
        Y = [circshift(v .* Point(orient,1,orient),t) for v in X]
        gaps = MC.find_gaps(Y,F,o,collect(1:7),MC.ALLOWANCE*pi/3)
        @test get(gaps,1,0)==7
    end
end

@testset "A transverse facet meeting the midpoint has no wall along the edge" begin
    X = Point[(2,0,0),(2,2,2),(1,1,0),(0,2,0),(1,0,1),(4,0,2)]
    for e in (-1,1), s in (-1,1), k in 1:3
        Y = [circshift(x .* Point(e,s,e*s),k) for x in X]
        r = analyze_edges(Y,[(1,2,3),(4,5,6)],1.)
        i = r.sides[1][1]
        @test r.kind[i] == :boundary
        @test r.decision[i] == :undecided && r.reason[i] == :joint
        @test r.ray[i]
    end
end

@testset "A shared wall with different triangulations remains internal" begin
    A = box((1,1,1),4)
    for B in (box((1,1,1),3), box((1,1,1),5; irregular=Dice(20)))
        U,G = together(A,moved(B,x->x+Point(1,0,0)))
        for patch in (false,true)
            X,F = copy(U),copy(G)
            if patch
                # A separate open fan shares a corner of the first solid.
                n = length(X)
                append!(X,Point[(0,0,0),(-1,0,0),(0,-1,0),(-1,-1,0),(-.1,-.1,0),(-.1,-1,0)])
                push!(F,(n+1,n+2,n+3),(n+4,n+5,n+6))
            end
            A0 = MeshAnalysis(X,F)
            s = decide(A0,.3)
            rim = [i for (i,(a,b)) in enumerate(s.edges) if X[a][1]==X[b][1]==1 &&
                   any(k -> X[a][k]==X[b][k] && X[a][k] in (0,1),2:3)]
            @test !isempty(rim)
            @test !any(A0.crossed[rim])
            @test !any(s.ray[rim])
            @test all(==(:undecided),s.decision[rim])
            @test any(A0.crossed) == patch
        end
    end
end

@testset "Panel turns are independent of winding and face order" begin
    rng = Xoshiro(6891)
    setprecision(256) do
        for exponent in (-260,0,260), δ in (0.,1e-11,.03,1.), _ in 1:8
            a,b,c,d = [ldexp.(randn(rng,Point),exponent) for _ in 1:4]
            d = 2a-c+δ*(d-b)
            x,y,z,w = map(p -> BigFloat.(p), (a,b,c,d))
            u = y-x
            n = cross(u,z-x)
            angle = atan(abs(dot(n,w-x))*norm(u),-dot(n,cross(u,w-x)))
            hinges = [MC.panel_hinge(i,j,k,l) for (i,j) in ((a,b),(b,a))
                       for (k,l) in ((c,d),(d,c))]
            @test allequal(hinges)
            @test abs(last(first(hinges))-angle) <= 128eps()
        end
    end
end

@testset "A fork with two equally good continuations" begin
    for y in (.25,.26)
        X = Point[(0,0,0),(1,0,0),(-1,.25,.125),(-1,-y,.125)]
        m = Evidence(X,[(1,2,3),(1,2,4)]).mesh
        lines = findall(t -> 1 in t,m.edges)
        crease = BitVector(minmax(e...)==(1,2) for e in m.edges)
        for order in (lines,reverse(lines),circshift(lines,1))
            e = MC.continuation(m,1,order,crease,Settings())
            @test y==.25 ? e==0 : e>0 && minmax(m.edges[e]...)==(1,3)
        end
    end
end

@testset "Independently exported borders and their ray endpoints" begin
    rng = Xoshiro(79254401)
    for gap in (2.0^-23,2.0^-20,2.0^-13)
        X = Point[(0,0,0),(1,0,0),(.18,1,0),(0,-gap,0),(1,-gap,0),(.85,-gap,1)]
        F = [(1,2,3),(4,6,5)]
        # Smallest gap lies within the weld radius. At the next scale
        # both sides remain but the two wall borders could be copies.
        # Only the widest slot resolves both physical creases.
        joined = gap == 2.0^-23
        open = gap == 2.0^-13
        for n in 0:7
            q = n==0 ? Matrix{Float64}(I,3,3) : random_rotation(rng)
            p = n==0 ? collect(1:6) : randperm(rng,6)
            v = invperm(p)
            G = [map(i->v[i],f) for f in F]
            isodd(n) && (G = reverse(reverse.(G)))
            a = MeshAnalysis([Point(q*X[i]) for i in p],G)
            s = decide(a,.31)
            key(e) = minmax(p[e[1]],p[e[2]])
            cols = findall(e -> key(e) in ((1,2),(4,5)), s.edges)
            @test length(cols)==2 && all(s.ray[cols])
            @test all(==(open ? :crease : :undecided),s.decision[cols])
            @test all(==(open ? :none : :joint),s.reason[cols])
            h = ray_segments(a,s.ray)
            pieces = Dict(key(e)=>sort(key.(s.edges[i])) for (e,i) in zip(h.edges,h.sources))
            # A collapsed panel can hide a boundary in the input
            # map. The opposite wall must still see its close neighbor.
            dirty = vcat(G,[(v[1],v[2],v[1])])
            b = MeshAnalysis([Point(q*X[i]) for i in p],dirty)
            t = decide(b,.31)
            @test t.decision[findfirst(e -> key(e)==(4,5), t.edges)] == (open ? :crease : :undecided)
            @test t.decision[findfirst(e -> key(e)==(1,2), t.edges)] === :undecided
            @test ray_segments(b,t.ray).edges == h.edges
            if joined
                @test sort(collect(keys(pieces))) == [(1,2),(1,3),(1,6),(2,3),(2,6)]
                @test pieces[(1,2)] == [(1,2),(4,5)]
            else
                @test sort(collect(keys(pieces))) == [(1,2),(1,3),(2,3),(4,5),(4,6),(5,6)]
                @test all(k -> pieces[k] == [k], keys(pieces))
            end
        end
    end
end

@testset "Independent wall orientations on the two sides of a joint" begin
    rng = Xoshiro(10917)
    g = 2.0^-26
    for dz in (0.,1e-9,.47), third in (false,true)
        # Offset the ends so matching vertices cannot close the slit.
        # Only the first two plates face one another across it.
        X = Point[(-1,0,0),(1,0,0),(.3,1,0),(-.77,-g,0),(.91,-g,0),
                  (.2,-1,dz),(-.51,-g/2,0),(.69,-g/2,0),(.1,-g/2,1)]
        F = [(1,2,3),(4,6,5)]
        third && push!(F,(7,8,9))
        for n in 0:15
            q = n==0 ? Matrix{Float64}(I,3,3) : Matrix(qr(randn(rng,3,3)).Q)
            a = MeshAnalysis([Point(q*x) for x in X],F)
            s = decide(a,.31)
            cols = findall(e -> minmax(e...) in ((1,2),(4,5)),s.edges)
            @test length(cols)==2
            @test all(==(:undecided),s.decision[cols])
            @test all(==(:joint),s.reason[cols])
            @test all(==(third || dz>.1),s.ray[cols])
            @test all(==(third || dz>0),decide(a,1e-9).ray[cols])
            if !third
                group = only(a.groups)
                b = group.profile.base
                h = Dict(group.mapping)
                parts = Dict(b.parts)
                @test all(i -> isapprox(b.joints[parts[h[i]]],atan(dz,1-g);atol=1e-13),cols)
            end
        end
    end
end

@testset "Discarded panels cannot hide a crossing or add a wall" begin
    X = Point[(0,0,0),(4,0,0),(0,4,0),(1,1,0),(1,2,0),(2,1,0),
              (0,-4,0),(0,-4,1),(3,1,0),(2,0,0)]
    for (v,kind,ray) in ((0,:boundary,true),(7,:seam,false),
                         (8,:crease,true),(9,:overlap,false))
        F = [(1,2,3),(4,5,6)]
        iszero(v) || push!(F,(2,1,v))
        base = MeshAnalysis(X,F)
        s = decide(base,.71)
        @test s.kind[1] == kind
        @test s.ray[1] == ray
        h = ray_segments(base,s.ray)
        for discarded in ([(2,1,1)],[(2,1,10)],[(2,2,1),(1,2,10)])
            for G in (vcat(F,discarded),vcat(discarded,F))
                a = MeshAnalysis(X,G)
                t = decide(a,.71)
                k = only(findall(==((1,2)),t.edges))
                @test t.kind[k] === :degenerate && isnan(t.turn[k])
                @test t.decision[k] === :undecided
                @test t.ray[k] == ray
                @test Set(ray_segments(a,t.ray).edges) == Set(h.edges)
            end
        end
    end
    # Four real arms, two coincident and two opposed. A zero-area
    # triangle along the joint cannot turn it into an exterior crease.
    G = [(1,2,3),(2,1,7),(1,2,8),(2,1,8)]
    for F in (G,vcat(G,[(2,1,10)]))
        a = MeshAnalysis(X,F)
        @test 1 in a.flat_joints
        @test !decide(a,.71).ray[1]
    end
end

@testset "Distinct copies with indistinguishable local distances" begin
    # The smaller positive coordinate is lost when the local origin
    # is subtracted. In the source frame it is closer to the center
    # for positive offsets and farther away for negative offsets.
    for exponent in (700,1019), step in (nextfloat(0.),2.0^-300,1.), sign in (-1,1)
        a = ldexp(1.,exponent)
        points = Point[(-a,0,0),(0,0,0),(step,0,0),(a,0,0),(sign*a/2,a,0)]
        for p in (collect(1:5),[3,4,1,5,2])
            X = points[p]
            original = sortperm(X;by=Tuple)
            source = view(X,original)
            Y,_ = MC.local_frame(source)
            vertex = collect(eachindex(X))
            i,j = findfirst(==(points[2]),source), findfirst(==(points[3]),source)
            @test Y[i] == Y[j]
            vertex[j] = i
            representative = MC.segment_vertices(original,source,Y,sum(Y)/length(Y),vertex)
            @test p[representative[i]] == (sign>0 ? 3 : 2)
        end
    end
end
