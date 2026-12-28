using Random, Test, MeshCreases

@testset "Convex samples and all straight chords" begin
    # A full 3 × 3 × 3 grid on the boundary contains an interior
    # witness in each supporting plane, including every cube side.
    X = [(x,y,z) for x in -1:1 for y in -1:1 for z in -1:1 if (x,y,z) != (0,0,0)]
    all_pairs(n) = [(i,j,1) for i in 1:n for j in 1:i-1]
    F = all_pairs(length(X))
    @test_throws UndefKeywordError convex_chords(X,F)
    @test_throws ArgumentError convex_chords(X,F;exact_boundary=false)
    check(P,T) = convex_chords(P,T; exact_boundary=true)
    corners = filter(p -> all(!iszero,p), X)
    unsampled = check(corners,all_pairs(8))
    @test count(==(:interior),unsampled.decision) == 4
    @test count(==(:undecided),unsampled.decision) == 24
    for ((i,j),p) in zip(unsampled.edges,unsampled.possible)
        n = count(==(true), corners[i] .== corners[j])
        @test p == (crease=n==2, seam=n>0, interior=true)
    end
    for P in [X, reverse(X), shuffle(MersenneTwister(403),X)]
        for scale in (1.0, nextfloat(0.0), floatmax(Float64))
            Y = [Tuple(scale .* p) for p in P]
            s = check(Y,F)
            @test s.edges == facet_edges(Y,F).edges
            @test decisions(s) == s.decision
            @test decisions(s) !== s.decision
            @test length(s.edges)==325
            for (k,(i,j)) in enumerate(s.edges)
                same = [l for l in 1:3 if P[i][l] == P[j][l] != 0]
                n = length(same)
                @test s.decision[k] === (:interior,:seam,:crease)[n+1]
                @test s.possible[k] == (crease=n==2,seam=n==1,interior=n==0)
                ids = filter(!iszero,s.witnesses[k])
                @test length(ids)==n
                for axis in same
                    @test any(v -> P[v][axis]==P[i][axis] && sum(abs,P[v])==1,ids)
                end
            end
        end
    end

    # Neither padding a flat cloud nor deleting a facet interior witness
    # may manufacture information about a second supporting plane.
    flat = [(0,0,0),(2,0,0),(2,2,0),(0,2,0),(1,0,0),(1,1,0)]
    p = check(flat,all_pairs(6))
    at(s,i,j) = s.possible[only(findall(==(minmax(i,j)),s.edges))]
    @test at(p,1,3) == (crease=false,seam=true,interior=false)
    @test at(p,1,2) == (crease=true,seam=true,interior=false)
    @test at(p,3,4) == (crease=true,seam=true,interior=false)
    partial = check(flat,all_pairs(5))
    @test at(partial,1,3) == (crease=false,seam=true,interior=true)
    @test at(partial,1,2) == (crease=true,seam=true,interior=false)
    @test at(partial,3,4) == (crease=true,seam=true,interior=true)
    z = [(i,2i,-3i) for i=0:4]
    @test all(v -> v==(crease=true,seam=true,interior=false), check(z,all_pairs(5)).possible)
    @test only(check(z,[(1,1,2)]).possible)==(crease=true,seam=true,interior=true)
    @test isempty(check(z,[(1,1,1)]).possible)
    @test check(hcat(collect.(X)...),hcat(collect.(F)...)).decision == check(X,F).decision
    @test check(vcat(X,[(0,0,0)]),F).decision == check(X,F).decision
    @test_throws ArgumentError check(vcat(X,[(0,0,0)]),all_pairs(27))
    @test_throws ArgumentError check([(1//3,0,0),flat[1],flat[3]],[(1,2,3)])
    @test_throws ArgumentError check([(big(2)^70+1,0,0),flat[1],flat[3]],[(1,2,3)])
end

@testset "Confirmed segments require a complete and consistent design" begin
    P = [(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(-0.,0.,0.)]
    F = [(1,2,3),(5,3,4)]
    a = MeshAnalysis(P,F)
    before = decide(a,1.).ray
    @test_throws ArgumentError confirmed_segments(a)
    @test_throws ArgumentError confirmed_segments(a;exact_convex_boundary=true)
    labels = [(2,5)=>:crease, (2,3)=>:crease, (3,4)=>:crease, (4,1)=>:crease, (3,5)=>:seam]
    rim = ray_segments(a,[e != (1,3) for e in a.panels.edges])
    @test confirmed_segments(a,labels) == rim
    @test confirmed_mask(a,labels) isa BitVector
    @test ray_segments(a,confirmed_mask(a,labels)) == rim
    @test_throws ArgumentError confirmed_mask(a,labels[1:4])
    @test confirmed_segments(a,Dict(labels)) == rim
    @test confirmed_segments(a,[labels; (1,3)=>:seam]) == rim
    @test confirmed_segments(a,labels;exact_convex_boundary=true) == rim
    for extra in [(5,1)=>:seam, (1,3)=>:crease, (1,5)=>:crease, (1,0)=>:seam,
                  (1,6)=>:seam, (true,3)=>:seam, (1.0,3)=>:seam, (2,4)=>:seam,
                  (2,3)=>:undecided, (2,3)=>missing, (2,3)=>false, 1=>:crease, :seam]
        @test_throws ArgumentError confirmed_segments(a,Any[labels...,extra])
    end
    @test decide(a,1.).ray == before
    @test convex_chords(a;exact_boundary=true).decision ==
        convex_chords(P,F;exact_boundary=true).decision
    @test_throws ArgumentError convex_chords(a;exact_boundary=false)

    # Each square has a central witness. Spokes are seams. No label
    # supplied by a user can contradict one of these straight segments.
    X = [(x,y,z) for x in -1:1 for y in -1:1 for z in -1:1 if sum(abs,(x,y,z)) in (1,3)]
    T = NTuple{3,Int}[]
    for (i,p) in enumerate(X)
        sum(abs,p)==1 || continue
        k = only(findall(!iszero,collect(p)))
        ring = [v for (v,q) in enumerate(X) if q[k]==p[k] && v!=i]
        for v in ring, w in ring
            v<w && count(identity,X[v] .!= X[w])==1 && push!(T,(i,v,w))
        end
    end
    b = MeshAnalysis(X,T)
    s = convex_chords(b;exact_boundary=true)
    @test count(==(:crease),s.decision)==12
    @test count(==(:seam),s.decision)==24
    @test confirmed_mask(b;exact_convex_boundary=true) == (s.decision .== :crease)
    @test length(confirmed_segments(b;exact_convex_boundary=true).edges)==12
    @test_throws ArgumentError confirmed_segments(b,[s.edges[findfirst(==(:seam),s.decision)]=>:crease];
                                                  exact_convex_boundary=true)
    # A long side and its two subdivisions cannot encode opposite
    # decisions on their common intervals.
    C = [(0.,0.,0.),(2.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)]
    c = MeshAnalysis(C,[(1,2,4),(1,5,3),(3,5,2)])
    @test_throws ArgumentError confirmed_segments(c,
        [e => (e==(1,2) ? :crease : :seam) for e in c.panels.edges])
    @test length(confirmed_segments(c,
        [e => (maximum(e)<=3 ? :crease : :seam) for e in c.panels.edges]).edges)==2
    unsupported = MeshAnalysis([(0,0,0),(1,0,0),(2,0,0)],[(1,2,3)])
    @test_throws ArgumentError confirmed_segments(unsupported,
        [e=>:crease for e in unsupported.panels.edges])
end

@testset "Consistent labels before and after stitching" begin
    X = [(0.,0.,0.),(1.,0.,0.),(2.,0.,0.),(0.,1.,0.),(0.,0.,1.)]
    A = MeshAnalysis(X,[(1,2,4),(2,3,4),(2,1,5),(3,2,5),(1,4,5),(3,5,4)])
    c = convex_chords(A;exact_boundary=true)
    short = findall(e -> maximum(e)<=3,c.edges)
    @test length(short)==2
    @test c.same[short]==fill(first(short),2)
    @test all(i -> !c.possible[i].interior,short)
    partial = [e => (e==(1,2) ? :crease : :seam) for e in c.edges]
    @test count(confirmed_mask(A,partial))==1
    @test_throws ArgumentError confirmed_mask(A,partial;exact_convex_boundary=true)
    both = [e => (maximum(e)<=3 ? :crease : :seam) for e in c.edges]
    @test count(confirmed_mask(A,both;exact_convex_boundary=true))==2
    for F in ([(1,3,4),(1,2,3)],[(1,2,4),(2,3,4),(1,2,3)])
        a = MeshAnalysis(X,F)
        for exact in (true,false), long in (true,false)
            design = [e => ((e==(1,3)) == long && maximum(e)<=3 ? :crease : :seam)
                      for e in a.panels.edges]
            @test_throws ArgumentError confirmed_mask(a,design;exact_convex_boundary=exact)
        end
    end
end

@testset "Exact input at higher precision than the ambient arithmetic" begin
    X = Tuple[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    F = [(1,3,5),(2,4,6),(1,7,3)]
    q = BigFloat(1;precision=512)
    near = setprecision(BigFloat,512) do
        q-ldexp(q,-300)
    end
    @test near<1 && Float64(near)==1
    @test_throws ArgumentError convex_chords([X; [(near,0,0)]],F;exact_boundary=true)
    @test convex_chords([X; [(q,0,0)]],F;exact_boundary=true).vertex[7]==1
end

@testset "Confirmed sides preserve thin triangles" begin
    target = Set([(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)])
    for h in (0x1p-5,0x1p-35,0x1p-42,0x1p-50), witnesses in (false,true)
        X = [(0.,0.,0.),(2.,0.,0.),(1.,h,0.),(0.,0.,1.)]
        F = [(1,2,4),(2,3,4),(3,1,4),(1,3,2)]
        if witnesses
            faces = NTuple{3,Int}[]
            for (i,j,k) in F
                push!(X,(X[i].+X[j].+2 .*X[k])./4)
                v = length(X)
                append!(faces,[(i,j,v),(j,k,v),(k,i,v)])
            end
            F = faces
        end
        a = MeshAnalysis(X,F)
        assignment = witnesses ? () : [e=>:crease for e in target]
        s = confirmed_segments(a,assignment;exact_convex_boundary=true)
        @test Set(s.edges)==target
        @test length(s.edges)==6
        @test all(e==a.panels.edges[only(ids)] for (e,ids) in zip(s.edges,s.sources))
        @test count(confirmed_mask(a,assignment;exact_convex_boundary=true))==6
    end
end

@testset "Representable dyadics and gradual underflow" begin
    bins = [nextfloat(0.),prevfloat(floatmin(Float64)),nextfloat(1.),-floatmax(Float64)]
    for bits in (16,53,256), mode in (RoundNearest,RoundDown,RoundUp)
        setprecision(BigFloat,bits) do
            setrounding(BigFloat,mode) do
                for d in bins
                    X = Tuple[(Rational{BigInt}(d),0,0),(d,0.,0.),(0,1,0)]
                    @test convex_chords(X,[(1,2,3)];exact_boundary=true).vertex==[1,1,3]
                end
            end
        end
    end
    X = [(nextfloat(0.),0.,0.),(0.,0.,0.),(1.,0.,0.),(0.,1.,0.)]
    T = [(1,3,4),(1,2,4)]
    a = MeshAnalysis(X,T)
    @test length(unique(convex_chords(a;exact_boundary=true).vertex)) == 4
    start = get_zero_subnormals()
    try
        if set_zero_subnormals(true) && get_zero_subnormals()
            @test_throws ArgumentError MeshAnalysis(X,T)
            @test_throws ArgumentError convex_chords(X,T;exact_boundary=true)
            @test_throws ArgumentError convex_chords(a;exact_boundary=true)
        end
    finally
        set_zero_subnormals(start)
    end
end

@testset "One convex solid satisfying all chord constraints" begin
    # Vertex 1 meets three faces. (1,4) and (1,6)
    # are face diagonals and (1,2) is the intervening hull edge.
    X = [(i,j,k) for i in 0:1 for j in 0:1 for k in 0:1]
    F = [(i,j,i) for i in 1:8 for j in i+1:8]
    check(facts) = convex_chords(X,F;exact_boundary=true,constraints=facts)
    @test_throws ArgumentError check(nothing)
    edges = check(()).edges
    id(e) = only(findall(==(e),edges))
    left,right,common = (1,4),(1,6),(1,2)
    @test check([left=>:seam,right=>:seam]).decision[id(common)] == :crease
    @test check([left=>:seam,common=>:seam]).decision[id(right)] == :interior
    @test_throws ArgumentError check([left=>:seam,right=>:seam,common=>:seam])
    @test_throws ArgumentError check([left=>:seam,reverse(left)=>:interior])
    @test_throws ArgumentError check([(1,8)=>:seam])
    @test_throws ArgumentError check([(1,8)=>:untested])
    @test_throws ArgumentError check([(1,1)=>:interior])
    @test_throws ArgumentError check([(:a,:b)=>:interior])
    @test_throws ArgumentError check([left=>:crease])
    @test_throws ArgumentError check([common=>:interior,right=>:seam])
    # Enumerate activation of the two facet planes and 0, 1 or 2
    # more independent supports touching only the common edge.
    label(n) = n==0 ? :interior : n==1 ? :seam : :crease
    combinations = [(label(x),label(y),label(x+y+z)) for x in 0:1 for y in 0:1 for z in 0:2]
    for trial in Iterators.product(ntuple(_ -> (:unknown,:crease,:seam,:interior),3)...)
        keep = [i for i in 1:3 if trial[i]!=:unknown]
        tuples = [t for t in combinations if all(i -> t[i]==trial[i],keep)]
        facts = [(left,right,common)[i]=>trial[i] for i in keep]
        if isempty(tuples)
            @test_throws ArgumentError check(facts)
        else
            result = check(facts)
            for (i,e) in enumerate((left,right,common))
                legal = Set(t[i] for t in tuples)
                options = result.possible[id(e)]
                @test keys(options) == (:crease,:seam,:interior)
                @test Set(k for (k,v) in pairs(options) if v) == legal
            end
        end
    end
    A = MeshAnalysis(X,[(1,2,4),(1,4,3),(1,5,6),(1,6,2),(1,3,7),(1,7,5),
                        (5,7,8),(5,8,6),(3,4,8),(3,8,7),(2,6,8),(2,8,4)])
    choices = [e => (count(identity,X[e[1]] .!= X[e[2]])==1 ? :crease : :seam)
               for e in A.panels.edges if e ∉ (left,right,common)]
    facts = [left=>:seam,right=>:seam]
    @test_throws ArgumentError confirmed_mask(A,choices;constraints=facts)
    @test_throws ArgumentError confirmed_mask(A,choices;constraints=nothing)
    @test_throws ArgumentError confirmed_mask(A,nothing)
    @test count(confirmed_mask(A,choices;exact_convex_boundary=true,constraints=facts))==12
    @test_throws ArgumentError confirmed_segments(A,[choices; common=>:seam];
                                                   exact_convex_boundary=true,constraints=facts)
end
