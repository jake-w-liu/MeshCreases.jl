@testset "Projected crease chains" begin
    C = MC.ChainModels
    at(a,b) = C.limits(a,b)
    D(x,y,z) = C.Dir(x,y,z)
    p,q,z = D(1,0,0),D(0,1,0),D(0,0,1)
    pair(u,v,a,b) = C.meets(u,v,(z,z),(z,z),at(a,b))
    @test pair(p,q,0,pi/2)
    @test !pair(p,q,0,prevfloat(pi/2))
    @test pair(p,-p,0,0)
    @test !pair(p,p,0,0)
    @test !pair(p,-p*big(2)^2160+q,0,0)
    @test pair(p,-p*big(2)^2160,0,0)
    @test C.lower_cosine(0,"limit")==C.GRID
    @test C.lower_cosine(pi/2,"limit")==0
    for angle in (0.,1.e-30,.01,.05,pi/6,pi/3,1.4,pi/2)
        c = BigFloat(C.lower_cosine(angle,"test"))/C.GRID
        @test 0 <= c <= cos(BigFloat(angle)) < c+eps(Float64)*2
    end
    # At the equality below 72 = 28+44. Both radicals in
    # the normal test are positive. Move just the squared sine.
    for i in -1:1
        box = (tilt=big(9)*625,sine=big(16)*625,turn=big(44)^2+i)
        @test C.separated(D(0,7,24),z,big(1),big(1),box)==(i<0)
    end

    # A pair of faces on either side of each segment. Only the
    # specified path sides have two incident faces.
    function ribbon(path)
        X = copy(path)
        F = NTuple{3,Int}[]
        for j in 2:length(path)
            a,b = path[j-1],path[j]
            u,v,_ = b-a
            w = SVector(-v,u,0.)/8
            s = length(X)
            push!(X,(a+b)/2+w,(a+b)/2-w)
            push!(F,(j-1,j,s+1),(j,j-1,s+2))
        end
        return X,F
    end
    function regular(X,F,angle)
        m = facet_edges(X,F)
        limits = C.lengths(X,m,at(0,angle))
        @test (limits.>0)==[k in (:seam,:crease) for k in m.kind]
        return filter(>(0),limits)
    end
    for n in (1,2,3,11), scale in (0x1p-900,1.,0x1p900)
        path = [SVector(Float64(x),0.,0.) for x in 0:n]
        X,F = ribbon(path)
        @test regular(X.*scale,F,0.)==fill(n,n)
        @test regular(reverse(X).*scale,[map(i->length(X)+1-i,reverse(f)) for f in reverse(F)],0.)==fill(n,n)
    end
    X,F = ribbon([SVector(x,y,0.) for (x,y) in [(0.,0.),(1.,0.),(1.,1.),(2.,1.)]])
    @test regular(X,F,0.)==[1,1,1]
    @test regular(X,F,pi/2)==[3,3,3]

    # A closed four-side walk cannot gain support from a separate copy.
    X = [SVector(x,y,0.) for (x,y) in [(0.,0.),(1.,0.),(1.,1.),(0.,1.)]]
    X,F = ribbon([X;[first(X)]])
    @test regular(X,F,pi/2)==fill(4,4)
    shifted = [X;[v+SVector(0.,0.,1.) for v in X]]
    both = [F;[map(i->i+length(X),f) for f in F]]
    @test regular(shifted,both,pi/2)==fill(4,8)


    # Each incident panel can tilt away from the horizontal by
    # atan(4/3). Simultaneous equality at the two axes and the turn.
    angle = atan(4.,3.)
    U,V = D(-3,0,4),D(9,12,20)
    m,t = D(4,0,3),D(-12,-16,15)
    @test C.meets(U,V,(m,m),(t,t),at(angle,angle))
    @test !C.meets(U,V,(m,m),(t,t),at(angle,angle-1.e-8))
    @test !pair(p,q,pi/4,.05)
    # Rounding numerator and denominator separately loses this turn.
    b = pi/4
    r = (Int64(ldexp(b,54))+25)//((Int64(1)<<54)+30)
    @test BigFloat(r)>BigFloat(pi)/4
    @test pair(-p,D(1,1,0),0,r)
    for mode in (RoundDown,RoundUp,RoundNearest)
        setprecision(BigFloat,8) do
            setrounding(BigFloat,mode) do
                @test pair(-p,D(3,4,0),0,big(3799)//4096)
            end
        end
    end

    # Extra copies or a collapsed triangle can change the raw
    # incidence on the second side. The first retains a neighbor.
    P = [(0,0,0),(1,0,0),(2,0,0),(0,1,0),(0,-1,0),(2,1,0),(2,-1,0)]
    base = [(1,2,4),(2,1,5),(2,3,6),(3,2,7)]
    for extra in ([(3,2,6)],[(2,3,3)],[(3,2,1)],[(2,3,6),(2,3,7)])
        X,T = MC.check_mesh(P,[base;extra])
        edges = facet_edges(X,T)
        counts = C.lengths(X,edges,at(0,0))
        # The collinear triangle masks the raw incidence of both sides.
        @test counts[1]==((3,2,1) in extra ? 0 : 2)
        @test counts[6]==0
    end
    @test C.lengths(MC.to_points(P),facet_edges(P,[(1,1,1)]),at(0,0))==Int[]
    @test C.lengths(MC.to_points(P),facet_edges(P,[(1,2,3)]),at(0,0))==zeros(Int,3)

    # On a large radial fan, one long arm and one shorter arm
    # determine the two largest continuation lengths. The bound
    # on a side of another arm cannot include both of them.
    for n in (130,512), reverse_order in (false,true)
        X = [SVector(0.,0.,0.)]
        append!(X,[SVector(cospi(2i/n),sinpi(2i/n),0.) for i in 0:n-1])
        F = [(1,1+i,1+mod1(i+1,n)) for i in 1:n]
        for (start,sign,extra) in ((2,1,3),(2+n÷2,-1,1))
            prev = start
            for step in 1:extra
                i = length(X)+1
                append!(X,[SVector(sign*(step+1.),0.,0.),
                           SVector(sign*(step+.5),.25,0.),
                           SVector(sign*(step+.5),-.25,0.)])
                push!(F,(prev,i,i+1),(i,prev,i+2))
                prev = i
            end
        end
        reverse_order && reverse!(F)
        upper = regular(X,F,.01)
        @test count(==(6),upper)==6
        @test count(==(5),upper)==n-2
        @test length(upper)==n+4
    end

    # Directly enumerate short walks on an irregular triangulation.
    # The extra axis is fixed here, so only the planar direction
    # test is needed. Avoid the equality cases tested separately.
    rng = MersenneTwister(1801)
    for n in (3,4,5), angle in (.05,.4,1.3)
        X = [SVector(i+.2rand(rng),j+.2rand(rng),0.) for j in 1:n for i in 1:n]
        F = NTuple{3,Int}[]
        for j in 1:n-1, i in 1:n-1
            k = i+(j-1)*n
            push!(F,(k,k+1,k+n+1),(k,k+n+1,k+n))
        end
        m = facet_edges(X,F)
        result = C.lengths(X,m,at(0.,angle))
        ids = findall(==(:seam),m.kind)
        walk = [(i,a,b) for i in ids for (a,b) in (m.edges[i],reverse(m.edges[i]))]
        joins = [(i,j) for (i,(a,u,v)) in enumerate(walk)
                       for (j,(b,w,t)) in enumerate(walk) if a!=b && v==w &&
                       dot(normalize(X[v]-X[u]),normalize(X[t]-X[w]))>=cos(angle)]
        last = ones(Int,length(walk))
        for required in 1:6
            possible = [last[k]+last[k+1]-1>=required for k in 1:2:length(walk)]
            @test (result[ids].>=required)==possible
            next = copy(last)
            for (i,j) in joins
                next[i] = max(next[i],1+last[j])
            end
            last = next
        end
    end

    # A regular two-face fold can suggest a ray. It cannot form
    # a chain of two. The physical estimate is left unchanged.
    A = MeshAnalysis([(0,0,0),(1,0,0),(0,1,0),(0,-1,1)],[(1,2,3),(2,1,4)])
    before = decide(A,.25)
    index = only(findall(==((1,2)),before.edges))
    options = (max_tilt=pi/4,max_turn=.05)
    one = chain_rays(A,.25;minimum_sides=1,options...)
    @test one.ray==before.ray && !any(one.removed)
    @test one.segments==ray_segments(A,.25)
    @test one.upper[index]==1
    many = chain_rays(A,.25;minimum_sides=3,options...)
    @test before.ray[index] && before.decision[index]===:undecided
    @test findall(many.removed)==[index]
    @test many.ray==before.ray .& .!many.removed
    @test all(!in(index,s) for s in many.segments.sources)
    @test decide(A,.25).ray==before.ray
    @test ray_segments(A,.25)==one.segments
    for n in (-1,0,true,2.5,missing)
        @test_throws ArgumentError chain_rays(A,.25;minimum_sides=n,options...)
    end
    for t in (-.01,Inf,NaN,pi,true,missing)
        @test_throws ArgumentError chain_rays(A,.25;minimum_sides=2,max_tilt=t,max_turn=0.)
        @test_throws ArgumentError chain_rays(A,.25;minimum_sides=2,max_tilt=0.,max_turn=t)
    end
    @test_throws ArgumentError chain_rays(A,0.;minimum_sides=3,options...)

    # A seam on only part of a long side must stay out of the rays.
    B = MeshAnalysis([(0,0,0),(6,0,0),(1,2,0),(2,0,0),(4,0,0),
                      (3,-2,0),(5,-2,2)],[(1,2,3),(5,4,6),(2,5,7)])
    cut = chain_rays(B,.25;minimum_sides=4,options...)
    @test cut.segments==ray_segments(B,.25)
    @test cut.ray==decide(B,.25).ray
    @test !any(cut.removed)
    @test cut.ray[[1,4,7]]==[true,false,true]
end
