@testset "Physical normal bounds" begin
    F=[(1,2,3),(2,1,4)]
    X=[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,.5)]
    a=bounded_edges(X,F;radius=.75)
    i=only(findall(==((1,2)),a.edges))
    # At the origin the slab box has half-widths (2/3,2/3,1/3).
    # Its farthest vertex lies on the unit sphere.
    @test !a.excluded[i][1]
    @test a.decision[i]===:undecided
    @test bounded_edges(X,F;radius=nextfloat(.75)).excluded[i][1]
    @test !bounded_edges(X,F;radius=prevfloat(.75)).excluded[i][1]
    @test bounded_edges(X,F;radius=nextfloat(.75)).decision[i]===:crease
    @test bounded_edges(X,F;radius=[1.,.1]).decision[i]===:undecided
    @test bounded_edges(X,F;radius=1.,position_error=.5).decision[i]===:undecided
    @test_throws ArgumentError bounded_edges(X,F;radius=64,minimum_jump=2.)
    for k in (-1073,-1000,-100,0,100,1018)
        h=ldexp(1.,k)
        P=[h.*v for v in X]
        Q=vcat(P[1:3],[P[2],P[1],P[4]])
        b=bounded_edges(Q,[(1,2,3),(4,5,6)];radius=16h)
        @test b.decision[i]===:crease
        # The second panel's last position is input point 6. The
        # edge map keeps that number even after merging two copies.
        @test b.vertex==[1,2,3,2,1,6]
        @test b.edges==[(1,2),(2,3),(1,3),(1,6),(2,6)]
        @test a.edges==[(1,2),(2,3),(1,3),(1,4),(2,4)]
        @test b.sides==a.sides
        @test all(b.excluded[i])
        @test all(j->0<b.lower[i][j]<=sqrt(2.)<=b.upper[i][j]<1.7,1:2)
        @test all(j->b.decision[j]===:undecided && all(isnan,b.upper[j]) &&
                     all(isnan,b.lower[j]),findall(==(:boundary),b.kind))
    end
    for r in (true,0,-1,NaN,Inf,1//3,nothing,[1.],[0.,1.],(1.,1.),[1.,Inf])
        @test_throws ArgumentError bounded_edges(X,F;radius=r)
    end
    for v in (true,-1,Inf,NaN,1//3,"zero")
        @test_throws ArgumentError bounded_edges(X,F;radius=1,minimum_jump=v)
        @test_throws ArgumentError bounded_edges(X,F;radius=1,position_error=v)
    end
    @test_throws ArgumentError bounded_edges(X,F;radius=1,minimum_jump=nextfloat(2.))
    @test_throws ArgumentError bounded_edges(X,[(1,2,3),(4,2,7)];radius=1)
    @test_throws ArgumentError bounded_edges([X;[(Inf,0.,0.)]],F;radius=1)
    P=[X[1:3];[(0.,-1.,0.)]]
    z=bounded_edges(P,F;radius=128)
    @test z.decision[i]===:undecided
    limit=max(z.upper[i]...)
    @test bounded_edges(P,F;radius=128,minimum_jump=limit).decision[i]===:undecided
    @test bounded_edges(P,F;radius=128,minimum_jump=nextfloat(limit)).decision[i]===:seam
    @test bounded_edges(P,F;radius=128,minimum_jump=.1,position_error=.2).decision[i]===:undecided
    for faces in ([(1,2,3),(1,2,3)],[(1,2,2),(2,1,4)],[F;(1,2,4)])
        b=bounded_edges(X,faces;radius=10.,minimum_jump=1.)
        @test b.decision[i]===:undecided && all(isnan,b.upper[i])
    end
end

@testset "A fold and a smooth wall through the same samples" begin
    F=[(1,2,3),(2,1,4)]
    # Both q*abs(x) and q*x^2 interpolate the samples. On the
    # parabola the Hessian norm is 2q. Only the fold admits a
    # very large radius on each face at the common edge.
    for q in (1/8,1/2,1.,-1/8,-2.), scale in (2.0^-14,1.,128.)
        pts=[scale.*v for v in [(0.,0.,0.),(0.,1.,0.),(-1.,0.,q),(1.,0.,q)]]
        r=scale/(2abs(q))
        a=bounded_edges(pts,F;radius=r,minimum_jump=.125)
        b=bounded_edges(pts,F;radius=4096scale,minimum_jump=.125)
        exact=2abs(q)/hypot(1.,q)
        @test a.decision[1]===:undecided
        @test b.decision[1]===:crease
        for j in 1:2
            @test a.lower[1][j]==0 && exact<=a.upper[1][j]
            @test b.lower[1][j]<=exact<=b.upper[1][j]
        end
        c=bounded_edges(pts,reverse.(reverse(F));radius=[4096scale,4096scale])
        k=only(findall(==((1,2)),c.edges))
        @test (b.decision[1],b.lower[1],b.upper[1])==(c.decision[k],c.lower[k],c.upper[k])
    end
end

@testset "Noisy saddle on an open sheet" begin
    # The Hessian has maximum absolute row sum 3/8. With r = 2
    # both open tangent balls exclude the graph. Every point moves
    # by at most sqrt(3)/2 times the declared Euclidean error.
    X=Point[]
    F=NTuple{3,Int}[]
    for j in 0:6,i in 0:6
        x,y=(i-3)/4,(j-3)/4
        z=(x^2+x*y-y^2)/8
        e=Point(ntuple(k->(mod(19i+23j+17i*j+13k+7i*k,9)-4)/8192,Val(3)))
        push!(X,Point(x,y,z)+e)
        (i==0 || j==0) && continue
        m=length(X)
        append!(F,isodd(i+j) ? ((m-8,m-7,m),(m,m-1,m-8)) :
                              ((m-7,m,m-1),(m-1,m-8,m-7)))
    end
    b=bounded_edges(X,F;radius=2,position_error=1/1024,minimum_jump=.5)
    @test count(==(:seam),b.decision)==96
    @test count(==(:undecided),b.decision)==24
    @test all(i->(b.kind[i]===:boundary || b.upper[i]==(0.,0.)),eachindex(b.edges))
    for refl in (false,true)
        Y=[32Point(p[2],p[3],refl ? -p[1] : p[1]) .+ 64 for p in X]
        t=bounded_edges(Y,reverse.(reverse(F));radius=fill(64,length(F)),
                        position_error=1/32,minimum_jump=.5)
        pairs=Dict(e=>i for (i,e) in enumerate(t.edges))
        for (i,e) in enumerate(b.edges)
            j=pairs[e]
            @test b.decision[i]==t.decision[j] && b.excluded[i]==t.excluded[j]
            @test isequal((b.lower[i],b.upper[i]),(t.lower[j],t.upper[j]))
        end
    end
end

@testset "A lower bound can travel through a closed fan" begin
    # z = abs(x)*(5-y)/8. The physical jump at (0,y) equals
    # 2(5-y)/hypot(8,5-y). It exceeds 1 at y=0 and y=-1, and
    # is smaller than 1 at y=1.
    X=[(0.,0.,0.),(0.,1.,0.),(-1/8,1.,1/16),(1/8,1.,1/16),(0.,-1.,0.)]
    F=[(1,2,3),(2,1,4),(1,3,5),(1,5,4)]
    for m in (1.,prevfloat(1.)), n in (2,4)
        a=bounded_edges(X,F[1:n]; radius=32,minimum_jump=m)
        e=only(findall(==((1,2)),a.edges))
        @test a.decision[e]===:crease
        @test a.upper[e][2]<m
        limit=m==1 ? m : prevfloat(m)
        @test a.lower[e][1]==limit
        @test limit<=10/hypot(8.,5.)<=a.upper[e][1]
        @test a.lower[e][2]<=8/hypot(8.,4.)<=a.upper[e][2]
        if n==4
            g=only(findall(==((1,5)),a.edges))
            @test a.decision[g]===:crease
            @test count(==(:seam),a.decision)==2
            @test a.lower[g][1]==limit
            @test a.lower[g][2]<=12/hypot(8.,6.)<=a.upper[g][2]
        end
    end
end

@testset "Shared displacement and transverse normal bounds" begin
    F=[(1,2,3),(2,1,4)]
    X=[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,-1.,0.)]
    a=bounded_edges(X,F;radius=128,position_error=1/64)
    @test max(a.upper[1]...)<3/32
    b=bounded_edges(X,F;radius=128,position_error=1/64,minimum_jump=3/32)
    @test b.decision[1]==:seam && b.upper[1]==(0.,0.)
    # When vertex uncertainty spans the entire edge, do not divide by zero.
    @test bounded_edges(X,F;radius=128,position_error=.5).decision[1]==:undecided

    # Two clean planes have exact oriented normals (1,0,16) and (-2,0,15).
    # Give each measured vertex a different axis error in [-1,1].
    X0=[(0,0,0),(0,32,0),(-16,19,1),(15,5,2)]
    Y=[(1,0,0),(0,32,-1),(-16,20,1),(14,5,2)]
    function relation(t)
        c=2*(big(1)<<104)
        a=c-BigInt(ldexp(t,52))^2
        return sign(a*abs(a)*257*229-(238*c)^2)
    end
    for power in (-1074,-888,0,998)
        scale(x)=ldexp(Float64(x),power)
        p=[scale.(v) for v in Y]
        z=bounded_edges(p,F;radius=scale.([128,384]),position_error=scale(1))
        for k in 1:2
            @test relation(z.lower[1][k])>=0
            @test relation(z.upper[1][k])<=0
        end
        mirror=[(-v[3],v[1],v[2]) for v in p]
        w=bounded_edges(mirror,reverse.(reverse(F));radius=scale.([384,128]),position_error=scale(1))
        h=only(findall(==((1,2)),w.edges))
        @test z.lower[1]==w.lower[h] && z.upper[1]==w.upper[h]
    end
end

@testset "Bounds supplied as exact dyadics" begin
    X = [(0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.)]
    F = [(1,2,3),(3,4,1)]
    a = MeshAnalysis(X,F)
    rim = [e=>:crease for e in a.panels.edges if e!=(1,3)]
    r,err,m = nextfloat(8.),nextfloat(2.0^-12),nextfloat(.75)
    baseline = bounded_edges(a;radius=r,position_error=err,minimum_jump=m)
    expected = BitVector(e!=(1,3) for e in a.panels.edges)
    Q = Rational{BigInt}
    for mode in (RoundNearest,RoundUp,RoundDown)
        setprecision(BigFloat,16) do
            setrounding(BigFloat,mode) do
                limits = (; radius=Q.([r,r]),position_error=Q(err),minimum_jump=Q(m))
                @test isequal(bounded_edges(X,F;limits...),baseline)
                @test confirmed_mask(a,rim;limits...) == expected
                @test Set(confirmed_segments(a,rim;limits...).edges) == Set(a.panels.edges[expected])
                @test_throws ArgumentError bounded_edges(a;radius=Q(r) + big(1)//(big(1)<<80))
                @test_throws ArgumentError bounded_edges(a;radius=big(1)//big(3))
                for v in (nextfloat(0.),prevfloat(floatmin(Float64)),floatmax(Float64))
                    @test isequal(bounded_edges(a;radius=Q(v)),bounded_edges(a;radius=v))
                end
            end
        end
    end
end

@testset "One corner displacement shared by two faces" begin
    F = [(1,2,3),(2,1,4)]
    # Two planes meet along the x axis. The middle pair also
    # excludes the second endpoint once orientation is enforced.
    # The largest feasible squared length there is below .905,
    # rising above 1.10 when the position allowance grows by one.
    for (v,w,r,s,d,second) in (((-72,144,10),(168,-104,34),512,8192,4,false),
                        ((-48,32,22),(192,-48,38),512,1024,5,true),
                        ((0,8,9),(176,-128,9),256,512,2,false))
        P = Point[(0,0,0),(64,0,0),v,w]
        a = bounded_edges(P,F; radius=[r,s], position_error=d)
        i = only(findall(==((1,2)),a.edges))
        @test a.lower[i] == (0.,0.)
        @test a.excluded[i] == (true,second)
        @test a.decision[i] === :crease
        b = bounded_edges(P,F; radius=[r,s], position_error=d+1)
        @test b.excluded[i] == (false,false)
        @test b.decision[i] === :undecided
        # Swap the common endpoints and the order of the faces.
        for k in (2.0^-1060,1.,2.0^1000)
            Q = [k*Point(p[3],p[1],-p[2]) for p in P[[2,1,3,4]]]
            c = bounded_edges(Q,[(1,2,4),(2,1,3)]; radius=k.*[s,r], position_error=k*d)
            j = only(findall(==((1,2)),c.edges))
            @test c.decision[j] === :crease
            @test c.excluded[j] == reverse(a.excluded[i])
            @test c.upper[j] == reverse(a.upper[i])
        end
    end
    # The unit normal (0,0,1) touches both outer slabs at the origin.
    # Equality cannot exclude a common normal.
    P = [(0,0,0),(8,0,0),(0,8,4),(0,-8,4)]
    a = bounded_edges(P,F; radius=19, position_error=1)
    i = only(findall(==((1,2)),a.edges))
    @test !a.excluded[i][1]

    # All four true vertices can lie at z=1. The two shared vertices
    # and the two outer vertices reach opposite extremes of the error.
    Q = [(0,0,0),(8,0,0),(0,8,2),(0,-8,2)]
    for r in ((128,256),(256,128),(2,128),(1,1))
        b = bounded_edges(Q,F; radius=collect(r), position_error=1)
        @test b.decision[i] === :undecided
        @test b.excluded[i] == (false,false)
        @test b.lower[i] == (0.,0.)
    end
end

@testset "Spherical distance with outward chord rounding" begin
    # Compare with the polynomial for the two roots. No angles
    # or rounded square roots enter this reference test.
    m = big(1)<<53
    for a in (big(0),big(1),m÷3,m÷2,isqrt(m^2÷2),m-1,m)
        h = isqrt(m^2-a^2)
        for b in (big(0),big(1),max(big(0),a-1),a,min(m,a+1),max(big(0),h-1),h,min(h+1,m),m)
            s = (a^2+b^2)*m^2-2*a^2*b^2
            d = 4*a^2*b^2*(m^2-a^2)*(m^2-b^2)
            high(x) = (m*x)^2>=s && ((m*x)^2-s)^2>=d
            low(x) = (m*x)^2<=s && ((m*x)^2-s)^2>=d
            plus,minus = MC.arc_add(a,b),MC.arc_sub(a,b)
            @test 0<=minus<=a<=plus<=m
            @test plus==MC.arc_add(b,a)
            @test a^2+b^2>=m^2 ? plus==m : high(plus) && (plus==0 || !high(plus-1))
            @test a<=b ? minus==0 : low(minus) && !low(minus+1)
        end
    end
    # Two caps of angular radius 60 degrees around antipodal axes
    # still leave at least 60 degrees between the normals.
    gap = MC.arc_sub(m,MC.arc_add(m÷2,m÷2))
    @test m÷2-2<=gap<=m÷2
end

@testset "Oriented slabs and their planar sections" begin
    F = [(1,2,3),(2,1,4)]
    # A vertex outside the unit sphere can point the wrong way
    # on one face. The second example also needs the section on
    # an orientation boundary. Its second endpoint permits contact.
    for (n,x,y,z,b,c,r,s,d) in ((107,59,140,5,14,68,135,73,0),
                                (62,10,27,12,66,110,41,79,0),
                                (53,-19,47,-46,138,122,50,141,1))
        X = Point[(0,0,0),(n,0,0),(x,y,0),(z,b,c)]
        for scale in (nextfloat(0.),1.,0x1p990), flip in (true,false)
            P = scale.*(flip ? X[[2,1,3,4]] : X)
            A = bounded_edges(P,F;radius=scale.*[r,s],position_error=scale*d)
            i = only(findall(==((1,2)),A.edges))
            @test A.decision[i]===:crease
            @test A.excluded[i]==(flip ? (false,true) : (true,false))
            for j in 1:2
                # Exact planar gap squared = 2+2b/hypot(b,c).
                function cmp(t)
                    q = Rational{BigInt}(t)^2-2
                    return q<=0 ? 1 : sign(4*b^2-q^2*(b^2+c^2))
                end
                @test cmp(A.lower[i][j])>=0>=cmp(A.upper[i][j])
            end
        end
    end

    # Each cap has sine at most 1/sqrt(5). Two coplanar faces
    # therefore give a gap at most 2/sqrt(5), just below .9.
    P = [(0,0,0),(2,0,0),(1,1,0),(1,-1,0)]
    a = bounded_edges(P,F;radius=5)
    e = only(findall(==((1,2)),a.edges))
    @test a.decision[e]===:undecided
    @test all(h -> 2/sqrt(5)<=h<.9,a.upper[e])
    @test bounded_edges(P,F;radius=5,minimum_jump=.9).decision[e]===:seam
    @test_throws ArgumentError bounded_edges(P,F;radius=5,minimum_jump=.9,design=[(1,2)=>:crease])
end
