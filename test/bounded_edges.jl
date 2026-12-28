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
