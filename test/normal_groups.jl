@testset "A common normal across an open fan" begin
    # Four spokes at the center point to corners of a cube. With
    # any three, the omitted unit direction gives projections 1/√3.
    # With all four, the largest absolute projection is the 1-norm,
    # at least one. The slab half-width 3/(2r) crosses one at r=1.5.
    P=[(0.,0.,0.),(1.,1.,1.),(-1.,1.,1.),(-1.,-1.,1.),(1.,-1.,1.)]
    F=[(1,k,k+1) for k in 2:4]
    given=[(3,1)=>:seam]
    both=[given;(1,4)=>:seam]
    for G in (F,reverse.(reverse(F))), power in (-1073,-720,0,1018)
        scale=ldexp(1.,power)
        X=[scale.*v for v in P]
        r=nextfloat(1.5scale)
        a=bounded_edges(X,G;radius=r)
        e=only(findall(==((1,4)),a.edges))
        @test a.decision[e]===:undecided
        @test bounded_edges(X,G;radius=1.5scale,design=both).decision[e]===:seam
        b=bounded_edges(X,G;radius=r,design=given)
        @test b.excluded[e]==(true,false) && b.decision[e]===:crease
        @test_throws ArgumentError bounded_edges(X,G;radius=r,design=both)
    end
    # A weak radius on the far panel or substantial uncertainty
    # leaves the same drawing open.
    for opts in ((radius=[1.75,1.75,.75],),(radius=1.75,position_error=.25))
        z=bounded_edges(P,F;opts...,design=given)
        @test z.decision[findfirst(==((1,4)),z.edges)]===:undecided
    end
    # No transfer across a junction, even with a supplied label.
    Q=[P;(1.,0.,0.)]
    z=bounded_edges(Q,[F;(1,3,6)];radius=1.75,design=given)
    @test z.kind[findfirst(==((1,3)),z.edges)]===:junction
    @test z.decision[findfirst(==((1,4)),z.edges)]===:undecided
end

@testset "A narrow fold between wider panels" begin
    # Samples of z=|x|/2 give a jump of 2/√5 on (1,4). Remote
    # directions resolve a fold hidden by the narrow middle pair.
    X=[(0.,0.,0.),(-1.,0.,.5),(-1/16,.5,1/32),(0.,1.,0.),
       (1/16,.5,1/32),(1.,0.,.5)]
    F=[(1,k,k+1) for k in 2:5]
    r=[64.,8.,8.,64.]
    a=MeshAnalysis(X,F)
    e=findfirst(==((1,4)),a.panels.edges)
    @test bounded_edges(a;radius=r).decision[e]===:undecided
    seams=[(3,1)=>:seam,(1,5)=>:seam]
    for d in (0.,1/4096), (m,known) in ((0.,seams),(.875,()))
        opts=(radius=r,position_error=d,minimum_jump=m)
        b=bounded_edges(a;opts...,design=known)
        @test b.decision[e]===:crease && b.excluded[e][1]
        @test all(k->b.lower[e][k]<=2/sqrt(5)<=b.upper[e][k],1:2)
        @test count(==(:seam),b.decision)==2
        rim=[x=>:crease for (x,t) in zip(b.edges,b.kind) if t===:boundary]
        mask=confirmed_mask(a,[rim;collect(known)];opts...)
        @test mask==[i==e || t===:boundary for (i,t) in enumerate(b.kind)]
    end
end

@testset "Separate fans that meet only at points" begin
    # The two orthogonal fans at 1 have no common plane. Neither
    # of their regular seams equates the normals across the vertex.
    P=[(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(0,-1,1),(0,-1,0)]
    F=[(1,2,3),(1,3,4),(1,5,6),(1,6,7)]
    b=bounded_edges(P,F;radius=64,position_error=1/1024,
                    design=[(1,3)=>:seam,(1,6)=>:seam])
    @test count(==(:seam),b.decision)==2
    # An unrelated boundary at each endpoint does not break the
    # seam path through the other faces of the tetrahedron.
    X=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(-1,0,0),(0,-1,0),(2,0,0),(1,-1,0)]
    G=[(1,2,3),(2,1,4),(1,3,4),(2,4,3),(1,5,6),(2,7,8)]
    sides=[e=>:seam for e in ((1,3),(1,4),(2,3),(2,4),(3,4))]
    z=bounded_edges(X,G;radius=.125,minimum_jump=nextfloat(0.),design=sides)
    @test z.decision[1]===:seam && z.upper[1]==(0.,0.)
    @test_throws ArgumentError bounded_edges(X,G;radius=.125,minimum_jump=nextfloat(0.),
                                            design=[sides;(1,2)=>:crease])
end

@testset "A thin triangle on each side of a hinge" begin
    # The outer triangles lie in the respective planes. When the
    # lower panel doubles back, its oriented normal points down.
    d = 1/4096
    seams = [(i,j)=>:seam for i in 1:2 for j in 3:4]
    F = [(1,2,3),(2,1,4),(1,3,5),(1,6,4),(2,7,3),(2,4,8)]
    for power in (-720,0,720), flipped in (false,true), fold in (false,true)
        scale = ldexp(1.,power)
        point(x,y) = scale .* (x,fold ? abs(y) : y,fold ? max(-y,0.)/256 : 0.)
        P = [point(0.,0.),point(1.,0.),point(d,d),point(d,-d),
             point(0.,1.),point(0.,-1.),point(1.,1.),point(1.,-1.)]
        order = flipped ? [5,3,1,6,4,2] : collect(1:6)
        G = [flipped && iseven(k) ? reverse(F[k]) : F[k] for k in order]
        opts = (radius=scale.*[64.,64.,64.,128.,128.,64.][order],position_error=scale/1024)
        a = MeshAnalysis(P,G)
        e = only(findall(==((1,2)),a.panels.edges))
        @test bounded_edges(a;opts...).decision[e]===:undecided
        b = bounded_edges(a;opts...,design=seams)
        if fold
            @test b.decision[e]===:crease && min(b.lower[e]...)>1.96
            jump = sqrt(2+2/hypot(1.,1/256))
            @test all(k->b.lower[e][k]<=jump<=b.upper[e][k],1:2)
            @test_throws ArgumentError bounded_edges(a;opts...,design=[seams;(1,2)=>:seam])
        else
            limit = max(b.upper[e]...)
            @test b.lower[e]==(0.,0.) && 0<limit<1/16
            @test bounded_edges(a;opts...,design=seams,minimum_jump=limit).decision[e]===:undecided
            @test bounded_edges(a;opts...,design=seams,minimum_jump=nextfloat(limit)).decision[e]===:seam
        end
    end
end

@testset "The sign of a common normal" begin
    # The two outer chords are perpendicular and unit length. Their
    # slabs allow ±z in both examples. Only one orientation agrees
    # with both panel normals when the middle spoke has positive y.
    d = 1/4096
    F = [(1,2,3),(1,3,4)]
    opts = (radius=64,position_error=1/1024)
    seam = [(1,3)=>:seam]
    for G in (F,[reverse(F[2]),F[1]]), sign in (-1.,1.)
        P = [(0.,0.,0.),(1.,0.,0.),(d,sign*d,d/256),(0.,1.,0.)]
        b = bounded_edges(P,G;opts...)
        e = only(findall(==((1,3)),b.edges))
        if sign<0
            @test b.excluded[e][1] && b.decision[e]===:crease
            @test_throws ArgumentError bounded_edges(P,G;opts...,design=seam)
        else
            @test !b.excluded[e][1] && b.decision[e]===:undecided
            @test bounded_edges(P,G;opts...,design=seam).decision[e]===:seam
        end
    end
    u,v,w = (SVector{3,BigInt}(x) for x in ((1,0,0),(1,1,-1),(0,1,0)))
    left,right = cross(u,v),cross(v,w)
    # At r=1 the squared sine and squared anchor projection equal 1/2.
    @test MC.outer_cap(u,w,big(1),big(1),big(0),left,right)==(false,nothing)
    @test !isnothing(last(MC.outer_cap(u,w,big(2),big(2),big(0),left,right)))
    @test MC.outer_cap(u,2u,big(2),big(2),big(0),left,right)==(false,nothing)
    # The second radius allows a normal (0,1/2,√3/2) even with zero
    # position error. A mixed-radius cap must contain this direction.
    conflict,cap = MC.outer_cap(100u,100w,big(10000),big(100),big(1),left,right)
    @test !conflict && cap.axis==10000cross(u,w)
    @test 4*(1-(cap.cost//big(2)^52)^2/2)^2<=3
end
