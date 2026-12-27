# Independent generating surfaces. Creases are specified in parameter
# space before triangulation. Edges introduced by sampling do not count.
function grid_between_rows(n,m; alternate=true)
    faces=NTuple{3,Int}[]
    for j in 0:m-1, i in 1:n
        a=i+j*(n+1)
        b,c,d=a+1,a+n+1,a+n+2
        append!(faces,alternate ? ((a,b,c),(b,d,c)) : ((a,b,d),(a,d,c)))
    end
    return faces
end

@testset "Independent depth behind a plate" begin
    n=5
    fold=[(3(n+1)+i,3(n+1)+i+1) for i in 1:n]
    rng=Xoshiro(23164)
    for rows in 1:2, diagonal in (false,true)
        P=Point[]
        for j in -3:rows, i in 0:n
            if j<=0
                push!(P,Point(i,j,0))
            elseif rows==1
                push!(P,Point(i,0,.2+.22i))
            elseif j==1
                push!(P,Point(i,0,1))
            else
                push!(P,Point(i,.11*(1+.13sin(i)),1.5))
            end
        end
        F=grid_between_rows(n,3+rows;alternate=diagonal)
        for R in (I,random_rotation(rng),random_rotation(rng))
            s=analyze_edges([R*p for p in P],F,.2)
            edge=Dict(minmax(e...)=>i for (i,e) in enumerate(s.edges))
            for f in fold
                @test s.ray[edge[f]]
                @test s.decision[edge[f]] == (rows==1 ? :undecided : :crease)
            end
        end
    end
end

@testset "Nearby folds in an open extrusion" begin
    n=24
    m=4
    F=grid_between_rows(n,m)
    rng=Xoshiro(1206)
    for jumps in ((),(11,),(11,12),(8,14,19)), noisy in (false,true)
        X=Point[]
        for j in 0:m, i in 1:n+1
            u=(i-1)/n
            z=.09*(u-.5)^2
            for (step,k) in enumerate(jumps)
                z+=(-1)^step*.12*abs(u-(k-1)/n)
            end
            if noisy
                z+=.00008sin(2.84i)
            end
            push!(X,Point(u,j/m,z))
        end
        for R in (I,random_rotation(rng))
            analysis=MeshAnalysis([R*p for p in X],F)
            for wave in (.04,1.2)
                s=decide(analysis,wave)
                function longitudinal(a,b)
                    i,j=mod1(a,n+1),mod1(b,n+1)
                    return i==j && i in jumps
                end
                truth=BitVector(s.kind[i]==:boundary || longitudinal(a,b)
                                for (i,(a,b)) in enumerate(s.edges))
                @test count(truth)==2(n+m)+m*length(jumps)
                @test s.ray==truth
                @test all(i->s.decision[i]==:undecided ||
                              (s.decision[i]==:crease)==truth[i],eachindex(truth))
            end
        end
    end
end

@testset "Two close samples on a straight wall" begin
    for T in (Float32,Float64), flip in (false,true)
        x=[-6.,-5.,-4.,-3.,-2.,-1.,0.,.012,1.,2.,3.,4.,5.,6.]
        P=[T.(Point(u,j,k==7 ? .008 : k==8 ? -.006 : 0.))
           for j in 0:3 for (k,u) in enumerate(x)]
        F=grid_between_rows(length(x)-1,3;alternate=flip)
        s=analyze_edges(P,F,.25)
        @test s.ray==(s.kind.==:boundary)
        @test all(i->s.kind[i]==:boundary || s.decision[i]!=:crease,eachindex(s.edges))
    end
end

# Swept closed sections with a known kink in their radial scale.
function test_loft(n,m,slope; twist=.51, lobes=0, offset=0., taper=false)
    X=Point[]
    F=NTuple{3,Int}[]
    for j in 0:m, i in 0:n-1
        z=j/m
        r=(taper ? .112+.76z : .73+.08z+.12z^2)+slope*abs(z-.5)
        t=2pi*i/n+.031
        lobes>0 && (r*=1+.06cos(lobes*t))
        θ=t+twist*z
        dx=(i==0 && j==0) ? offset : 0.
        push!(X,Point(z,r*cos(θ)+dx,.67r*sin(θ)))
    end
    node(i,j)=1+j*n+mod(i,n)
    for j in 0:m-1, i in 0:n-1
        a,b,c,d=node(i,j),node(i+1,j),node(i,j+1),node(i+1,j+1)
        append!(F,iseven(i+j) ? ((a,b,c),(c,b,d)) : ((a,b,d),(a,d,c)))
    end
    for j in (0,m)
        push!(X,Point(j/m,0,0))
        for i in 0:n-1
            a,b=node(i,j),node(i+1,j)
            push!(F,j==m ? (length(X),a,b) : (length(X),b,a))
        end
    end
    return X,F
end

@testset "Twist and taper" begin
    n,m=13,8
    for offset in (0.,1e-6)
        X,F=test_loft(n,m,.022;twist=.65,taper=true,offset)
        a=analyze_edges(X,F,.1)
        b=analyze_edges([Point(-x,-y,z) for (x,y,z) in X],F,.1)
        @test a.edges==b.edges
        @test a.ray==b.ray
        @test a.decision==b.decision
        @test a.reason==b.reason
        for (i,(u,v)) in enumerate(a.edges)
            if fld(u-1,n)==fld(v-1,n)==m÷2
                @test a.ray[i]
            end
        end
    end
    n=27
    for k in (0.,-.036,.15),d in (0,4)
        X,F=test_loft(n,m,k;lobes=d)
        a=MeshAnalysis(X,F)
        g=only(a.groups)
        @test any(g.generators)
        @test count(>(0),g.sections)==(iszero(k) ? 0 : n)
        @test !any(isfinite,g.sections[g.generators])
        for wave in (.076,1.44)
            s=decide(a,wave)
            function physical_edge(u,v)
                l=fld(u-1,n)
                return l==fld(v-1,n) && (l==0 || l==m || l==m÷2 && k!=0)
            end
            truth=BitVector(physical_edge(u,v) for (u,v) in s.edges)
            @test s.ray==truth
            @test all(i->s.decision[i]==:undecided ||
                          (s.decision[i]==:crease)==truth[i],eachindex(truth))
        end
    end
end

@testset "Boundary of the tangent fit" begin
    rng=Xoshiro(543)
    for shift in (0.,1e-8,-1e-8)
        X=Point[]
        F=NTuple{3,Int}[]
        for j in -4:4, i in -5:5
            x=sign(i)*(0.,.5,1.15,2.,3.,4.0+shift)[abs(i)+1]
            y=2.0j
            push!(X,Point(x,y,.078x^2+.005abs(x)*(1+.008y)))
        end
        for j in 1:8, i in 1:10
            a=(j-1)*11+i
            b=a+11
            append!(F,i<=5 ? ((a,a+1,b+1),(a,b+1,b)) : ((a,a+1,b),(a+1,b+1,b)))
        end
        function measured(R)
            s=analyze_edges([R*p for p in X],F,.11)
            row=Dict(minmax(e...)=>(s.ray[i],s.decision[i],s.reason[i])
                     for (i,e) in enumerate(s.edges))
            return [row[(k,k+11)] for k in 6:11:83]
        end
        ref=measured(I)
        for j in 1:4
            @test ref==measured(random_rotation(rng))
        end
    end
end

@testset "Oblique extrusions with two possible interpretations" begin
    n,m=22,4
    rng=Xoshiro(5623)
    for T in (Float32,Float64), drift in (0.,.01)
        X,F=test_loft(n,m,0.;twist=0.)
        for j in 0:m, i in 0:n-1
            θ=2pi*i/n
            t=j/m
            X[1+j*n+i]=Point(1.75t,cos(θ)+.6t,(.73+drift*t)*sin(θ))
        end
        X[end]=Point(1.75,.6,0)
        R=random_rotation(rng)
        a=MeshAnalysis([T.(R*x) for x in X],F)
        for wave in (.02,.1,1.,8.)
            s=decide(a,wave)
            rails=findall(e->maximum(e)<=n*(m+1) && abs(e[1]-e[2])==n,s.edges)
            @test length(rails)==n*m
            @test all(==(:undecided),s.decision[rails])
        end
    end
end

@testset "A narrow waist between rows" begin
    n,m=15,7
    for k in (-.002,0.,.002,.01), twist in (0.,.42), thin in (false,true)
        thin && twist>0 && continue
        X,F=test_loft(n,m,0.)
        for j in 0:m, i in 0:n-1
            t=j/m
            u=2pi*i/n+.051
            scale=(t-.5)^2+k
            r=1+.056cos(5u)
            X[1+j*n+i]=Point(t,scale*r*cos(u+twist*t),.82*(thin ? 1 : scale)*r*sin(u+twist*t))
        end
        g=only(MeshAnalysis(X,F).groups)
        E=g.profile.base
        tol=4E.resolution
        rows=MC.loft_rows(E,MC.SurfaceModels.plates(E),tol)
        @test !isnothing(rows)
        @test isnothing(MC.matched_loft(E,rows,tol))==(k<=0)
        @test any(g.generators)==(k>0)
    end
end

@testset "Interchanging the ends of a taper" begin
    n,m=15,7
    for (minor,length_x,twist,noise) in ((.72,.95,0.,1.2e-6),(.002,1.,0.,0.),
                                        (.1,.05,.42,0.),(.006,1.,.42,0.))
        X,F=test_loft(n,m,0.)
        for j in 0:m, i in 0:n-1
            t=j/m
            u=2pi*i/n+.051
            gain=noise==0 ? .056 : .058
            r=(.081+.67t+.206t^2)*(1+gain*cos(5u))
            delta=j==3 && i==0 ? noise : 0.
            X[1+j*n+i]=Point(length_x*t,r*cos(u+twist*t)+delta,minor*r*sin(u+twist*t))
        end
        X[end]=Point(length_x,0,0)
        a=analyze_edges(X,F,.037)
        b=analyze_edges([Point(-x,-y,z) for (x,y,z) in X],F,.037)
        @test a.edges==b.edges
        @test a.ray==b.ray
        @test a.decision==b.decision
        @test a.reason==b.reason
        level(i)=fld(i-1,n)
        rim=BitVector(level(i)==level(j) && level(i) in (0,m) for (i,j) in a.edges)
        @test count(rim)==2n
        @test all(a.ray[rim])
        @test all(i->a.decision[i]===:undecided || a.ray[i]==rim[i],eachindex(rim))
    end
end

@testset "Repeating corners of a polygonal taper" begin
    n=m=8
    X,F=test_loft(n,m,0.)
    for j in 0:m,i in 0:n-1
        t=j/m
        u=2pi*i/n+.21
        r=(1+.09*(-1)^i)*(1+.12t)*(.6+.4t)
        X[1+j*n+i]=Point(t,r*cos(u)+.08t,r*sin(u))
    end
    X[end]=Point(1,.08,0)
    for R in (I,random_rotation(Xoshiro(294)))
        a=MeshAnalysis([R*x for x in X],F)
        for wave in (.07,1.45)
            s=decide(a,wave)
            truth=BitVector(max(i,j)<=n*(m+1) &&
                (abs(i-j)==n || max(i,j)<=n || min(i,j)>n*m) for (i,j) in s.edges)
            @test count(truth)==n*(m+2)
            @test s.ray==truth
        end
    end
end

@testset "Extrusions longer than a local fit" begin
    n,m=24,3
    x=vcat(collect(-n:0),.012,collect(1:n))
    F=grid_between_rows(length(x)-1,m)
    for fold in (0.,.018)
        X=Point[Point(u,j,fold*abs(u)+.005sin(2i+.3)) for j in 0:m for (i,u) in enumerate(x)]
        for w in (48,200)
            s=analyze_edges(X,F,.28;settings=Settings(view_facets=w))
            crease=BitVector(!iszero(fold) && X[a][1]==X[b][1]==0 for (a,b) in s.edges)
            @test count(crease)==(iszero(fold) ? 0 : m)
            @test s.ray==(crease .| (s.kind.===:boundary))
        end
    end
end

@testset "Indistinguishable positions of a crease" begin
    # One corner between two stations, or two consecutive changes
    # of slope. Each piece represents the very same sample heights.
    x=collect(-8:9)
    f(x)=.25max(0,x-.25)
    g(x)=.1875max(0,x)+.0625max(0,x-1)
    @test f.(x)==g.(x)
    @test f(.25)!=g(.25)
    X=Point[Point(u,j,f(u)) for j in 0:4 for u in x]
    F=grid_between_rows(length(x)-1,4)
    a=MeshAnalysis(X,F)
    E=only(a.groups).profile.base
    @test isnothing(MC.profile_window(X[1:length(x)],Point(0,1,0),E,4E.resolution))
    s=decide(a,.07)
    near=findall(e->X[e[1]][1]==X[e[2]][1] && X[e[1]][1] in (0,1),s.edges)
    @test length(near)==8
    @test all(==(:undecided),s.decision[near])
end

@testset "Independent transverse samples inside each prism panel" begin
    n,m=48,16
    X=Point[]
    F=NTuple{3,Int}[]
    point(i,z)=Point(cospi(2i/n),sinpi(2i/n),z)
    for j in 0:m,i in 0:n-1
        u=point(i,j/m)
        push!(X,u,(u+point(i+1,j/m))/2)
    end
    at(i,j)=2n*j+mod(i,2n)+1
    for j in 0:m-1,i in 0:2n-1
        a,b,c,d=at(i,j),at(i+1,j),at(i,j+1),at(i+1,j+1)
        append!(F,((a,b,c),(b,d,c)))
    end
    a=MeshAnalysis(X,F)
    for w in (.055,1.15)
        s=decide(a,w)
        truth=BitVector(s.kind[k]===:boundary || (isodd(i) && abs(i-j)==2n)
                        for (k,(i,j)) in enumerate(s.edges))
        @test count(truth)==n*m+4n
        @test s.ray==truth
    end
end

@testset "A nonmanifold edge has no opposite facet" begin
    X=Point[(0,0,0),(1,0,0),(0,-1,0),(0,1,0),(0,0,1),(1,1,1/32)]
    F=[(2,1,3),(1,2,4),(1,2,5),(2,6,4)]
    for T in (F,F[[3,2,1,4]])
        E=Evidence(X,T)
        m=E.mesh
        k=findfirst(t->minmax(t...)==(1,2),m.edges)
        e=findfirst(t->minmax(t...)==(2,4),m.edges)
        from=[MC.other_facet(m,k,i) for (i,t) in enumerate(m.facet_edges) if k in t]
        @test from==fill(MC.JUNCTION,3)
        @test sort(MC.ridge_frame(E,e,2).ids)==[1,2,4,6]
    end
end

@testset "Positive circular radii throughout a band" begin
    z=collect(0:7)./7
    for p in (1.,.5), b in (-.002,0.,.002)
        r=((z.-.5).^2 .+ b).^p
        fit=MC.SurfaceModels.band(z,r,1:8,0.,1.,1e-5)
        @test isnothing(fit)==(b<=0)
        if b>0
            @test fit.variant==(p==1 ? 2 : 3)
        end
    end
end

@testset "Contradictory orientations cannot form a chain of agreements" begin
    S=MC.SurfaceModels
    m=(;points=Point[(0,0,1),(.001,0,sqrt(1-1e-6)),(0,.001,sqrt(1-1e-6))],
        facets=[(1,2,3)])
    v=Point[(0,0,1)]
    H=SMatrix{4,4}(Diagonal([1.,1.,1.,-1.]))
    function consensus(order)
        N=fill(zero(Point),3,1)
        conflict=falses(1)
        spread=zeros(3,1)
        for (j,i) in enumerate(order)
            q=S.Quadric(H,Point(9.e-6i,0,0),1.,1e-6)
            @test all(x->S.fits(q,x),m.points)
            S.vote!(N,spread,conflict,m,v,q,1,j)
        end
        return only(conflict),N
    end
    for order in ((0,1,2),(0,2,1),(1,0,2),(1,2,0),(2,1,0),(2,0,1))
        @test first(consensus(order))
    end
    a,u=consensus((0,1))
    b,votes=consensus((1,0))
    @test !a && !b
    @test u≈votes
end

function clustered_tube(n,m,jumps,noise; speed=.31,ratio=.7,split=true,rough=false)
    rng=Xoshiro(72513+n)
    X=Point[];F=NTuple{3,Int}[]
    id(i,j)=1+mod(i,n)+j*n
    t=[j/m+.025sinpi(2j/m) for j in 0:m]
    us=[2pi*i/n+.14sinpi(4i/n) for i in 0:n-1]
    drift(s)=Point(.13s-.08s^2,.17s+.23s^2,1.7s)
    function xy(u,s)
        r=.74-.18s+.23s^2+(rough ? .21sin(4.4s) : 0.)
        for (i,k) in enumerate(jumps)
            r+=(-1)^i*.083max(0.,s-t[k+1])
        end
        c,h=cos(u),ratio*sin(u)
        a,b=cos(speed*s),sin(speed*s)
        return drift(s)+Point(r*(a*c-b*h),r*(a*h+b*c),0.)
    end
    for s in t,u in us
        push!(X,xy(u,s))
    end
    for i in 0:n-1,j in 0:m-1
        a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
        if split && mod(i+2j,3)==1
            push!(X,(X[a]+X[b]+X[c]+X[d])/4)
            u=length(X)
            append!(F,((a,b,u),(b,c,u),(c,d,u),(d,a,u)))
        else
            append!(F,rand(rng,Bool) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
    end
    for j in (0,m)
        push!(X,drift(t[j+1]))
        for i in 0:n-1
            a,b=id(i,j),id(i+1,j)
            push!(F,j==0 ? (length(X),b,a) : (length(X),a,b))
        end
    end
    return [p+noise*randn(rng,Point) for p in X],F
end

@testset "Several changes of slope on rings with split panels" begin
    n,m=17,8
    level(i)=fld(i-1,n)
    R=random_rotation(Xoshiro(20132))
    for noise in (0.,8.e-5), jumps in ((),(2,4,6)), split in (true,false)
        X,F=clustered_tube(n,m,jumps,noise;split)
        A=MeshAnalysis(X,F)
        B=MeshAnalysis([R*p*8 .+ 1 for p in X],F)
        for w in (.06,2.2)
            s=decide(A,w)
            t=decide(B,8w)
            expected=BitVector(i<=n*(m+1) && j<=n*(m+1) && level(i)==level(j) &&
                             (level(i) in jumps || level(i) in (0,m)) for (i,j) in s.edges)
            @test count(expected)==n*(2+length(jumps))
            @test s.ray==expected
            @test (t.edges,t.ray,t.decision,t.reason)==(s.edges,s.ray,s.decision,s.reason)
        end
    end
end

# Sample a wall with a prescribed smooth or corner join along a space curve.
# The right and left derivatives differ only by twice the slope.
function test_curved_wall(n,curvature,delta,jitter,bend,seed)
    rng=Xoshiro(seed)
    X=Point[]
    F=NTuple{3,Int}[]
    i0=Set{Int}()
    for j in 0:2n, i in -n:n
        x=(i+(abs(i)==n || i==0 ? 0. : jitter*(rand(rng)-.5)))/n
        y=(j+(j in (0,2n) ? 0. : jitter*(rand(rng)-.5)))/n-1
        push!(X,Point(x+bend*y^2,y,curvature*(x^2+.35x*y-.23y^2 + .1x^3)+delta*abs(x)))
        i==0 && push!(i0,length(X))
    end
    for j in 1:2n, i in 1:2n
        a=(2n+1)*(j-1)+i
        b,c,d=a+1,a+2n+1,a+2n+2
        append!(F,rand(rng,Bool) ? [(a,b,c),(b,c,d)] : [(a,b,d),(a,c,d)])
    end
    return X,F,i0
end

@testset "Continuation through short plane strips" begin
    Q=random_rotation(Xoshiro(32174))
    for (n,c,jitter) in ((4,.39,.67),(16,0.,.45)), delta in (0.,.025), T in (Float32,Float64)
        X,F,center=test_curved_wall(n,c,delta,jitter,.1,12596+n)
        A=MeshAnalysis([Point(T.(Q*p .+ 2)) for p in X],F)
        for w in (.07,3.)
            s=decide(A,w)
            ridge=BitVector(delta!=0 && i in center && j in center for (i,j) in s.edges)
            @test count(ridge)==2n*(delta!=0)
            @test s.ray==(ridge .| (s.kind.===:boundary))
        end
    end
end

@testset "Slope changes on a surface with varying curvature" begin
    # A smooth wave makes the same order of turn as the added cusp.
    for m in (13,17)
        t=[j/m+.025sinpi(2j/m) for j in 0:m]
        for jumps in ((),(1,),(m-2,),(2,5),(2,4,6),(div(m,2),))
            radius=[.74-.18u+.23u^2+.21sin(4.4u) for u in t]
            for (i,k) in enumerate(jumps)
                radius .+= (-1)^i*.083 .* max.(0.,t.-t[k+1])
            end
            @test MC.varying_bend(t,radius,1.e-6,Settings())==Int[k+1 for k in jumps]
            @test MC.varying_bend(1 .- reverse(t),reverse(radius),1.e-6,Settings())==
                  Int[m-k+1 for k in reverse(jumps)]
        end
        x=(t.-.5).^2
        @test isnothing(MC.varying_bend(t,x.-1.e-4,1.e-6,Settings()))
    end
end

function registered_rings(role)
    t=role==1 ? collect(0:8)./8 : role==2 ? [0,.00032,.00064,.18,.32,.51,.73,.88,1] : .00025 .* collect(0:20)
    n=12
    m=length(t)-1
    id(i,j)=1+mod(i,n)+n*j
    X=Point[];F=NTuple{3,Int}[]
    for (j,s) in enumerate(t)
        a=if role==1
            1+.02s^2+.0012max(0.,s-.5)
        elseif role==2
            1+.7max(0.,s-.00064)
        elseif role==3
            1+.000015abs(j-11)
        else
            1+.0000015*(j-11)^2
        end
        b=role>=3 ? sqrt(2-a^2) : .76a
        for i in 0:n-1
            push!(X,Point(s,a*cospi(2i/n),b*sinpi(2i/n)))
        end
    end
    for j in 0:m-1,i in 0:n-1
        a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
        push!(X,(X[a]+X[b]+X[c]+X[d])/4)
        p=length(X)
        append!(F,((a,b,p),(b,c,p),(c,d,p),(d,a,p)))
    end
    for j in (0,m)
        push!(X,Point(t[j+1],0.,0.))
        for i in 0:n-1
            a,b=id(i,j),id(i+1,j)
            push!(F,j==0 ? (length(X),b,a) : (length(X),a,b))
        end
    end
    return X,F,t
end

@testset "Unit, orientation and shape of a registered section" begin
    for role in 1:3
        X,F,z=registered_rings(role)
        offset=(4,2,10)[role]
        station(i)=fld(i-1,12)
        for scale in (1.,1.8), axis in (-1.,1.)
            Y=[scale*Point(axis*p[1],p[2],p[3]) for p in X]
            A=MeshAnalysis(Y,F)
            g=only(A.groups)
            s=decide(A,.06scale)
            hit=findall(e->station(e[1])==station(e[2])==offset,s.edges)
            @test length(hit)==12
            @test count(g.corners)==12
            @test all(s.ray[hit])
            if role==3
                @test !any(g.generators)
                @test all(==(:undecided),s.decision[hit])
            elseif role==2
                r=1 .+ .7 .* max.(0.,z.-z[3])
                @test MC.fan_jumps(z,r,1.5e-6)==[3]
                @test MC.fan_jumps(-reverse(z),reverse(r),1.5e-6)==[7]
            end
        end
    end
end

@testset "Smooth change of shape at constant RMS radius" begin
    X,F,_=registered_rings(4)
    for Q in (I,random_rotation(Xoshiro(1270)))
        A=MeshAnalysis([Q*p for p in X],F)
        @test !any(only(A.groups).corners)
    end
end

@testset "A regular conic competes with a sparse bend" begin
    for n in (11,16,21)
        s=collect(0:n)./n
        for r in ([.8-.04u+.3sqrt(1-.89*(2u-1)^2) for u in s],
                  [.7+.08u-.2hypot(u-.4,.04) for u in s])
            @test MC.smooth_competitor(s,r,8,1e-10)
            @test MC.smooth_competitor(1 .- reverse(s),reverse(r),8,1e-10)
        end
        # A double root also gives a perfect implicit fit, but its
        # two branches touch at the cusp.
        @test !MC.smooth_competitor(s,.8 .+ abs.(s .- .5),8,1e-10)
    end
end

@testset "A rail with a displaced outer fit" begin
    # The full section and the local tangent fit may agree even when
    # extending a wider neighborhood predicts an off-center crossing.
    a=(;spanning=Bool[true,false,true,true],profile=[.12,.12,.12,NaN],
                     uncertainty=[.0004,.0004,.05,Inf])
    @test MC.supported_section(a,1,.121,.05)
    @test !MC.supported_section(a,1,.15,.05)
    @test all(e->!MC.supported_section(a,e,.121,.05),2:4)
end

@testset "A conic with its narrowest section inside a band" begin
    for n in (12,20), slope in (0.,.7,.95), a in (.005,.075)
        s=collect(0:n)./n
        r=.32 .- slope.*(s .- .5) .+ hypot.(s .- .25,a)
        for (t,h) in ((s,r),(1 .- reverse(s),reverse(r)))
            @test MC.smooth_competitor(t,h,7,1e-10)
            @test isempty(something(MC.varying_bend(t,h,2e-6,Settings()),Int[]))
        end
    end
    # Compare the analytic extrema with exact squares on both branches.
    @test MC.positive_branch(.5,.9,1.,0.,0.,1.)
    @test !MC.positive_branch(.5,1.5,1.,0.,0.,1.)
    @test !MC.positive_branch(-.1,0.,.5,-2.,2.,1.)
    @test MC.positive_branch(1.01,0.,1.,0.,0.,-1.)
    @test !MC.positive_branch(1.,0.,1.,0.,0.,-1.)
    @test !MC.positive_branch(.95,0.,1.,0.,-.5,-1.)
end

@testset "One conic taper, four panel subdivisions" begin
    # At δ=0 the radius has a cusp. Every positive δ gives a smooth
    # taper. Only the two end rims are common to both sets of rays.
    n,m,b=12,.7,.32
    for δ in (0.,.005), split in 1:4, closed in (true,false)
        s=collect(0:n)./n
        r=b .- m .* (s .- .5) .+ hypot.(s .- .25,δ)
        X=Point[]
        for (z,q) in zip(s,r),i in 0:11
            push!(X,Point(2z,q*cospi(2i/12),.76q*sinpi(2i/12)))
        end
        F=NTuple{3,Int}[]
        id(i,j)=1+mod(i,12)+12j
        for j in 0:n-1,i in 0:11
            u,v,w,h=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            if split==1 || split==2 && (i+j)%3==0
                push!(X,(X[u]+X[v]+X[w]+X[h])/4)
                p=length(X)
                append!(F,((u,v,p),(v,w,p),(w,h,p),(h,u,p)))
            else
                append!(F,(split==4 || iseven(i+j)) ? ((u,v,w),(u,w,h)) : ((u,v,h),(v,w,h)))
            end
        end
        for j in (0,n)
            closed || continue
            push!(X,Point(2s[j+1],0.,0.))
            for i in 0:11
                u,v=id(i,j),id(i+1,j)
                push!(F,j==0 ? (length(X),v,u) : (length(X),u,v))
            end
        end
        A=MeshAnalysis(X,F)
        on(i)=fld(i-1,12)
        R=random_rotation(Xoshiro(8574))
        B=MeshAnalysis([3R*x .+ 1. for x in X],F)
        for w in (.06,2.2)
            u=decide(B,3w)
            p=decide(A,w)
            truth=BitVector(on(i)==on(j) && (on(i) in (0,n) || (δ==0 && on(i)==div(n,4))) for (i,j) in p.edges)
            @test count(truth)==(δ==0 ? 36 : 24)
            @test p.ray==truth
            @test (p.edges,p.ray,p.decision,p.reason)==(u.edges,u.ray,u.decision,u.reason)
        end
    end
end
