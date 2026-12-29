# The generating meridian is a straight line followed by a circular
# or elliptical arc. At z=0 the outgoing derivative is zero, so the
# jump is exactly atan(delta). Test both diagonally divided cells and
# four triangles that meet at a sample of the curved wall.
function swept_wall(around, centers, stretch, delta)
    b,seen = Body(),Dict{Point,Int}()
    function point(t,a)
        z = t<=0 ? t : stretch*sin(t)
        r = t<=0 ? .68+delta*t : cos(t)-.32
        around==0 && return Point(r,a,z)
        return Point(r*cospi(a),r*sinpi(a),z)
    end
    n=around==0 ? 4 : around
    for k=0:n-1, i=-6:5
        s,t=i/8,(i+1)/8
        u,v=2k/n,(2k+2)/n
        x,y,z,w=point(s,u),point(s,v),point(t,v),point(t,u)
        if centers
            o=point((s+t)/2,(u+v)/2)
            for (a,c) in ((x,y),(y,z),(z,w),(w,x))
                triangle!(b,seen,i<0 ? 1 : 2,a,c,o)
            end
        else
            triangle!(b,seen,i<0 ? 1 : 2,x,y,w)
            triangle!(b,seen,i<0 ? 1 : 2,w,y,z)
        end
    end
    delta==0 && push!(b.smooth,(1,2))
    return b
end

@testset "Profiles of swept walls" begin
    rng=Xoshiro(292183)
    for n in (0,19,40), centers in (false,true), stretch in (1.,1.45), delta in (0.,.024,-.19)
        b=swept_wall(n,centers,stretch,delta)
        truth=true_creases(b)
        U=random_rotation(rng)
        a=MeshAnalysis([U*x.+2. for x in b.points],b.triangles)
        g=only(a.groups)
        s=decide(a,.05)
        wanted=BitVector(truth[minmax(e...)] for e in s.edges)
        @test s.ray == wanted
        @test all(i -> s.decision[i] === :undecided ||
                     (s.decision[i] === :crease)==wanted[i], eachindex(s.edges))
        @test count(>(0),g.sections) == (iszero(delta) ? 0 : iszero(n) ? 4 : n)
        @test all(theta -> !(theta>0) || abs(theta-abs(atan(delta))) < 1e-5,g.sections)
    end
end

@testset "Repeated vertices and measurement resolution" begin
    b=box((1.,1.25,.75),4)
    U=random_rotation(Xoshiro(937))
    X=[Point(Float32.(U*x)) for x in b.points]
    g=only(MeshAnalysis(X,b.triangles).groups)
    @test g.profile.base.resolution >= eps(Float32)/4
    @test count(analyze_edges(X,b.triangles,.2).ray) == 48

    # Rounded copies on every face. Keep the reported input sides even
    # when they can be paired consistently in the physical shell.
    rng = Xoshiro(19)
    loose,faces,source=facet_soup(b,rng;change=p -> p+2eps()*Point(randn(rng,3)))
    a=MeshAnalysis(loose,faces)
    s=decide(a,.3)
    truth=true_creases(b)
    @test count(==(:boundary),s.kind) > 9length(faces)÷4
    @test count(==(:seam),s.decision) > length(faces)
    @test all(i -> s.ray[i] == truth[minmax(source[s.edges[i][1]],source[s.edges[i][2]])],
              eachindex(s.edges))
end

@testset "A positive gap and an exactly sampled shallow fold" begin
    for gap in (1e-14,1e-9,1e-7,1e-4,.01)
        b = box((1.,1.,1.),3)
        x,t = together(b,moved(b,p -> p+Point(1+gap,0.,0.)))
        a = MeshAnalysis(x,t)
        @test length(a.groups) == 2
        s = decide(a,.01)
        @test length(s.edges) == 324
        @test count(s.ray) == 72
        @test all(==(:none),s.reason)
    end
    for slope in (0.,1e-14,1e-11,1e-7,1e-5,.01)
        b = sheet((x,y) -> slope*abs(x),[-1.,0.,1.],(6,7),8)
        a = MeshAnalysis(b.points,b.triangles)
        ridge = findall(e -> b.points[e[1]][1] == b.points[e[2]][1] == 0, a.panels.edges)
        @test length(ridge) == 8
        @test all(==(iszero(slope) ? :seam : :crease),a.panels.kind[ridge])
        for w in (1e-8,.1)
            s = decide(a,w)
            @test all(==(!iszero(slope)),s.ray[ridge])
            @test all(!=(iszero(slope) ? :crease : :seam),s.decision[ridge])
        end
    end
end

@testset "Position, storage precision and units" begin
    rng=Xoshiro(92053)
    b=cylinder(1.,2.,54,9,9)
    for body in (b, sphere(1.,16,8), sheet((x,y)->.014abs(x)+.12x*y+.07y^2,[-1.,0.,1.],(4,4),5))
        for T in (Float32, Float64)
            X = [Point(T.(p)) for p in body.points]
            U = random_rotation(rng)
            F = body.triangles
            P = [1.237*(U*p)+Point(5e3,-1e4,7e3) for p in X]
            a = MeshAnalysis(X,F)
            c = MeshAnalysis(P,F)
            truth = true_creases(body)
            for w in (.12, 2.)
                s,t = decide(a,w), decide(c,1.237w)
                @test s.edges == t.edges
                @test s.ray == t.ray
                @test s.decision == t.decision
                @test s.reason == t.reason
                @test s.ray == BitVector(truth[minmax(e...)] for e in s.edges)
            end
        end
    end
end

@testset "One segment per joined or divided ray edge" begin
    b=box((1.,1.25,.75),4)
    r=Xoshiro(431)
    X,T,vertex=facet_soup(b,r;change=p -> p+eps()*Point(randn(r,3)))
    a=MeshAnalysis(X,T)
    s=decide(a,.1)
    h=ray_segments(a,.1)
    wanted=Set(e for (e,c) in true_creases(b) if c)
    @test length(h.edges) == length(wanted) == 48
    @test Set(minmax(vertex[i],vertex[j]) for (i,j) in h.edges) == wanted
    @test Set(Iterators.flatten(h.sources)) == Set(findall(s.ray))
    @test all(v -> issorted(v) && allunique(v),h.sources)
    for n in (2,5,70)
        P=Point[(i/n,0,0) for i in 0:n]
        append!(P,Point[(.5,1,0),(.5,0,1)])
        F=[(1,n+1,n+2)]
        append!(F,[(i+1,i,n+3) for i in 1:n])
        A=MeshAnalysis(P,F)
        k=ray_segments(A,.05)
        long=A.panels.sides[1][1]
        @test (1,n+1) ∉ k.edges
        @test count(v -> long in v,k.sources) == n
        @test length(k.edges)==4+n
        @test all(i -> (i,i+1) in k.edges,1:n)
    end
    u=MeshAnalysis([zero(Point)],[(1,1,1)])
    @test isempty(ray_segments(u,1.).edges)
    @test_throws ArgumentError ray_segments(u,0.)
end

@testset "Overlapping ray segments at a fin" begin
    # The two coplanar faces already share their whole side. A fin
    # divides only its own copy, so facet pairing cannot split the pair.
    x = Point[(0,0,0),(1,0,0),(.5,0,0),(.5,1,0),(.5,0,1),(.5,-1,0)]
    f = [(1,2,4),(1,3,5),(3,2,5),(1,2,6)]
    for q in (-970,0,970), p in ([1,2,3,4,5,6],[5,3,1,6,2,4])
        P = [ldexp.(x[i] + Point(1,2,-4),q) for i in p]
        ids = invperm(p)
        T = [map(i -> ids[i],t) for t in f]
        a = MeshAnalysis(P,T)
        long,left,right = [a.panels.sides[i][1] for i in 1:3]
        h = ray_segments(a,ldexp(.05,q))
        got = Dict(minmax(p[i],p[j]) => v for ((i,j),v) in zip(h.edges,h.sources))
        @test !haskey(got,(1,2))
        @test got[(1,3)] == [long,left]
        @test got[(2,3)] == [long,right]
        @test count(v -> long in v,h.sources) == 2
    end

    # Separate lines that cross, or differ by only one stored unit.
    # The coincident subsegment, however, inherits both sources.
    δ = nextfloat(0.)
    X = Point[(0,0,-0.),(4,4,0),(1,1,0),(3,3,0),
              (1,1,δ),(3,3,δ),(1,3,0),(3,1,0)]
    entries = Dict((1,2)=>[1],(3,4)=>[2],(5,6)=>[3],(7,8)=>[4])
    h = MC.split_ray_overlaps(entries,X)
    @test length(h)==5
    @test h[(1,3)] == h[(2,4)] == [1]
    @test sort(h[(3,4)]) == [1,2]
    @test h[(5,6)] == [3] && h[(7,8)] == [4]

    # The coordinates of a rotated midpoint can fall off the line.
    # The end vertices agree in both descriptions of the joint.
    Y = [Point(i,2i,-i) for i in (0.,1.,.5,.25,.75)]
    Y[3] += Point(0,eps(),0)
    Y[4] -= Point(0,eps(),0)
    Y[5] += Point(eps(),0,0)
    D = Dict((1,3)=>[1], (2,3)=>[2], (1,4)=>[3], (4,5)=>[4], (2,5)=>[5])
    pieces = MC.split_ray_overlaps(D,Y)
    @test length(pieces) == 4
    @test sort(pieces[(1,4)]) == [1,3]
    @test sort(pieces[(3,4)]) == [1,4]
    @test sort(pieces[(3,5)]) == [2,4]
    @test sort(pieces[(2,5)]) == [2,5]

    # A common endpoint alone cannot identify two rays. A large
    # translation in an unrelated axis cannot hide a resolved kink.
    V = Point[(1e250,0,0),(1e250,1,0),(1e250,.5,eps())]
    short = Dict((1,2)=>[1],(1,3)=>[2])
    @test MC.split_ray_overlaps(short,V) == short
    V[3] = Point(1e250,.5,1e-12)
    full = merge(short,Dict((2,3)=>[3]))
    @test MC.split_ray_overlaps(full,V) == full
end

# The cubic term changes the bend across the sheet. The slope still
# jumps by exactly 2δ along u = 0 even when this line curves in space.
@testset "Weak slope on a curved sheet" begin
    rng = Xoshiro(1246)
    for δ in (0., .025, -.025), warped in (false,true), irregular in (nothing,Dice(6784))
        b = sheet((u,v) -> δ*abs(u) + .09*(u^2+.35u*v-.23v^2+.1u^3),
                  [-1.,0.,1.], (12,12), 24; irregular)
        iszero(δ) && push!(b.smooth,(1,2))
        R = random_rotation(rng)
        P = [R*Point(u+warped*.1v^2,v,z) for (u,v,z) in b.points]
        a = MeshAnalysis(P,b.triangles)
        truth = true_creases(b)
        for w in (.07,3.)
            s = decide(a,w)
            expected = BitVector(truth[minmax(e...)] for e in s.edges)
            @test s.ray == expected
            @test all(i -> s.decision[i] == :undecided ||
                           (s.decision[i] == :crease) == expected[i], eachindex(expected))
        end
    end
end

@testset "A crease and a rounded shoulder on a curved sheet" begin
    R = random_rotation(Xoshiro(32671))
    for δ in (-.025,.025), rounded in (false,true)
        n = 9
        radius = rounded ? .25/n : 0.
        # The two surfaces have the same samples at u=0. Only the
        # sharp one has unequal limiting slopes (difference 2δ).
        b = sheet((u,v) -> .17*(u^2+.35u*v-.23v^2+.1u^3) +
                           δ*(hypot(u,radius)-radius), [-1.,0.,1.], (n,n), 2n)
        for k in (0,-450,450)
            X = k==0 ? b.points : [ldexp.(-(R*p).+2., k) for p in b.points]
            A = MeshAnalysis(X,b.triangles)
            g = only(A.groups)
            E = g.profile.base
            s = decide(A,ldexp(3.,k))
            ix = findall(e -> b.points[e[1]][1]==b.points[e[2]][1]==0, s.edges)
            @test length(ix)==2n
            part, localid = Dict(E.parts), Dict(g.mapping)
            keys = [part[localid[i]] for i in ix]
            @test all(i -> MC.ridge_check(E,i) === (rounded ? :offset : :aligned), keys)
            @test all(==(!rounded),g.traced[keys])
            @test all(==(!rounded),s.ray[ix])
            @test all(!=(rounded ? :crease : :seam),s.decision[ix])
        end
    end
end

@testset "Rounding after changes of frame" begin
    rng = Xoshiro(6129)
    for δ in (0.,.023,-.025)
        b = sheet((x,y) -> .11x^2+.05y^2+δ*abs(x), [-1.,0.,1.],(8,8),16)
        X = [Point(Float32.(p)) for p in b.points]
        U = random_rotation(rng)
        Y = [U*p for p in X]
        # All local coordinates in the first frame fit a Float32.
        # After rotation this indication of prior precision is lost.
        a = MeshAnalysis(X,b.triangles)
        c = MeshAnalysis(Y,b.triangles)
        center = sum(X)/length(X)
        expected = 2sqrt(3)*eps(Float32)*maximum(p->norm(p-center),X)
        for g in (only(a.groups),only(c.groups))
            @test ldexp(g.profile.base.resolution,-g.power) ≈ expected
        end
        for w in (.03,1.,3.)
            s,t = decide(a,w),decide(c,w)
            @test s.edges == t.edges
            @test s.ray == t.ray
            @test s.decision == t.decision
            @test s.reason == t.reason
        end
    end
end

@testset "Facing rims on circular bands with unequal mesh counts" begin
    rng = Xoshiro(5322)
    for (m,n,k,seed) in ((17,6,2,798821),(15,22,4,650914)), mode in (:join,:step,:cone,:gap,:close)
        dice = Dice(seed)
        band(j,a,b) = revolved([(line(a,b),k)],j;irregular=dice)
        dz = mode===:gap ? .001 : mode===:close ? 1e-12 : 0.
        r = mode===:step ? 1.02 : 1.
        a = band(m,(1.,0.),(1.,1.))
        b = band(n,(r,1. + dz),(mode===:cone ? .95 : r,2. + dz))
        X,F = together(a,b)
        U = random_rotation(rng)
        for (Y,T) in ((X,F),([U*p .+ 1. for p in X],reverse(reverse.(F))))
            A = MeshAnalysis(Y,T)
            for w in (.02,2.)
                s = decide(A,w)
                at(levels) = findall(e -> X[e[1]][3]==X[e[2]][3] &&
                                     X[e[1]][3] in levels, s.edges)
                ends = at((0.,2. + dz))
                rim = at((1.,1. + dz))
                @test length(ends)==length(rim)==m+n
                @test all(s.ray[ends])
                @test all(==(mode!==:join),s.ray[rim])
                if mode===:join
                    @test all(==(:undecided),s.decision[rim])
                    @test all(==(:joint),s.reason[rim])
                end
            end
        end
    end
end

@testset "Round bands across a change of precision or an axial slot" begin
    U = random_rotation(Xoshiro(713831))
    for (m,n,T,dz,step,taper) in (
        (17,23,Float32,0.,0.,0.),
        (17,23,Float32,.021,0.,0.),
        (11,19,Float32,1e-12,0.,0.),
        (13,28,Float32,0.,0.,.07),
        (13,28,Float32,0.,eps(Float32),0.),
        (11,19,Float64,1e-14,0.,0.),
        (17,23,Float64,eps(),0.,0.),
        (17,23,Float64,0.,eps(),0.),
        (11,19,Float64,0.,0.,1e-10))
        # The common end of the ideal cylinder is at z=0. Even the
        # small positive slot is representable in the original file.
        a = revolved([(line((1.,-.75),(1.,0.)),3)],m)
        b = revolved([(line((1. + step,dz),(1. + step - taper,dz+.75)),3)],n)
        X,F = together(a,b)
        P = [Point(T.(x)) for x in X]
        join = iszero(dz) && iszero(step) && iszero(taper)
        for Y in (P,[U*p for p in P])
            A = MeshAnalysis(Y,F)
            for w in (.29,2.)
                s = decide(A,w)
                at(z) = findall(e -> X[e[1]][3]==X[e[2]][3] && X[e[1]][3] in z,s.edges)
                ends = at((-.75,dz+.75))
                rims = at((0.,dz))
                @test length(ends) == length(rims) == m+n
                @test all(s.ray[ends])
                @test all(==(!join),s.ray[rims])
                @test all(==(:undecided),s.decision[rims])
            end
        end
    end
end

@testset "Long bands in a rotated single precision export" begin
    # Derive rim membership from the construction, before quantization.
    R = (@SMatrix [2. 2. -1.; -1. 2. 2.; 2. -1. 2.])/3
    for (m,n,L,shift) in ((13,19,32.,2.), (6,17,128.,2.), (17,23,64.,0.)),
        mode in (:join,:step,:gap,:cone,:taper)
        X = Point[]
        F = NTuple{3,Int}[]
        middle = Bool[]
        for (half,N) in enumerate((m,n))
            base = length(X)
            for k in 0:2, i in 0:N-1
                t = k/2
                z = L*(half-2+t)
                r = mode===:cone ? 1. + .16*z/L : 1.
                if half==2
                    mode===:taper && (r-=.12t)
                    mode===:step && (r+=.02)
                    mode===:gap && (z+=.02)
                end
                p = R*Point(r*cospi(2i/N),r*sinpi(2i/N),z+shift*L)
                push!(X,Point(Float32.(p)))
                push!(middle,k==(half==1 ? 2 : 0))
            end
            for k in 0:1, i in 1:N
                a = base+k*N+i
                b = base+k*N+mod1(i+1,N)
                push!(F,(a,b,a+N),(b,b+N,a+N))
            end
        end
        for Y in (X,[Point(p[2],p[3],p[1]) for p in X])
            A = MeshAnalysis(Y,F)
            for w in (.025,2.)
                s = decide(A,w)
                rims = findall(e -> middle[e[1]] && middle[e[2]],s.edges)
                @test length(rims)==m+n
                @test all(==(:undecided),s.decision[rims])
                @test all(==(mode in (:gap,:step,:taper)),s.ray[rims])
                if mode in (:join,:cone)
                    @test all(==(:joint),s.reason[rims])
                end
            end
        end
    end
end

@testset "One regular band stored in single precision" begin
    @test MC.rounding_cell(1.,0)==(-2.0^-25,2.0^-24)
    @test MC.rounding_cell(-1.,0)==(-2.0^-24,2.0^-25)
    @test MC.rounding_cell(-0.,30)==(0.,0.)
    @test isnothing(MC.rounding_cell(1. + eps(),0))
    @test isnothing(MC.rounding_cell(Float64(floatmax(Float32)),0))
    @test isnothing(MC.rounding_cell(Float64(floatmin(Float32)),0))
    # One shift must work at every station and on all three axes.
    @test MC.band_shift([Point(0.,1.,floatmin(Float32))],1:1)==0
    @test isnothing(MC.band_shift([Point(2.0^-500,0.,2.0^500)],1:1))
    for power in (-687,743)
        z = ldexp.(Point(1.,-.5,0.),power)
        k = MC.band_shift([z],1:1)
        for j in 1:3
            @test MC.rounding_cell(ldexp(z[j],k),-power-k)==
                  MC.rounding_cell(ldexp(z[j],-power),0)
        end
    end
    R = (@SMatrix [2. 2. -1.; -1. 2. 2.; 2. -1. 2.])/3
    function pair(mode; h=1.)
        X = Point[]
        F = NTuple{3,Int}[]
        middle = Bool[]
        for (half,N) in enumerate((13,19))
            base = length(X)
            for k in 0:2, i in 0:N-1
                t = k/2
                z = half==1 ? t-1 : h*t
                r = mode===:cone ? 1. + .125z : 1.
                a = 2i/N
                if half==2
                    mode===:step && (r+=2.0^-28)
                    mode===:gap && (z+=2.0^-28)
                    mode===:taper && (r-=2.0^-28*t)
                    mode===:tiny && (z+=2.0^-34)
                    mode===:phase && (a+=.015)
                end
                p = R*Point(r*cospi(a),r*sinpi(a),z)
                push!(X,half==2 ? Point(Float32.(p)) : p)
                push!(middle,k==(half==1 ? 2 : 0))
            end
            for k in 0:1, i in 1:N
                a = base+k*N+i
                b = base+k*N+mod1(i+1,N)
                push!(F,(a,b,a+N),(b,b+N,a+N))
            end
        end
        return X,F,middle
    end
    # At this smaller gap the *same* stored points and triangles
    # are also a continuous tube with a different second length.
    @test pair(:tiny)==pair(:join;h=1. + 2.0^-33)
    @test first(pair(:tiny))!=first(pair(:join))
    for mode in (:join,:cone,:gap,:step,:taper,:phase,:tiny)
        X,F,middle = pair(mode)
        for power in (-687,-12,0,12,743)
            points = [ldexp.(p,power) for p in X]
            triangles = power==0 ? F : reverse(reverse.(F))
            a = MeshAnalysis(points,triangles)
            for w in (.01,2.)
                s = decide(a,ldexp(w,power))
                rims = findall(e -> middle[e[1]] && middle[e[2]],s.edges)
                @test length(rims)==32
                @test all(==(:undecided),s.decision[rims])
                @test all(==(:joint),s.reason[rims])
                # No matching sample at different phases. The selector
                # keeps both open rims as a conservative guess.
                @test all(==(mode in (:gap,:step,:taper,:phase)),s.ray[rims])
            end
        end
    end
end

@testset "A taper is not a hole between two bands" begin
    # For positive slope the upper band points away from the
    # circle center, and for negative slope the lower band does.
    # Both pairs of rims describe one continuous wall.
    for (m,n) in ((13,19),(23,17)), slope in (-.25,.25),
        mode in (:join,:gap,:step,:kink)
        X = Point[]
        F = NTuple{3,Int}[]
        mid = Bool[]
        R = (@SMatrix [2. 2. -1.; -1. 2. 2.; 2. -1. 2.])/3
        for (h,N) in enumerate((m,n))
            base = length(X)
            for k in 0:3, i in 0:N-1
                d = h-2+k/3
                r = 1+slope*d
                z = d
                if h==2
                    mode===:gap && (z+=.0125)
                    mode===:step && (r+=.0125)
                    mode===:kink && (r-=.1*d)
                end
                p = R*Point(r*cospi(2i/N),r*sinpi(2i/N),z)
                push!(X,Point(Float32.(p)))
                push!(mid,d==0)
            end
            for k in 0:2, i in 1:N
                a = base+k*N+i
                b = base+k*N+mod1(i+1,N)
                push!(F,(a,b,a+N),(b,b+N,a+N))
            end
        end
        a = MeshAnalysis(X,F)
        for w in (.001,2.)
            s = decide(a,w)
            rims = findall(e -> mid[e[1]] && mid[e[2]],s.edges)
            @test length(rims)==m+n
            @test all(==(mode!==:join),s.ray[rims])
            @test all(==(:undecided),s.decision[rims])
            sources = Set(Iterators.flatten(ray_segments(a,w).sources))
            @test intersect(sources,Set(rims)) == Set(rims[s.ray[rims]])
        end
    end
end
