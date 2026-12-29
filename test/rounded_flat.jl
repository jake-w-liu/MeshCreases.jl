@testset "Coplanar triangles surrounded by small turns" begin
    # Along d=0 the background and either rounded part have one
    # continuous tangent. The term -0.6|d| creates a nonzero change
    # of slope on every center segment. Rounding can make several
    # adjacent facets agree exactly on a false tangent plane.
    for (p,q,grade) in ((6,5,0.), (9,6,.24))
        X=Point[]
        F=NTuple{3,Int}[]
        for j in -q:q, i in -p:p
            u,v=i/p,j/q
            d=u*(1+grade*(1-abs(u))*(.1+.4v^2))
            w=1.3/p
            r=d/w
            rounded=p==6 ? hypot(1.,r) : 2/pi*r*atan(r)
            z=.12d^2+.063v^2+.029d*v+.071*(1-.125v^2)*(w*rounded-.6abs(d))
            push!(X,Point(Float32.(Point(d+.13v^2,v,z).+10000.)))
            (i==-p || j==-q) && continue
            a=length(X)-2p-2
            b,c,e=a+1,a+2p+1,length(X)
            append!(F,iseven(i+j) ? ((a,b,c),(b,e,c)) : ((a,b,e),(a,e,c)))
        end
        center=Set((i,i+2p+1) for i in p+1:2p+1:length(X)-2p-1)
        @test length(center)==2q
        for (P,T) in ((X,F),([Point(-x[2],x[3],x[1]).-Point(-10000.,10000.,10000.) for x in X],
                             [(i,k,j) for (i,j,k) in reverse(F)]))
            model=MeshAnalysis(P,T)
            for w in (.06,2.2)
                s=decide(model,w)
                middle=findall(e->minmax(e...) in center,s.edges)
                @test length(middle)==2q
                @test all(i->s.decision[i]!=:seam,middle)
                @test all(i->s.kind[i]!=:boundary || s.ray[i],eachindex(s.edges))
            end
        end
    end
end

@testset "Interior samples and the rim of a flat patch" begin
    for n in (5,7,12), level in (0., .04), traced in (false,true)
        u(i)=Point(cospi(2i/n),sinpi(2i/n),0.)
        X=vcat([u(i) for i in 1:n],[2u(i)+Point(0.,0.,level) for i in 1:n])
        if traced
            push!(X,Point(0.,0.,0.))
            F=[(2n+1,i,mod1(i+1,n)) for i in 1:n]
        else
            F=[(1,i,i+1) for i in 2:n-1]
        end
        for i in 1:n
            j=mod1(i+1,n)
            append!(F,((i,n+i,n+j),(i,n+j,j)))
        end
        a=MeshAnalysis(X,F)
        g=only(a.groups)
        E=g.profile.base
        chords=traced ? Set((i,2n+1) for i in 1:n) : Set((1,i) for i in 3:n-1)
        marked=0
        for (k,e) in E.parts
            i,j=E.edges[k]
            minmax(g.original[i],g.original[j]) in chords || continue
            marked+=1
            @test E.flat[e]
            @test g.unresolved[e]==(!traced && level>0.)
        end
        @test marked==length(chords)
        s=decide(a,.1)
        core=findall(e->minmax(e...) in chords,s.edges)
        @test length(core)==length(chords)
        if level==0.
            @test all(i->s.decision[i]==:seam,core)
        elseif !traced
            @test all(i->s.decision[i]==:undecided,core)
        end
    end
end

@testset "Independent support along the two borders of a strip" begin
    # The flat region is a trapezoid. Its two opposite sides can
    # carry independent samples, or just one of them can. The outer
    # annulus bends down along the entire perimeter.
    Q = @SMatrix [-1. 2. 2.; 2. -1. 2.; 2. 2. -1.]
    R = Q/3
    for (nl,nr) in ((2,1),(6,1),(1,4),(2,2),(6,2),(3,7)), slope in (0.,.21)
        rail(x,y)=Point(x*(1+slope*y),y,0.)
        X=vcat([rail(-1.,2i/nl-1) for i in 0:nl],
               [rail(1.,2i/nr-1) for i in 0:nr])
        n=length(X)
        F=NTuple{3,Int}[]
        i,j=1,nl+2
        inner=Set{Tuple{Int,Int}}()
        while i<nl+1 || j<n
            if j==n || (i<=nl && (i-1)*nr <= (j-nl-2)*nl)
                push!(F,(i,j,i+1))
                i+=1
            else
                push!(F,(i,j,j+1))
                j+=1
            end
            (i<nl+1 || j<n) && push!(inner,(i,j))
        end
        @test length(inner)==n-3
        rim=vcat(collect(nl+1:-1:1),collect(nl+2:n))
        append!(X,[2p-Point(0.,0.,.04) for p in X])
        for k in eachindex(rim)
            a,b=rim[k],rim[mod1(k+1,n)]
            append!(F,((a,a+n,b+n),(a,b+n,b)))
        end
        rev=[(a,c,b) for (a,b,c) in reverse(F)]
        for (Y,T,w) in ((X,F,.1),([Point(p[3],-p[1],p[2]) for p in X],rev,.1),
                        ([R*p*1000 for p in X],F,100.),([R*p*.001 for p in X],rev,.0001))
            A=MeshAnalysis(Y,T)
            g=only(A.groups)
            E=g.profile.base
            seen=0
            for (k,e) in E.parts
                a,b=E.edges[k]
                minmax(g.original[a],g.original[b]) in inner || continue
                seen+=1
                @test E.flat[e]
                @test g.unresolved[e]==(min(nl,nr)==1)
            end
            @test seen==length(inner)
            s=decide(A,w)
            interior=findall(e->minmax(e...) in inner,s.edges)
            @test length(interior)==length(inner)
            if min(nl,nr)==1
                @test all(k->s.decision[k]===:undecided,interior)
            else
                @test all(k->s.decision[k]===:seam,interior)
            end
        end
    end
end

@testset "Separate and complete straight borders" begin
    X=[Point(i,j,0.) for j in (0,1) for i in 0:3]
    rails=Dict(1=>Set(1:4),2=>Set(5:8))
    tol=1e-9
    @test MC.separate_rails(X,rails,8,tol)
    @test !MC.separate_rails(X,rails,9,tol)
    # Two adjacent segments share a corner. A straight line
    # split across two neighbours still supplies only one rail.
    @test !MC.separate_rails(X,Dict(1=>Set(1:4),2=>Set(4:8)),9,tol)
    line=[Point(i,0.,0.) for i in 1:8]
    @test !MC.separate_rails(line,rails,8,tol)
    # Local chords can miss a turn over a longer distance.
    arc=[Point(i,2tol*j*(i-4)^2/4,0.)+Point(0.,j,0.) for j in (0,1) for i in 0:8]
    @test !MC.separate_rails(arc,Dict(1=>Set(1:9),2=>Set(10:18)),18,tol)
end

@testset "Coordinate intervals and changes of tangent" begin
    # Q describes the two-dimensional space of planes through
    # three collinear sample positions. At the critical separation
    # the only feasible line touches both sides of the rounding box.
    B=hcat(ones(3),[-1.,0.,1.])
    Q=svd(B).U
    for sign in (-1.,1.)
        @test MC.cell_fit(Q,sign*[0.,.99,0.])===:inside
        @test MC.cell_fit(Q,sign*[0.,1.01,0.])===:outside
        @test MC.cell_fit(Q,sign*[0.,1.,0.])===:unknown
    end
    @test MC.box_status(hcat(B,B[:,1]),ones(3,3))===:unknown
    @test MC.box_status(hcat(ones(5),ones(5)),ones(5,3))===:unknown
    @test MC.box_status(B,hcat(zeros(3),[0.,1.1,0.],ones(3)))===:outside

    # The two middle secants of z = a(s^2 - abs(s)/p) coincide.
    # The two limiting slopes on the center line are a/p and -a/p.
    # The other surfaces exercise a trace away from the middle, two
    # opposite folds, and a change in speed without a change of normal.
    function rounded_patch(p,q,kind,reverse_cells)
        X=Point[]
        F=NTuple{3,Int}[]
        k=2
        for j in -q:q, i in -p:p
            s,t=i/p,j/q
            x,y=s+.085t^2+.012s*t,t-.04s^2
            d=(i-k)/p
            z=.1s^2-.087t^2+.021s*t-.042t^3+.04s^2*t
            if kind===:cancel
                x,y=s+.125t^2,t
                z=.19*(1+.11t)*(s^2-abs(s)/p)+.09t^2+.036s*t
            elseif kind===:pair
                z+=.06*(abs(d)-.8abs(s+k/p))
            elseif kind===:diagonal
                d=(i+(reverse_cells ? j : -j)-k)/p
                z+=.055*(1-.3t^2)*abs(d)
            elseif kind in (:speed,:turn,:twist,:quadratic,:varying,:graph)
                x+=.1abs(d)
                kind!==:turn && (y=t)
                z=.14x+.055t^2
                # With y=t the one-sided tangents stay parallel
                # when the speed changes. Test variable directions,
                # transverse curvature and a smooth quadratic graph.
                kind===:twist && (z+=.025x*t)
                kind===:quadratic && (z+=.08d^2)
                kind===:varying && (z+=.08d^3)
                kind===:graph && (z+=.08x^2)
            elseif kind===:round
                z+=.055*(1-.3t^2)*hypot(d,.12)
            end
            push!(X,Point(x,y,z))
            (i==-p || j==-q) && continue
            c=length(X)
            a=c-2p-2
            back=kind===:diagonal ? reverse_cells : reverse_cells && isodd(i+j)
            append!(F,back ? ((a,a+1,c-1),(a+1,c,c-1)) : ((a,a+1,c),(a,c,c-1)))
        end
        target=Set{Tuple{Int,Int}}()
        for j in -q:q-1
            # With y=t-.04s^2 the triple product of the tangents
            # and their jump at d=0 equals -.00176*s*t. No interval
            # midpoint on the trace has t=0. With y=t it vanishes.
            i=kind===:cancel ? 0 : kind===:diagonal ? k+(reverse_cells ? -j : j) : k
            stride=kind===:diagonal ? (reverse_cells ? -1 : 1) : 0
            kind in (:pair,:diagonal,:cancel,:turn) || continue
            abs(i)<=p && abs(i+stride)<=p || continue
            u=(j+q)*(2p+1)+i+p+1
            push!(target,(u,u+2p+1+stride))
            kind===:pair && push!(target,(u-2k,u-2k+2p+1))
        end
        return X,F,target
    end

    # Keep a weak real fold at the same spacing as the smooth
    # control. A cubic perturbation can fit the rounded coordinates
    # here even when a quadratic surface explains the whole grid.
    for kind in (:turn,:speed), back in (false,true)
        X,F,target=rounded_patch(6,6,kind,back)
        R=(@SMatrix [2. -2. 1.; 1. 2. 2.; -2. -1. 2.])/3
        A=MeshAnalysis([ldexp.(round.(ldexp.(R*x,8)),-8) for x in X],F)
        for wave in (.06,2.2)
            s=decide(A,wave)
            interior=findall(!=(:boundary),s.kind)
            @test Set(minmax(s.edges[i]...) for i in interior if s.ray[i])==target
            @test all(i->s.decision[i]===:undecided,interior)
        end
    end

    for kind in (:cancel,:diagonal,:pair,:speed,:turn,:round,:plain,:twist,:quadratic,:varying,:graph), back in (false,true)
        X,F,target=rounded_patch(8,6,kind,back)
        R=(@SMatrix [2. -2. 1.; 1. 2. 2.; -2. -1. 2.])/3
        Y=[Point(Float32.(R*x .+ 40000.)) for x in X]
        Z=[Point(v[3],-v[1],v[2])-Point(40000.,-40000.,40000.) for v in Y]
        ref=Dict{Tuple{Int,Int},Symbol}()
        rot=(@SMatrix [1. 2. 2.; 2. -2. 1.; 2. 1. -2.])/3
        M=[rot*v .+ 7 for v in Y]
        for (pose,P,T) in ((1,Y,F),(4,M,F),(2,Z,[(b,a,c) for (a,b,c) in reverse(F)]),(3,X,F))
            A=MeshAnalysis(P,T)
            for w in (.06,2.2)
                s=decide(A,w)
                chosen=Set(minmax(e...) for (i,e) in enumerate(s.edges) if s.kind[i]!=:boundary && s.ray[i])
                @test chosen==target
                @test all(i->s.kind[i]!=:boundary || s.ray[i],eachindex(s.edges))
                labels=Dict(minmax(e...)=>s.decision[i] for (i,e) in enumerate(s.edges) if s.kind[i]!=:boundary)
                @test all(tag===:undecided || (tag===:crease)==(e in target) for (e,tag) in labels)
                if w==.06
                    pose==1 && (ref=labels)
                    pose in (2,4) && @test labels==ref
                end
            end
        end
    end
end

@testset "Feasible coordinates and a hidden second fold" begin
    # The least squares prediction at the middle point is 0.33,
    # outside its permitted interval. A feasible line exists.
    H=hcat(ones(3),[-1.,0.,1.])
    Y=hcat([0.,.99,0.],[0.,-.99,0.],[1.,2.,3.])
    @test maximum(abs,Y-H*(H\Y))>.5
    C=zeros(2,3)
    @test MC.box_status(H,Y,C)===:inside
    @test maximum(abs,Y-H*C)<.5

    # The two different surfaces give the same stored points. The
    # second slope jump is small and positive in magnitude at x=3/4.
    for gain in (.9,1.,1.16)
        X=Point[]
        Y=Point[]
        F=NTuple{3,Int}[]
        for j in -9:9,i in -12:12
            s,t=i/12,j/9
            z=.19*(1+.11t)*(s^2-gain*abs(s)/12)
            delta=(gain==1.16 ? .0007 : .0004)*max(s-.75,0.)
            push!(X,Point(Float32.(Point(s,t,z).+40000.)))
            push!(Y,Point(Float32.(Point(s,t,z-delta).+40000.)))
            (i==-12 || j==-9) && continue
            u=length(X)
            append!(F,((u-26,u-25,u),(u-26,u,u-1)))
        end
        @test X==Y
        a=MeshAnalysis(X,F)
        line=Set((i,i+25) for i in 22:25:472)
        for w in (.06,2.2)
            s=decide(a,w)
            hidden=findall(e->minmax(e...) in line,s.edges)
            @test length(hidden)==18
            @test all(i->s.decision[i]===:undecided,hidden)
        end
    end
end

@testset "Competing explanations in both grid directions" begin
    X=Point[Point(round(40i+.7abs(i)+.744),40j,round(-1.8i+.157))
            for j in -5:5 for i in -6:6]
    F=NTuple{3,Int}[]
    for j in 1:10, i in 1:12
        v=13j+i+1
        append!(F,((v-14,v-13,v),(v-14,v,v-1)))
    end
    mirror=[13j+14-i for j in 0:10 for i in 1:13]
    for (P,T) in ((X,F),(X[mirror],[(mirror[a],mirror[b],mirror[c]) for (a,b,c) in reverse(F)]))
        m=first(MC.connect(P,T,1e-14,pi/3))
        @test !isnothing(MC.warped_grid(m))
        @test isnothing(MC.stored_sheet((;mesh=m,settings=Settings()),1.,true))
    end
end

@testset "Uneven spacing on a cubic wall" begin
    # The one-sided speeds in x differ. With x(0,v)=0 the
    # derivative of s^3 with respect to x still vanishes on
    # both sides. Adding j*abs(s) creates a slope difference
    # j*(1/speed_left+1/speed_right) at every station.
    function rate_grid(n,r,family,jump)
        X=Point[]
        F=NTuple{3,Int}[]
        for j in -n:n, i in -n:n
            s,v=i/n,j/n
            x=s+.125abs(s)
            y=v
            slope=0.
            if family==2
                x+=.0625v^2*abs(s)
            elseif family==3
                x+=s*(.0625v^2+.025v)+(.03125v+.0625v^2)*abs(s)
            elseif family==4
                x+=.125s*v
                slope=.1875+.0625v
            elseif family==5
                # A simultaneous shift along the trace leaves the
                # tangent plane unchanged when jump is zero.
                y+=.125abs(s)
            elseif family==6
                x=s
                y+=.125abs(s)
            end
            z=.0794s^3+.015625y^2+jump*abs(s)+slope*x
            push!(X,ldexp.(round.(ldexp.(Point(x,y,z),r)),-r))
            (i==-n || j==-n) && continue
            c=length(X)
            a=c-2n-2
            append!(F,isodd(i+j) ? ((a,a+1,c-1),(a+1,c,c-1)) :
                                   ((a,a+1,c),(a,c,c-1)))
        end
        return X,F
    end
    for (n,r,family) in ((8,16,1),(11,16,2),(11,16,3),(11,19,4),
                         (8,16,5),(6,17,6)),
        jump in (0.,.0003,.015)
        X,F=rate_grid(n,r,family,jump)
        target=Set{Tuple{Int,Int}}()
        if jump>0
            for j in 0:2n-1
                a=j*(2n+1)+n+1
                push!(target,(a,a+2n+1))
            end
        end
        for (Y,T) in ((X,F),([Point(p[3],-p[1],p[2]) for p in X],
                             [(a,c,b) for (a,b,c) in reverse(F)]))
            A=MeshAnalysis(Y,T)
            for wave in (.06,2.2)
                s=decide(A,wave)
                inside=findall(!=(:boundary),s.kind)
                @test Set(minmax(s.edges[i]...) for i in inside if s.ray[i])==target
                @test all(i->s.decision[i]===:undecided,inside)
            end
        end
    end
end

@testset "One identifiable change of sampling speed" begin
    # Call the variable direction fit directly. The simpler parallel
    # fit can explain this wall before this solver is reached.
    s,v,_=MC.surface_family(17,17,3)
    w=abs.(s)
    P=hcat(ones(length(s)),v,v.^2,v.^3,s.^2,s.^2 .* v,s.^3)
    B=hcat(P,s,s.*v)
    J=hcat(zero(P),w,w.*v)
    K=hcat(zero(P),s.*v,s.*v.^2)
    full=hcat(B,s.*v.^2,w,w.*v,w.*v.^2)
    for jump in (0.,.0003)
        Y=round.(65536 .* hcat(s+.125w,v,.0794s.^3+.015625v.^2+jump*w))
        C=B\Y
        proj=M->vec(M-B*(B\M))
        S=svdvals(hcat(proj(J*C),proj(K*C)))
        @test S[1]>1 && S[2]<1.e-6*S[1]
        @test MC.speed_trial(Y,full,B,(J,K),a->sum(abs,a)<1)==iszero(jump)
    end
end

@testset "A cubic grid after a change of frame" begin
    # Four equidistant points pass every squared length test at
    # spacing one. No three distinct unit basis vectors can form
    # angles of 60 degrees to one another on a cubic grid.
    tetra=[Point(0.,0.,0.),Point(0.,1.,1.),Point(1.,0.,1.),Point(1.,1.,0.)]./sqrt(2.)
    sides=[(i,j) for i in 1:4 for j in i+1:4]
    m=(;points=tetra,edges=sides)
    @test MC.metric_spacing(m,1.e-6,eps())==1.
    @test isnothing(MC.rotated_storage(m,1.e-6,eps()))

    # No common axis with the input coordinates. Every projected
    # squared distance must match the original integer value.
    rng=Xoshiro(75563)
    for r in (5,11,17), shift in (0., 49.), k in 1:32
        V=[Point(rand(rng,-2^r:2^r,3)) for _ in 1:48]
        E=[(i,j) for i in 1:length(V) for j in i+1:min(length(V),i+3)]
        shuffle!(rng,E)
        h=ldexp(1.,-r)
        Q=Matrix(qr(randn(rng,3,3)).Q)
        X=[Point(Q*(h*p)).+shift for p in V]
        noise=eps(shift+2)
        a=MC.rotated_storage((;points=X,edges=E),1.e-6,noise)
        @test !isnothing(a)
        isnothing(a) && continue
        @test a.step==h
        @test all(E) do (i,j)
            x=a.records[i]-a.records[j]
            y=V[i]-V[j]
            dot(x,x)==dot(y,y)
        end
        X[5]+=Point(h/3,0.,0.)
        @test isnothing(MC.rotated_storage((;points=X,edges=E),1.e-6,noise))
    end
end

@testset "Grid recovery on long patches with a displaced origin" begin
    rng=Xoshiro(610041)
    for options in ((1,2,4,8,16,32),(3,5,9,13,15,33),(6,14,18,22,26,46))
        for sx in options,sy in options, model=1:4, offset in (0.,100.)
            successes=rejections=0
            for trial=1:8
                h=ldexp(1.,-rand(rng,5:11))
                X=Point[]
                edges=NTuple{2,Int}[]
                for j=-5:5,i=-6:6
                    z=if model==1
                        round(.82i^2 + .37j*i + .6j^2)
                    elseif model==2
                        round(.25j^2 - 1.2abs(i)+.7abs(i-2))
                    elseif model==3
                        rand(rng,-10:10)
                    else
                        0.
                    end
                    push!(X,Point(sx*i,sy*j,z))
                    u=length(X)
                    i>-6 && push!(edges,(u-1,u))
                    j>-5 && push!(edges,(u-13,u))
                    i>-6 && j>-5 && push!(edges,(u-14,u))
                end
                Q=Matrix(qr(randn(rng,3,3)).Q)
                M=[Point(Q*(h*p)).+offset for p in X]
                shuffle!(rng,edges)
                T,k=MC.local_frame(M)
                m=(;points=T,edges)
                noise=max(ldexp(eps(maximum(p->maximum(abs,p),M)),k),eps(2.))
                u=ldexp(h,k)
                # A constant height leaves both in-plane steps
                # divisible by their common power of two.
                model==4 && (u*=2^min(trailing_zeros(sx),trailing_zeros(sy)))
                g=MC.rotated_storage(m,1.e-6,noise)
                if !isnothing(g) && g.step==u
                    successes+=all(norm(T[r]-T[s])≈u*norm(g.records[r]-g.records[s]) for (r,s) in edges)
                end
                T[3]+=Point(.135u,-.017u,.021u)
                rejections+=isnothing(MC.rotated_storage(m,1.e-6,noise))
            end
            @test successes==8
            @test rejections==8
        end
    end
end

@testset "Rotating a coarse grid with unequal sampling steps" begin
    # In units of the original grid the along-row and across-row
    # steps can contain different odd factors. Halving a difference
    # can never generate a vector of length one along such an axis.
    function patch(sx,sy,role)
        X=Point[]
        F=NTuple{3,Int}[]
        for j=-6:6,i=-8:8
            z=1.2*(i^2-.99abs(i)) + .82j^2 + .201j*i + .076i^2*j
            role==2 && (z-=2.45abs(i-3))
            role==3 && (z=.58i^2+1.12j^2+.32i*j)
            push!(X,Point(sx*i,sy*j,round(z))/256)
            (i==-8 || j==-6) && continue
            v=length(X)
            append!(F,((v-18,v-17,v),(v-18,v,v-1)))
        end
        return X,F
    end
    rng=Xoshiro(94421)
    for (x,y) in ((32,32),(24,40),(37,47),(48,32),(32,44),(30,30),(33,42)),role=1:3
        X,F=patch(x,y,role)
        R=Matrix(qr(randn(rng,3,3)).Q)
        # The two absolute values above have their knots on columns
        # nine and twelve. The quadratic control has neither knot.
        columns=role==1 ? (9,) : role==2 ? (9,12) : ()
        target=Set((i+17j,i+17j+17) for j in 0:11 for i in columns)
        a=MeshAnalysis(X,F)
        b=MeshAnalysis([Point(R*p).+2. for p in X],F)
        for w in (.06,2.2)
            s,t=decide(a,w),decide(b,w)
            @test s.edges==t.edges
            @test s.ray==t.ray
            @test s.decision==t.decision
            @test s.reason==t.reason
            interior=findall(!=(:boundary),s.kind)
            @test Set(minmax(s.edges[i]...) for i in interior if s.ray[i])==target
            @test all(i->s.kind[i]!=:boundary || s.ray[i],eachindex(s.edges))
            @test all(i->s.decision[i]===:undecided,interior)
        end
    end
end

@testset "Projected corner margins on a skew sheet" begin
    # A long side can have a large three-dimensional cross product
    # and still reverse its projection under a half-step displacement.
    a=Point(16,0,0)
    b=Point(0,.5,16)
    n=Point(0,0,1)
    @test !MC.resolved_corner(a,b,n,1.)
    @test MC.resolved_corner(a,b,n,.01)
    @test !MC.resolved_corner(b,a,n,.01)
    @test !MC.resolved_corner(a,b,zero(n),1.)

    # Every corner on this patch retains its orientation, including
    # those near the low point. The fold runs through column eight.
    u=Point(9,3,-3)
    v=Point(6,12,0)
    X=[(u*i+v*j+Point(0,0,round(.6i^2+.31i*j-.7j^2-2.8abs(i-1))))/64
       for j=-5:5 for i=-6:6]
    F=NTuple{3,Int}[]
    for j=1:10,i=2:13
        k=13j+i
        append!(F,((k-14,k-13,k),(k-14,k,k-1)))
    end
    target=Set((8+j*13,21+j*13) for j=0:9)
    Q=(@SMatrix [1. 2. 2.;2. -2. 1.;2. 1. -2.])/3
    for points in (X,[Q*p .+ 7. for p in X])
        analysis=MeshAnalysis(points,F)
        for λ in (.06,2.2)
            s=decide(analysis,λ)
            interior=findall(!=(:boundary),s.kind)
            @test Set(minmax(s.edges[i]...) for i in interior if s.ray[i])==target
            @test all(i->s.decision[i]===:undecided,interior)
            @test all(i->s.kind[i]!=:boundary || s.ray[i],eachindex(s.edges))
        end
    end
end

@testset "Oblique steps in a rotated cubic grid" begin
    # The two steps in the first six layouts need not be parallel
    # to a coordinate axis. Some lengths admit several orientations.
    function patch(a,b,c,d,role)
        X=Point[]
        F=NTuple{3,Int}[]
        for j=-6:6,i=-8:8
            z=1.2*(i^2-.99abs(i)) + .82j^2 + .201j*i + .076i^2*j
            role==2 && (z-=2.45abs(i-3))
            role==3 && (z=.58i^2+1.12j^2+.32i*j)
            push!(X,Point(a*i+c*j,b*i+d*j,round(z))/256)
            (i==-8 || j==-6) && continue
            v=length(X)
            append!(F,((v-18,v-17,v),(v-18,v,v-1)))
        end
        return X,F
    end
    rng=Xoshiro(318265)
    steps=((31,7,4,33),(32,3,5,32),(37,0,1,29),(33,2,-6,32),
           (24,1,7,40),(51,5,-11,39),(21,0,0,33),(37,3,-3,37))
    for abcd in steps,role=1:3
        X,F=patch(abcd...,role)
        Q=Matrix(qr(randn(rng,3,3)).Q)
        Y=[Point(Q*p).+2. for p in X]
        a,b=MeshAnalysis(X,F),MeshAnalysis(Y,F)
        columns=role==1 ? (9,) : role==2 ? (9,12) : ()
        expected=Set((i+17j,i+17j+17) for j=0:11 for i in columns)
        for λ in (.06,2.2)
            s,t=decide(a,λ),decide(b,λ)
            @test s.edges==t.edges
            @test s.ray==t.ray
            @test s.decision==t.decision
            @test s.reason==t.reason
            inside=findall(!=(:boundary),t.kind)
            @test Set(minmax(t.edges[i]...) for i in inside if t.ray[i])==expected
            @test all(i->t.decision[i]===:undecided,inside)
            @test all(i->t.kind[i]!=:boundary || t.ray[i],eachindex(t.edges))
        end
        # Change the length unit for both the points and the wave.
        # Millimetres can still look binary on a much finer grid.
        for (points,factor) in ((X,1000.),(Y,.001),(Y,1/.0254))
            scaled=MeshAnalysis(factor.*points,F)
            for λ in (.06,2.2)
                s,t=decide(a,λ),decide(scaled,factor*λ)
                @test s.edges==t.edges
                @test s.ray==t.ray
                @test s.decision==t.decision
                @test s.reason==t.reason
                inside=findall(!=(:boundary),t.kind)
                @test Set(minmax(t.edges[i]...) for i in inside if t.ray[i])==expected
            end
        end
    end
end

@testset "Recover a grid when no side follows its axes" begin
    rng=Xoshiro(903165)
    E=Tuple{Int,Int}[]
    for j=0:10,i=1:13
        k=13j+i
        i>1 && push!(E,(k-1,k))
        j>0 && push!(E,(k-13,k))
        i>1 && j>0 && push!(E,(k-14,k))
    end
    # The same step can have nonzero integer components in all
    # three coordinates. Its squared length can exceed the side count.
    for c in (Point(0,0,1),Point(1,0,1),Point(1,1,1),Point(1,0,2),
              Point(2,1,3),Point(-3,2,5),Point(13,7,21),Point(12,-7,15))
        for k in 1:48
            h=ldexp(1.,-rand(rng,6:11))
            scale=norm(c)>10 ? 8 : 1
            a=Point(scale*rand(rng,24:60),rand(rng,-12:12),rand(rng,-3:3))
            b=Point(rand(rng,-12:12),scale*rand(rng,24:60),rand(rng,-3:3))
            W=[a*i+b*j+c*round(.6i^2+.31i*j-.7j^2-2.8abs(i-1)) for j=-5:5 for i=-6:6]
            Q=Matrix(qr(randn(rng,3,3)).Q)
            origin=iseven(k) ? 64. : 0.
            Y=[Point(Q*(h*v)).+origin for v in W]
            X,q=MC.local_frame(Y)
            step=ldexp(h,q)
            noise=max(ldexp(eps(maximum(p->maximum(abs,p),Y)),q),eps(2.))
            shuffle!(rng,E)
            m=(;points=X,edges=E)
            g=MC.rotated_storage(m,1.e-6,noise)
            @test !isnothing(g)
            isnothing(g) && continue
            @test g.step==step
            @test all(E) do (i,j)
                u=g.records[i]-g.records[j]
                v=W[i]-W[j]
                dot(u,u)==dot(v,v)
            end
            X[4]+=step*Point(.03,-.04,.05)
            @test isnothing(MC.rotated_storage(m,1.e-6,noise))
            # Scale by a nonbinary factor, including conversions
            # made after rotation around a remote survey origin.
            unit=(1000.,.001,1/.0254,sqrt(3.),1.e-7,1.e9)[mod1(k,6)]
            H=unit*h
            origin=ldexp(H,(16,24,30,32,33,36)[mod1(k,6)])
            Y=[Point(Q*(H*v)).+origin for v in W]
            X,q=MC.local_frame(Y)
            step=ldexp(H,q)
            noise=max(ldexp(eps(maximum(p->maximum(abs,p),Y)),q),eps(2.))
            index=reshape(1:143,13,11)
            m=(;points=X,edges=E)
            g=MC.scaled_storage(m,index,1.e-6,noise)
            @test !isnothing(g)
            isnothing(g) && continue
            @test abs(g.step-step)<=4noise
            @test all(E) do (i,j)
                u=g.records[i]-g.records[j]
                v=W[i]-W[j]
                dot(u,u)==dot(v,v)
            end
            X[4]+=step*Point(.03,-.04,.05)
            @test isnothing(MC.scaled_storage(m,index,1.e-6,noise))
        end
    end
    # A pair may match even though no trial frame fits all the
    # points. A rejected fit cannot be used to assign coordinates.
    pair=[Point(1,0,0),Point(2,3,4)]
    @test isnothing(MC.oblique_axes(pair,R->nothing))
    @test isnothing(MC.oblique_axes([pair[1],2pair[1]],identity))
    @test isnothing(MC.oblique_axes([pair[1],Point(1,2.0^25,1)],identity))
end

@testset "Scaled storage after a change of survey origin" begin
    # d^3 times the Gram determinant must be a square. The
    # smallest multiplier d must also fit above the noise floor.
    for (n,d) in ((1,1),(4,1),(63,7),(225,1),(150,6),(588,3),(659*11^2,659))
        @test MC.volume_factor(Int128(n),d)==d
        d==1 || @test MC.volume_factor(Int128(n),d-1)==0
    end
    @test MC.volume_factor(Int128(0),10)==0
    @test MC.volume_factor(Int128(-1),10)==0
    E=[(k-r,k) for k=1:121 for r in (1,11,12)
        if (r==11 || mod1(k,11)>1) && (r==1 || k>11)]
    index=reshape(1:121,11,11)
    h=1.25
    P=[h*Point(270i,i+242j,3(max(i,0)+max(j,0))).+2.0^29
       for j=-5:5 for i=-5:5]
    X,k=MC.local_frame(P)
    noise=ldexp(eps(2.0^29),k)
    rng=Xoshiro(129631)
    for order=1:6
        if order<3
            sort!(E;by=e->last(e)-first(e),rev=order==1)
        else
            shuffle!(rng,E)
        end
        g=MC.scaled_storage((;points=X,edges=E),index,1e-6,noise)
        @test !isnothing(g)
        isnothing(g) && continue
        @test g.step≈ldexp(h,k)
        @test all(E) do (i,j)
            norm(X[i]-X[j])≈g.step*norm(g.records[i]-g.records[j])
        end
    end
    @test isnothing(MC.scaled_storage((;points=X,edges=E),index,1e-6,ldexp(h,k)))
    line=[Point(i+2j,0,0) for j=-5:5 for i=-5:5]
    flat=[Point(i,j,0) for j=-5:5 for i=-5:5]
    for points in (line,flat)
        @test isnothing(MC.scaled_storage((;points,edges=E),index,1e-6,eps()))
    end
end

@testset "The same sample intervals need not follow a rotation" begin
    # K=round(i^3/9) differs by ±1/9 at the eight nonmultiples of
    # three. On a fixed row the cubic error in 5K alternates in
    # sign seven times and exceeds half a step. Rotating gives
    # errors 3/9 and 4/9, both inside the rounding box.
    F=NTuple{3,Int}[]
    for j=1:10,i=2:11
        n=i+11j
        append!(F,((n-12,n-11,n),(n-12,n,n-1)))
    end
    _,_,B=MC.surface_family(11,11,3)
    Q=(@SMatrix [3. 0. -4.; 0. 5. 0.; 4. 0. 3.])/5
    rng=Xoshiro(23871)
    for p in (0,1,2),s in (1,0,3)
        X=[Point(5*(round(i^3/9)+p*j^2+s*i*j),31j,25i) for j=-5:5 for i=-5:5]
        Y=[round.(Q*x) for x in X]
        R=Matrix(qr(randn(rng,3,3)).Q)
        Z=[Point(R*x).+2. for x in X]
        @test all(eachindex(Y)) do i
            5Y[i]==round.(5Q)*X[i]
        end
        @test MC.box_status(B,[x[k] for x in X,k=1:3])===:outside
        @test MC.box_status(B,[x[k] for x in Y,k=1:3])===:inside
        a=MeshAnalysis(X,F)
        for (points,factor) in ((Y,1.),(Z,1.),(X,1.001),(Y,1.001))
            b=MeshAnalysis(factor.*points,F)
            for λ in (16.,512.)
                u,v=decide(a,λ),decide(b,factor*λ)
                @test u.edges==v.edges
                @test u.ray==v.ray
                @test u.decision==v.decision
                @test u.reason==v.reason
                @test all(i->v.kind[i]==:boundary || !v.ray[i],eachindex(v.edges))
            end
        end
    end
end
