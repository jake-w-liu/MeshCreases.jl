# The measured heights vanish at (0, +/-1/2). Test the fit with
# independent analytic endpoint slopes and with indistinguishable
# or inadmissible continuations.
@testset "Tangent jumps on curved sheets" begin
    us = collect(Iterators.product((-4.:.5:4.),(-2.5:1.:2.5)))
    x = vec(first.(us))
    y = vec(last.(us))
    r = y.^2 .- .25
    A = hcat(x, x.^2, x.*y, r, x.^3, x.^2 .* y, x.*y.^2, y.*r,
             x.^4, x.^3 .* y, x.^2 .* y.^2, x.*y.^3, r.^2,
             abs.(x),abs.(x).*y,clamp.(2x,-1.,1.).*r)
    base = @. .12x - .033x*y + .009x*y^2 + .021r + .003x*y^3 - .002x^4
    angle(t) = atan(.12-.033t+.009t^2+.003t^3-.043-.007t) -
               atan(.12-.033t+.009t^2+.003t^3+.043+.007t)
    for j in (eachindex(x),reverse(eachindex(x)))
        z = @. base + (.043 + .007y)*abs(x)
        F = MC.patch_fit(A[j,:],z[j])
        @test F.r < 1e-13
        @test F.common > 1e-3
        @test F.mean ≈ (angle(-.5)+angle(.5))/2 atol=1e-13
        @test F.gap ≈ abs(angle(-.5)-angle(.5)) atol=1e-13
        @test isnothing(MC.patch_fit(hcat(A[:,1:15],A[:,1]),z))
        @test isnothing(MC.patch_fit(zeros(size(A)),z))
        @test isnothing(MC.patch_fit(A[1:14,:],z[1:14]))
        @test isnothing(MC.patch_fit(A,fill(NaN,length(z))))
        @test !MC.rounded_patch(A,z,F,.1,0.,Settings())
        # The first denominator has no real zero and its half width
        # is greater than one. The second has poles between samples.
        # The third is too narrow to support a smooth interpretation.
        for (a,b,accept) in ((.3,.4,true),(.15,-.12,false),(.4,1.8,false))
            z = @. base / (1 + a*x + b*x^2)
            @test all(isfinite,z)
            G = MC.patch_fit(A[j,:],z[j])
            @test MC.rounded_patch(A[j,:],z[j],G,.1,0.,Settings()) == accept
        end
    end
    E=Evidence(Point[(0,0,0),(1,0,0),(0,1,0)],[(1,2,3)])
    @test all(e -> isnothing(MC.ridge_frame(E,e,4)),eachindex(E.mesh.edges))
end

# Both discontinuities are known in the parameter domain. Changing
# the triangle diagonals can alter the raw dihedrals along either line.
# The intervening strip has just two cells across it.
function offset_folds(n,m,jitter,round,reverse_cells)
    X=Point[]
    F=NTuple{3,Int}[]
    h=1/n
    for j in -m:m, i in -n:n
        dx = !jitter || i in (-n,0,2,n) ? 0. : .14sin(.51i+1.37j+.13i*j)
        dy = !jitter || abs(j)==m ? 0. : .117cos(1.31i-.57j+.09i*j)
        u,v=(i+dx)/n,(j+dy)/m
        x=u+.093sin(1.7v)+.037u*v
        y=v+.031u^2-.022u
        z=.145sin(1.57u+.53v)*cos(.87v-.2u)+.093*(u^2-.7v^2)+.076u*v
        a=.072*(1+.24sin(1.3v+.4)+.11cos(.91v-.2))
        w=.086*(1+.29sin(1.88v+.2))
        shape=round ? hypot(u,w)-w-.78abs(u-2h) : abs(u)-.85abs(u-2h)
        push!(X,Point(x,y,z+a*shape))
    end
    for j in 0:2m-1,i in 0:2n-1
        a=1+i+j*(2n+1)
        b,c,d=a+1,a+2n+1,a+2n+2
        diag=xor(mod(7i+5j+i*j,11)<5,reverse_cells)
        append!(F,diag ? ((a,b,d),(a,d,c)) : ((a,b,c),(b,d,c)))
    end
    return X,F
end

@testset "A second wall must not erase a nearby fold" begin
    for (n,m,jitter,round) in ((7,5,true,true),(12,9,false,false)), cells in (false,true)
        X,F=offset_folds(n,m,jitter,round,cells)
        A=MeshAnalysis(X,F)
        R=random_rotation(Xoshiro(2203))
        Q=MeshAnalysis([R*p*8 .+ .5 for p in X],F)
        column(i)=mod(i-1,2n+1)-n
        for wavelength in (.11,1.7)
            s=decide(A,wavelength)
            t=decide(Q,8wavelength)
            truefold=BitVector(column(i)==column(j) && (column(i)==2 || (!round && column(i)==0))
                               for (i,j) in s.edges)
            @test count(truefold)==(round ? 2m : 4m)
            @test all(s.ray[truefold])
            @test all(s.ray[s.kind .=== :boundary])
            @test all(s.decision[truefold] .!== :seam)
            @test !any(s.decision[.!truefold .& (s.kind .!== :boundary)] .=== :crease)
            @test s.edges==t.edges
            @test s.ray==t.ray
            @test s.decision==t.decision
            @test s.reason==t.reason
            # On the original diagonals one ambiguous ray can remain
            # on the rounded shoulder. Retain this limit explicitly.
            extras=s.ray .& .!truefold .& (s.kind .!== :boundary)
            @test count(extras)<=(round && !cells ? 1 : 0)
            @test all(s.decision[extras] .=== :undecided)
        end
    end
end

# The two transverse radii change at different rates. At z=1.2
# their derivative jumps are -slope and -0.6slope. At a slant cut
# the cap instead meets a circular cylinder along an ellipse.
function bent_tube(n,twist,slope,cut,reverse_cells)
    X=Point[]
    F=NTuple{3,Int}[]
    m=cut ? 22 : 19
    for j in 0:m, i in 0:n-1
        c,s=cospi(2i/n),sinpi(2i/n)
        if cut
            push!(X,Point(.5c,.5s,(4+.5twist*c)*j/m))
        else
            z=j<=8 ? 1.2j/8 : 1.2+1.8*(j-8)/11
            d=max(z-1.2,0.)
            u=(.8-.04z^2-slope*d)*c
            v=(.5-.025z^2-.6slope*d)*s
            b,a=sincos(z*twist)
            push!(X,Point(.1z+a*u-b*v,-.05z^2+b*u+a*v,z))
        end
    end
    node(i,j)=1+mod(i,n)+n*j
    for j in 0:m-1, i in 0:n-1
        a,b,c,d=node(i,j),node(i+1,j),node(i,j+1),node(i+1,j+1)
        append!(F,xor(iseven(i+j),reverse_cells) ? ((a,b,c),(c,b,d)) : ((a,b,d),(a,d,c)))
    end
    for j in (m,0)
        if cut && j==m
            for r in 1:6, i in 0:n-1
                a,b=node(i,j+r-1),node(i+1,j+r-1)
                c,d=node(i,j+r),node(i+1,j+r)
                x,y,z=X[node(i,j)]
                push!(X,Point(x*(1-r/7),y*(1-r/7),4+(z-4)*(1-r/7)))
                append!(F,iseven(i+r) ? ((a,b,c),(c,b,d)) : ((a,b,d),(a,d,c)))
            end
        end
        k=cut && j==m ? j+6 : j
        push!(X,sum(X[node(i,k)] for i in 0:n-1)/n)
        for i in 0:n-1
            a,b=node(i,k),node(i+1,k)
            push!(F,j==m ? (length(X),a,b) : (length(X),b,a))
        end
    end
    return X,F
end

@testset "A moving ellipse and an oblique cap" begin
    for cut in (false,true), flip in (false,true)
        n=48
        twist=cut ? 5. : .3
        X,F=bent_tube(n,twist,.04,cut,flip)
        A=MeshAnalysis(X,F)
        Q=random_rotation(Xoshiro(288))
        rotated=MeshAnalysis([32Q*p .- 1 for p in X],F)
        g=only(A.groups)
        if !cut
            @test count(>(0),g.sections)==n
            @test count(>(0),only(rotated.groups).sections)==n
            # Differentiate the two given parametric walls directly.
            function velocity(i,above)
                z=1.2
                a,b=cospi(2mod(i-1,n)/n),sinpi(2mod(i-1,n)/n)
                u=(.8-.04z^2)*a
                v=(.5-.025z^2)*b
                du=(-.08z-.04above)*a-twist*v
                dv=(-.05z-.024above)*b+twist*u
                h,k=sincos(z*twist)
                return Point(.1+k*du-h*dv,-.1z+h*du+k*dv,1)
            end
            part=Dict(g.profile.base.parts)
            edges=decide(A,.003).edges
            gaps=Float64[]
            for (i,k) in g.mapping
                a,b=edges[i]
                div(a-1,n)==div(b-1,n)==8 || continue
                normal(side)=cross(X[a]-X[b],velocity(a,side)+velocity(b,side))
                pre,post=normal(false),normal(true)
                angle=atan(norm(cross(pre,post)),dot(pre,post))
                push!(gaps,abs(angle-g.sections[part[k]]))
            end
            @test length(gaps)==n
            @test maximum(gaps)<1e-11
        end
        for w in (.003,6.)
            s=decide(A,w)
            t=decide(rotated,32w)
            ring(i)=div(i-1,n)
            isfold(a,b)=ring(a)==ring(b) && ring(a) in (cut ? (0,22) : (0,8,19)) &&
                         abs(a-b) in (1,n-1)
            mask=BitVector(isfold(a,b) for (a,b) in s.edges)
            @test count(mask)==(cut ? 2n : 3n)
            @test s.ray==mask
            @test all((s.decision .=== :undecided) .| ((s.decision .=== :crease) .== mask))
            @test s.edges==t.edges
            @test s.ray==t.ray
            @test s.decision==t.decision
            @test s.reason==t.reason
        end
    end
end

# A rotating section with unequal, changing principal stretches.
# The sampled centroid is not the center of rotation. Directly
# differentiate each smooth formula on its own side of the hinge.
@testset "A moving section with nonuniform sampling" begin
    s=[0.,.043,.12,.19,.29,.38,.45,.55,.69,.75,.83,.94,1.]
    n=18
    rings=[collect((i-1)*n+1:i*n) for i in eachindex(s)]
    # Choose a rotation which cancels the sum of the apparent
    # angles of the successive stretch maps at the fifth station.
    function stretch(t)
        d=max(t-s[5],0.)
        u=.84-.17t+.11t^2+.092d
        v=.63+.17t-.055t^2+.037d
        g=.04+.07t
        return [u g; g v]
    end
    cancellation=sum(1:length(s)-1) do i
        A=stretch(s[i+1])/stretch(s[i])
        atan(A[1,2]-A[2,1],tr(A))
    end
    @test abs(cancellation)>.01
    for rate in (-.82,3.46,-1e-5,cancellation), k in (0,5,7)
        knot=s[max(1,k)]
        function position(i,t,right)
            a=2pi*i/n
            b=a+.22sin(a)+.05cos(2a)
            x,y=cos(b),sin(b)
            d=right ? t-knot : zero(t)
            u=(.84-.17t+.11t^2+.092d)*x+(.04+.07t)*y
            v=(.63+.17t-.055t^2+.037d)*y+(.04+.07t)*x
            h,c=sincos(rate*t)
            return SVector(.13t-.11t^2+c*u-h*v,.07t+.15t^2+h*u+c*v,3.45t)
        end
        X=[position(i,t,k>0 && t>knot) for t in s for i in 1:n]
        rows=(;rings,z=3.45s,axis=Point(0.,0.,1.))
        E=(;mesh=(;points=X),settings=Settings())
        forward=MC.matched_loft(E,rows,8e-8)
        back=MC.matched_loft(E,(;rings=reverse(rings),axis=-rows.axis,z=-reverse(rows.z)),8e-8)
        @test forward.k==k
        @test back.k==(k==0 ? 0 : length(s)+1-k)
        if k>0
            derivative(side)=reduce(vcat,[imag.(position(i,knot+1e-22im,side))./1e-22 for i in 1:n])
            left,right=derivative(false),derivative(true)
            @test maximum(abs,forward.left-left)<1e-11
            @test maximum(abs,forward.jump-(right-left))<1e-11
            @test maximum(abs,back.left+right)<1e-11
            @test maximum(abs,back.jump-forward.jump)<1e-11
        end
    end
end

@testset "An ordered section must have just one winding" begin
    s=collect(range(0.,1.,length=11))
    n=11
    rings=[collect((j-1)*n+1:j*n) for j in eachindex(s)]
    for m in (1,2), rate in (0.,-.72)
        X=[Point(cos(2pi*m*i/n+rate*t),.7sin(2pi*m*i/n+rate*t),3t)
           for t in s for i in 1:n]
        E=(;mesh=(;points=X),settings=Settings())
        rows=(;rings,z=3s,axis=Point(0.,0.,1.))
        @test isnothing(MC.matched_loft(E,rows,1e-7))==(m>1)
    end
end

@testset "Loft sections remain simple between samples" begin
    check=MeshCreases.simple_loft
    axis=MeshCreases.Vec3(0.,0.,1.)
    s=[0.,.07,.14,.215,.283,.35,.65,.706,.78,.90,1.]
    tol=8e-8
    # Opposite tips meet at the center while all adjacent chords
    # stay distinct and the total signed area remains positive.
    for floor in (-.023,0.,.023)
        C=zeros(3,54)
        for j in 0:17
            x=cospi(j/9)
            C[1,3j+1]=x
            C[1,3j+2]=sinpi(j/9)
            if j in (0,9)
                C[:,3j+1].=x.*[.975+floor,-3.9,3.9]
            end
        end
        @test MeshCreases.separated_chords(s,C,0,tol)
        @test MeshCreases.oriented_loft(s,C,0,axis,tol)
        @test check(s,C,0,axis,tol)==(floor>0)
    end
    # The channel has no central viewing point. Its half-width
    # at the tips reaches d at t=.487 before a hinge at .65.
    channel=[(-2.,-1.),(2.,-1.),(2.,2.),(1.,2.),(.05,1.),
             (1.,0.),(-1.,0.),(-.05,1.),(-1.,2.),(-2.,2.)]
    for d in (-.02,0.,.85tol,1.2tol,.04)
        C=zeros(4,30)
        for (i,p) in enumerate(channel)
            C[1,3i-2:3i-1].=p
        end
        for i in (5,8)
            C[:,3i-2].=sign(channel[i][1]).*[d+3.4*.487^2,-6.8*.487,3.4,.092]
        end
        @test check(s,C,7,axis,tol)==(d>tol)
    end
    # Dense samples on the same straight sides must not exhaust
    # the separation search on a simple static section.
    C=zeros(3,3*5120)
    for j in 0:5119
        i,t=divrem(j,512)
        a,b=channel[i+1],channel[mod1(i+2,10)]
        C[1,3j+1:3j+2].=a .+ (t/512).*(b .- a)
    end
    @test check(s,C,0,axis,tol)
end

@testset "A gap at the limits of the permitted wall turn" begin
    # Three segments per rim leave a straight middle pair free of
    # any allowance for the corners at the ends of each strip.
    F = NTuple{3,Int}[]
    for offset in (0,8), i in 1:3
        a = offset+i
        push!(F,(a,a+1,a+4),(a+1,a+5,a+4))
    end
    strips(z,theta=0.) = [Point(i,y,h) for (y,h) in
        ((0.,0.),(1.,0.),(-.1,z),(-.1-cos(theta),z+sin(theta))) for i in 0:3]
    boundary = Float64(pi)/MC.ALLOWANCE
    for (k,angle) in enumerate((1e-10,pi/3,prevfloat(boundary),boundary,nextfloat(boundary),pi))
        X = [circshift(x,k%3) for x in strips(0.)]
        settings = Settings(steepest_turn=angle)
        @test decide(Evidence(X,F; settings),1.).gaps == 6
        r = analyze_edges(X,F,1.; settings)
        for pair in ((2,3),(10,11))
            i = only(findall(==(pair),r.edges))
            @test r.decision[i] == :undecided && r.reason[i] == :joint && !r.ray[i]
        end
    end
    # Equal cosines in floating point still describe distinct angles.
    for (limit,count) in ((1e-10,0),(1e-9,6))
        settings = Settings(steepest_turn=limit)
        @test decide(Evidence(strips(0.,3e-10),F; settings),1.).gaps == count
    end
    # A small projection on each facet does not bound the true gap.
    for scale in (1e-2,1.,10.), z in (.25,1.1,2.8)
        X = [scale*x for x in strips(z)]
        settings = Settings(steepest_turn=boundary)
        @test decide(Evidence(X,F; settings),scale).gaps == (z < 1 ? 6 : 0)
    end
end

# A translation of an elliptical section leaves all section widths
# unchanged. At q=-1/32 the two measured secants of the center agree
# exactly, even though its generating derivative changes.
function sampled_rings(f,n,s,mode)
    X=Point[f(i,t) for t in s for i in 0:n-1]
    F=NTuple{3,Int}[]
    id(i,j)=mod(i,n)+1+n*(j-1)
    for j in 1:length(s)-1,i in 0:n-1
        a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
        right=mode==1 || (mode==2 && iseven(i+j)) || (mode==3 && iseven(j))
        append!(F,right ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
    end
    for j in (1,length(s))
        push!(X,f(-1,s[j]))
        for i in 0:n-1
            a,b=id(i,j),id(i+1,j)
            push!(F,j==1 ? (length(X),b,a) : (length(X),a,b))
        end
    end
    return X,F
end

@testset "A change of slope with coplanar samples" begin
    n=24
    for q in (0.,-1/32,-31/1024,-33/1024)
        X,F=sampled_rings(n,0:1/16:1,2) do i,t
            center=Point(.25*(t-.5)^2+q*max(t-.5,0.),0.,3t)
            i<0 && return center
            dyadic(x)=round(x*2.0^43)/2.0^43
            center+Point(dyadic(.75cospi(2i/n)),dyadic(.5sinpi(2i/n)),0.)
        end
        a=MeshAnalysis(X,F)
        g=only(a.groups)
        part=Dict(g.profile.base.parts)
        index=Dict(i=>part[k] for (i,k) in g.mapping)
        for w in (.13,2.1)
            r=decide(a,w)
            mid=findall(((i,j),)->cld(i,n)==cld(j,n)==9,r.edges)
            @test length(mid)==n
            @test all(i->r.ray[i]==(q!=0.),mid)
            @test count(r.ray)==(q==0. ? 2n : 3n)
            if q==-1/32
                @test all(i->r.kind[i]===:seam && iszero(r.turn[i]),mid)
                @test all(i->r.decision[i]===:undecided,mid)
            end
            errors=map(mid) do k
                i,j=r.edges[k]
                d=X[i]-X[j]
                abs(g.sections[index[k]]-atan(abs(q*d[2])/(3norm(d))))
            end
            @test maximum(errors)<1e-12
        end
    end
end

@testset "Fast rotation carries vertices past the closest samples" begin
    n=18
    s=[0.,.041,.115,.186,.291,.377,.453,.551,.686,.750,.835,.928,1.]
    for omega in (3.46,-3.46), delta in (.092,0.), mode in 0:3
        X,F=sampled_rings(n,s,mode) do i,t
            center=Point(.037+.13t-.11t^2,.031+.07t+.15t^2,3.45t)
            i<0 && return center
            phi=2pi*i/n
            theta=phi+.23sin(phi)+.05cos(2phi)+omega*t
            radius=.84-.17t+.11t^2+delta*max(0.,t-s[7])
            x,y=radius*cos(theta),radius*sin(theta)
            center+Point(x+.12y,-.17x+.64y,0.)
        end
        a=MeshAnalysis(X,F)
        g=only(a.groups)
        E=g.profile.base
        tol=max(4E.resolution,sqrt(eps())*E.size)
        rows=MC.loft_rows(E,MC.SurfaceModels.plates(E),tol)
        tracks=map(row->mod1.(g.original[row],n),rows.rings)
        @test all(==(first(tracks)),tracks)
        @test MC.matched_loft(E,rows,tol).k == (delta==0 ? 0 : 7)
        for w in (.13,2.1)
            r=decide(a,w)
            ids=delta==0 ? (1,13) : (1,7,13)
            target=BitVector(cld(i,n)==cld(j,n) && cld(i,n) in ids for (i,j) in r.edges)
            @test count(target)==n*length(ids)
            @test r.ray==target
            @test all(i->r.decision[i]===:undecided || (r.decision[i]===:crease)==target[i],eachindex(target))
        end
    end
end

@testset "Loft registration preserves competing tracks" begin
    solver=MeshCreases.loft_shifts
    point=MeshCreases.Vec3
    # Unit steps around a square. The first ring divides each step
    # at t. Only the first of the five bands has a free choice.
    q=vcat([(x,-2) for x in -2:1],[(2,y) for y in -2:1],
           [(-x,2) for x in -2:1],[(-2,-y) for y in -2:1])
    n=length(q)
    rings=[collect(1+j*n:(j+1)*n) for j in 0:5]
    z=Float64.(0:5)
    tol=2.0^-16
    choices=[[0,1],[0],[0],[0],[0]]
    for d in (-24,-12,-4,0,4,12,24)
        t=.5+d*tol
        X=[point(q[i]...,level) for level in z for i in 1:n]
        for i in 1:n
            a,b=q[i],q[mod1(i+1,n)]
            X[i]=point((1-t)*a[1]+t*b[1],(1-t)*a[2]+t*b[2],0.)
        end
        # The two norms are 2t and 2(1-t). Their gap is 4|d|tol.
        # Both paths end in the same state. The height-aware margin is between 64tol and 65tol.
        want=abs(d)<16 ? nothing : [Int(d>0),0,0,0,0]
        @test solver(X,rings,z,choices,tol)==want
        @test solver(X,rings,z,reverse.(choices),tol)==want
        back=[mod.(-q0,n) for q0 in reverse(choices)]
        invwant=isnothing(want) ? nothing : mod.(-reverse(want),n)
        @test solver(X,reverse(rings),-reverse(z),back,tol)==invwant
    end
    # Different start indices at each station produce nonzero shifts.
    # Check them against a direct enumeration of complete tracks.
    offsets=[5,7,2,1,8,3]
    rows=[circshift(rings[j],-offsets[j]) for j in 1:6]
    z=[0.,.05,.22,.34,.79,1.]
    X=[point((1+.06h)*p[1]+.1h^2,(1-.03h)*p[2],h) for h in z for p in q]
    opts=[mod.([a,a+1],n) for a in -diff(offsets)]
    function loss(shifts)
        idx=[0;cumsum(collect(shifts))]
        at(i,j)=X[rows[j][mod1(i+idx[j],n)]]
        total=0.
        for i in 1:n,j in 2:5
            a,b=z[j]-z[j-1],z[j+1]-z[j]
            e=(b*at(i,j-1)+a*at(i,j+1))/(a+b)-at(i,j)
            total+=sum(abs2,e)
        end
        return total
    end
    want=collect(argmin(loss,Iterators.product(opts...)))
    @test want==mod.(-diff(offsets),n)
    @test solver(X,rows,z,opts,tol)==want
end

@testset "Loft registration with uncertain station heights" begin
    tol=1.e-7
    n=12
    rows=[collect((j-1)*n+1:j*n) for j in 1:5]
    opts=[[0,1],[0],[0],[0]]
    phase=[pi/n,asin(sin(.35)/2),.35,.35,.35]
    for dz in (-tol/2,0.,tol/2)
        z=[0.,.001+dz,.002,.4,.8]
        X=[MeshCreases.Vec3(cos(2pi*i/n+phase[j]),sin(2pi*i/n+phase[j]),z[j])
           for j in 1:5 for i in 0:n-1]
        @test isnothing(MeshCreases.loft_shifts(X,rows,z,opts,tol))
    end
end

@testset "Whole profiles on cropped sheets" begin
    # The continuous background is differentiable everywhere.
    # The two transverse derivatives at the marked column differ
    # by 2d. A smooth shoulder may reinforce or mask this change.
    for (n,m,k,d,w,c,jitter) in ((5,5,3,0.,1.,0.,0.),(5,5,3,-.00765,1.,0.,0.),
        (5,5,2,.00765,1.,0.,0.),(5,5,-4,.015,1.,-.13,0.),(4,9,-2,.015,1.,0.,0.),
        (5,5,0,.02,1.,0.,0.),(5,5,2,.015,1.,.25,0.),(8,6,-3,-.00765,1.,0.,.18))
        R=Xoshiro(10528)
        X=Point[]
        F=NTuple{3,Int}[]
        for j in -m:m,i in -n:n
            dx=abs(i)==n || i==0 ? 0. : 2jitter*(rand(R)-.5)
            dy=abs(j)==m ? 0. : 2jitter*(rand(R)-.5)
            x=i==k ? k/n : (i+dx)/n
            y=(j+dy)/m
            z=.17*(x^2+.19*x*y-.23*y^2+.21*x^3)-.055*w/n*exp(-.5*((x-c)*n/w)^2)
            push!(X,Point(x,y,z+d*abs(x-k/n)))
        end
        for j in 1:2m,i in 1:2n
            a=i+(j-1)*(2n+1)
            b,h,l=a+1,a+2n+1,a+2n+2
            append!(F,rand(R,Bool) ? ((a,b,h),(h,b,l)) : ((a,b,l),(a,l,h)))
        end
        Q=random_rotation(R)
        A=MeshAnalysis(X,F)
        B=MeshAnalysis([Q*p*8 .+ 2 for p in X],F)
        E=only(A.groups).profile.base
        @test !isnothing(MC.height_lattice(E))
        column(i)=mod(i-1,2n+1)-n
        for wave in (.1,1.5,3.5)
            s=decide(A,wave)
            t=decide(B,8wave)
            crease=BitVector(d!=0 && column(i)==column(j)==k for (i,j) in s.edges)
            target=crease .| (s.kind .=== :boundary)
            @test count(crease)==(d==0 ? 0 : 2m)
            @test s.ray==target
            @test !any(s.decision[crease] .=== :seam)
            @test !any(s.decision[.!target] .=== :crease)
            @test s.edges==t.edges
            @test s.ray==t.ray
            @test s.decision==t.decision
            @test s.reason==t.reason
        end
        # A missing cell breaks the topology even if every height
        # still samples the same function.
        cell=n+(m-1)*2n
        hole=deleteat!(copy(F),2cell-1:2cell)
        A=MeshAnalysis(X,hole)
        @test isnothing(MC.height_lattice(only(A.groups).profile.base))
    end
end

@testset "Competing smooth bends" begin
    for kind in 1:6
        u=collect(-2.:.25:2.)
        values=MC.radial_bend.(u,kind)
        val,derivative=first.(values),last.(values)
        h=1e-5
        diff=first.(MC.radial_bend.(u .- h,kind))-first.(MC.radial_bend.(u .+ h,kind))
        @test diff/(2h) ≈ derivative atol=2e-9
        @test all(val .>= 0)
    end
    # On a narrow off-center bump, the least residual over an
    # integer grid can start the iteration in the wrong basin.
    x=collect(-1.:.2:1.)
    z=@. .17*(x^2+.21*x^3)-.0088/(1+((x-.17)/.16)^4)
    for d in (-.015,0.,.015)
        y=z+d*abs.(x .- .4)
        @test MC.lattice_hinge(y,6e-7,20.)==(iszero(d) ? 0 : 8)
        @test MC.lattice_hinge(reverse(y),6e-7,20.)==(iszero(d) ? 0 : 4)
    end
    @test MC.lattice_hinge(zeros(43),6e-7,20.)==0
    @test isnothing(MC.lattice_hinge(zeros(8),6e-7,20.))
    @test isnothing(MC.lattice_hinge(.03abs.(x .- .4)-.02abs.(x .+ .4),6e-7,20.))
end

@testset "A rectangular index set can hide a fold in projection" begin
    for shift in (.2,.25,.28)
        X=Point[]
        F=NTuple{3,Int}[]
        for j in 0:10, i in 0:12
            s=(i,j)==(5,4) ? shift : (i,j) in ((6,4),(5,5)) ? -shift : 0.
            x,y=(i+s)/6-1,(j+s)/5-1
            push!(X,Point(x,y,.19x^2+.11y^2+.031x*y))
        end
        for j in 0:9,i in 0:11
            a=1+i+13j
            push!(F,(a,a+1,a+13),(a+1,a+14,a+13))
        end
        areas=[30cross(X[b]-X[a],X[c]-X[a])[3] for (a,b,c) in F]
        @test minimum(areas) ≈ 1-4shift atol=1e-14
        issues=mesh_issues(X,F)
        @test isempty(issues.degenerate_faces)
        @test isempty(issues.intersections)
        A=MeshAnalysis(X,F)
        g=only(A.groups)
        @test isnothing(MC.height_lattice(g.profile.base))==(shift>=.25)
        if shift>=.25
            @test all(x->abs(x)!=3,g.exterior)
            s=decide(A,.17)
            @test count(>(pi/2),s.turn)==3
            @test all(s.ray[s.turn .> pi/2])
        end
    end
end

@testset "Do not dilute the error at a single sharp column" begin
    for m in (33,257,1025)
        t=collect(range(-1.,1.,length=m))
        z=.12 .*t.^2 .+ .23 .*max.(t.-.25,0.)
        k=(m-1)*5÷8+1
        @test MC.lattice_hinge(z,8e-7,20.)==k
        @test MC.lattice_hinge(reverse(z),8e-7,20.)==m+1-k
    end
    # Both derivatives agree at the extremum. A sharp change of
    # slope can match the tails but fails near the center.
    x=collect(-1.:.125:1.)
    z=@. .14x^2+.033x^3+.19*(x+.375)*atan((x+.375)/.043)
    @test MC.lattice_hinge(z,6e-7,20.)==0
    @test MC.lattice_hinge(reverse(z),6e-7,20.)==0
end
