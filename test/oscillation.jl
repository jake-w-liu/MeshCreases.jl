@testset "Short oscillating sections" begin
    fit(s,r,tol=1.e-6)=MC.oscillating_bend(s,r,tol,Settings())
    for n in 9:12
        u=collect(range(0.,1.,length=n))
        s=u+.025sinpi.(2u)
        y=.74 .- .18s+.23s.^2+.21sin.(4.4s)
        @test isnothing(fit(s,y))
        for at in ([2],[n-2],[3,6],[3,5,7],[cld(n,2)])
            r=copy(y)
            for (j,k) in enumerate(at)
                r+=(-1)^j*.083max.(0.,s.-s[k])
            end
            # Nine measurements leave no spare observation after
            # removing a pair. Even exact kinks need another sample.
            expected=n==9 ? nothing : at
            @test fit(s,r)==expected
            back=fit(1 .- reverse(s),reverse(r))
            @test (isnothing(back) ? nothing : reverse(n+1 .- back))==expected
            @test fit(s,8r,8.e-6)==expected
        end
    end

    # Smooth shoulders on a quadratic and an asymmetric oscillation
    # can imitate several slope changes to the accuracy of the fit.
    u=collect(0:8)./8
    for shift in (0.,.018)
        s=u+shift*sinpi.(2u)
        x=s.-.5
        base=.83 .+ .26x.^2
        for r in (base+.19exp.(-15x.^2),base+.19exp.(-50x.^2),
                  base+.17cos.(4.7x)+.085hypot.(x,.02)),
                f in (0.,4.99533,6.25),tol in (5.e-8,4.e-5)
            @test isnothing(fit(s,r+.08sin.(f*x),tol))
        end
    end

    # This smooth radius matches a kink at the third of nine
    # stations to roundoff. Resample the same wall on denser rings.
    for n in 9:12
        weights=[1+.22sin(1.71j+.28)+.116cos(2.47j-.04) for j in 1:n-1]
        s=cumsum(vcat(0.,weights))
        s./=last(s)
        x=s.-.5
        w=.15846963728372832
        r=@. .848+.074x+.124x^2-.07761957151161197sin(6.1x)-
            .1354412986399109cos(6.1x)+.35895282385995736*w*log(cosh((x+.15409609439951655)/w))
        if n==9
            A=hcat(ones(n),x,x.^2,sin.(4.8x),cos.(4.8x),abs.(x.-x[3])./2)
            c=A\r
            @test norm(A*c-r)<1.e-13
            @test last(c)≈-.062246427658922576
        end
        @test isnothing(fit(s,r,6.e-8))
    end

    # Check both partial derivatives in physical coordinates.
    for i in 1:3, w in (.1,.3), x in (-.41,-.08,0.,.11,.32)
        height(c,b)=first(MC.soft_corner((x-c)/b,b,i))
        _,dc,dw=MC.soft_corner(x/w,w,i)
        h=1.e-6
        @test isapprox(dc,(height(h,w)-height(-h,w))/(2h);atol=2.e-9)
        @test isapprox(dw,(height(0.,w+h)-height(0.,w-h))/(2h);atol=2.e-9)
    end

    # With ten rings the fitted sharp and rounded profiles can
    # have different oscillation frequencies and identical radii.
    weights=[1+.22sin(1.71j+.28)+.116cos(2.47j-.04) for j in 1:9]
    s=cumsum(vcat(0.,weights))
    s./=last(s)
    x=s.-.5
    for (k,z,w,a,b,shape) in (([3,8],-.38258790645672225,.23423306937932672,
                                  .005351250665833011,-.0013883237015766506,1),
                                 ([5],-.057919802154066585,.1544581158570633,
                                  -.004916524903511437,.00832399411947536,2))
        rounding(u)=shape==1 ? w*log(cosh((u-z)/w)) : (w^4+(u-z)^4)^.25
        y=@. .848+.074x+.124x^2+a*sin(8.8x)+b*cos(8.8x)+.4rounding(x)
        hinge=sum(abs.(x.-x[j])/2 for j in k)
        A=hcat(ones(10),x,x.^2,sin.(5.8x),cos.(5.8x),hinge)
        c=A\y
        @test norm(A*c-y)<1.e-13
        @test abs(last(c))>.002
        @test MC.smooth_oscillation(x,y,k,1.e-7)
        @test MC.smooth_oscillation(-reverse(x),reverse(y),reverse(11 .- k),1.e-7)
        @test fit(s,y)==Int[]
        @test fit(1 .- reverse(s),reverse(y))==Int[]
    end

    # A drifting ellipse with three changes of radial speed. The
    # tangents at stations 5 and 8 differ even where the adjacent
    # triangles make a locally plausible seam. Exercise both diagonals
    # and subdivisions at the mean, without giving the method the rings.
    function oscillating_ellipse(K,jumps,strength)
        n=12+K
        u=collect(range(0.,1.,length=K))
        t=u+.017sinpi.(2u)+.022u.*(1 .-u)
        p=Point[]
        idx(i,k)=mod1(i,n)+(k-1)*n
        omega=.05K
        radius(s)=.835+.16s-.19s^2+.177cos((3.83+.25*(K-9))*s+.69)+
            sum((a*strength*max(0.,s-t[k]) for (k,a) in jumps);init=0.)
        center(s)=Point(.18s+.046s^2,.12s-.17s^2,1.9s)
        for s in t, i in 1:n
            a=2pi*i/n+.058cospi(6i/n)
            x=cos(a)
            y=.81sin(a)
            c,h=cos(omega*s),sin(omega*s)
            push!(p,center(s)+radius(s)*Point(c*x-h*y,h*x+c*y,0.))
        end
        F=NTuple{3,Int}[]
        for k in 1:K-1,i in 1:n
            a,b,c,d=idx(i,k),idx(i+1,k),idx(i+1,k+1),idx(i,k+1)
            if (i+2k)%4==0
                push!(p,(p[a]+p[b]+p[c]+p[d])/4)
                h=length(p)
                append!(F,((a,b,h),(b,c,h),(c,d,h),(d,a,h)))
            else
                append!(F,iseven(i+k) ? ((a,b,c),(c,d,a)) : ((a,b,d),(b,c,d)))
            end
        end
        for k in (1,K)
            push!(p,center(t[k]))
            for i in 1:n
                a,b=idx(i,k),idx(i+1,k)
                push!(F,k==1 ? (length(p),b,a) : (length(p),a,b))
            end
        end
        return p,F,n
    end

    # At weaker jumps a local estimate of a seam used to prevent
    # the fitted ring from retracting the mark on one side.
    for (K,jumps,strength) in ((10,(),0.),(12,(),0.),
                               (10,((3,-1),(5,1),(8,1)),.105),
                               (10,((2,1),(5,1),(7,-1)),.062),
                               (11,((3,-1),(5,1),(8,1)),.105),
                               (12,((3,-1),(5,1),(8,1)),.119))
        p,F,n=oscillating_ellipse(K,jumps,strength)
        R=random_rotation(Xoshiro(62727))
        analysis=MeshAnalysis(p,F)
        moved=MeshAnalysis([4R*q .+ .713 for q in p],reverse(F))
        for wave in (.073,.6,.9,1.04)
            z=decide(analysis,wave)
            b=decide(moved,4wave)
            choices(v)=Dict(minmax(e...)=>(v.ray[i],v.decision[i],v.reason[i]) for (i,e) in enumerate(v.edges))
            @test choices(z)==choices(b)
            rings=(1,K,first.(jumps)...)
            target=BitVector(cld(i,n)==cld(j,n) && cld(i,n) in rings for (i,j) in z.edges)
            @test count(target)==n*length(rings)
            @test z.ray==target
            @test all(i->z.decision[i]===:undecided || (z.decision[i]===:crease)==target[i],eachindex(target))
        end
    end
end
