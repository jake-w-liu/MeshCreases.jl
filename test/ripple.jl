@testset "Folds on a rippled wall" begin
    tol=2.61675e-6
    st=Settings()
    for n in (10,11,12)
        t=collect(range(0.,1.,length=n))
        s=t+.017sinpi.(2t)+.022t.*(1 .-t)
        x=s.-.5

        # A local peak near the cap can come from the shoulder of
        # a smooth profile centered much farther along the wall.
        for (j,k) in ((1,3),(2,1),(3,7))
            w=maximum(diff(s))*(.82+.044*((k+j)%7))
            z=.043sin(7k+2j)
            f=4.3+.55sin(.83k)
            phi(v)=j==1 ? w*log(cosh(v/w)) : j==2 ? (v^4+w^4)^.25 : hypot(v,w)
            r=1.09 .+.069x+.015x.^2-.067sin.(f*x)-.28cos.(f*x)-(.60+.1cos(.21k))*phi.(x.-z)
            @test isempty(MC.radial_peaks(s,r,tol,st))
            @test isempty(MC.radial_peaks(1 .-reverse(s),reverse(r),tol,st))
            @test isnothing(MC.ripple_bend(s,r,tol,st))
        end

        # One physical fold. A cubic and a short ripple can produce
        # additional peaks or put the best polynomial jump one ring away.
        for (j,k) in ((2,1),(1,3),(3,8),(2,12))
            i=mod1(k+3j,n-2)+1
            base=1.09 .+.069x+.075x.^2+.13x.^3+.003sin.((13.3+.35j)*x .+.49k)
            r=base+(-1)^k*(.32+.04j)*abs.(x.-x[i])
            @test isnothing(MC.ripple_bend(s,base,tol,st))
            @test MC.ripple_bend(s,r,tol,st)==[i]
            @test MC.ripple_bend(1 .-reverse(s),reverse(r),tol,st)==[n+1-i]
            @test MC.ripple_bend(s,4r,4tol,st)==[i]
        end
    end
    # The same ten radii admit a smooth shoulder at frequency
    # 7.8 and a cubic with a slope jump at frequency 16.
    t=collect(range(0.,1.,length=10))
    s=t+.017sinpi.(2t)+.022t.*(1 .-t)
    x=s.-.5
    w=.15526417497744388
    z=.05777253899592852
    r=@. 1+.07x+.4*((w^4+(x-z)^4)^.25-1.4596977511473441x^2+
        .020533074321932316sin(7.8x)+.042289526705425774cos(7.8x))
    A=hcat(ones(10),x,x.^2,x.^3,abs.(x.-x[6])/2,sin.(16x),cos.(16x))
    c=A\r
    @test maximum(abs,A*c-r)<1.e-13
    @test abs(c[5])>.15
    @test MC.ripple_bend(s,r,tol,st)==Int[]
    @test MC.ripple_bend(1 .-reverse(s),reverse(r),tol,st)==Int[]

    for n in (9,13)
        s=collect(range(0.,1.,length=n))
        r=@. 1+.04s+.003sin(14s)+.36abs(s-s[3])
        @test isnothing(MC.ripple_bend(s,r,tol,st))
    end
    # One gap too wide for any frequency above one cycle.
    s=[0.,.05,.13,.21,.61,.68,.71,.84,.92,1.]
    @test isnothing(MC.ripple_bend(s,1 .+ abs.(s.-.21),tol,st))
end
