@testset "A shoulder on closed elliptic sections" begin
    function pod(n,r,k,d; swap=false,offset=0.,rounded=false,rotate=false,mixed=false)
        rng = Xoshiro(813)
        U = random_rotation(rng)
        P = Point[]
        F = NTuple{3,Int}[]
        h = -cospi(k/(r+1))
        function sample(z,u)
            jump = d * (rounded ? max(z-h,0.)^2 : max(z-h,0.))
            a = (z==h ? offset : 0.) + .87 + .1z - .14z^2 + jump
            b = .64 + .05z^2 + (mixed ? -.71 : .61)*jump
            c = .15z - .025z^2 + .04jump
            s,t = sincos(u)
            q = sqrt(1-z*z)
            p = Point(.14z^2 + q*(a*t + c*s), .1z + q*(b*s + c*t), 1.28z)
            return rotate ? U*p .+ 128. : p
        end
        for i in 1:r, j in 0:n-1
            z = -cospi(i/(r+1))
            u = 2pi*j/n + .13sinpi(2j/n) - .05z
            push!(P,sample(z,u))
        end
        push!(P,sample(-1.,0.),sample(1.,0.))
        at(i,j) = n*(i-1)+mod(j,n)+1
        for i in 1:r-1, j in 0:n-1
            a,b,c,f = at(i,j),at(i,j+1),at(i+1,j+1),at(i+1,j)
            append!(F,rand(rng,Bool) ? ((a,b,c),(a,c,f)) : ((a,b,f),(b,c,f)))
        end
        for j in 0:n-1
            push!(F,(n*r+1,at(1,j+1),at(1,j)), (n*r+2,at(r,j),at(r,j+1)))
        end
        if swap
            P[end],P[end-1] = P[end-1],P[end]
        end
        shuffle!(rng,F)
        return MeshAnalysis(P,F)
    end

    for n in (13,23), r in (7,12), rotate in (false,true),
        (d,rounded,mixed) in ((0.,false,false),(.23,true,false),
                              (.003,false,false),(.23,false,false),(.17,false,true))
        k = cld(r,2)
        a = pod(n,r,k,d;rounded,rotate,mixed)
        g = only(a.groups)
        @test !isnothing(g.dome)
        fold = d!=0. && !rounded
        for w in (.025,6.,240.)
            s = decide(a,w)
            shoulder = BitVector(cld(i,n)==cld(j,n)==k for (i,j) in s.edges)
            @test count(shoulder)==n
            @test s.ray == (shoulder .& fold)
            @test all(i -> !s.ray[i] || s.decision[i]!=:seam,eachindex(s.ray))
            @test all(i -> s.ray[i] || s.decision[i]!=:crease,eachindex(s.ray))
            if r==12 && d==.23 && !rounded && w==.025
                @test all(==(:crease),s.decision[shoulder])
            elseif r==7 || w==240. || mixed
                @test !any(==(:crease),s.decision)
            end
        end
    end

    # Swapped pole incidences cut through the shell.
    crossed = pod(19,13,7,0.;swap=true)
    @test isnothing(only(crossed.groups).dome)

    # Moving one entire ring produces the very same samples as
    # a narrow rib with a linear ramp on each side. No physical
    # label can settle the choice without additional information.
    displaced = pod(19,13,7,0.;offset=.15)
    q = decide(displaced,.3)
    @test all(==(:undecided),q.decision)

    # Exact unit sphere cross sections. Add a radial slope jump d
    # with zero incoming slope at s=1/2. The outer turn is atan(d/H).
    s = collect(range(0.,1.,length=13))
    t = s[2:end-1]
    q = 2sqrt.(t.*(1 .- t))
    Z = zeros(length(s),3)
    for d in (-.41,0.,.37)
        r = q .* (1 .+ d .* max.(0.,t .- .5))
        R = hcat(r,zeros(length(t)),r)
        bound = MC.dome_angle(s,Z,R,6,2.,1e-10)
        @test bound <= atan(abs(d)/2)
        @test (bound>0)==!iszero(d)
        R[6,1] += .11
        @test iszero(MC.dome_angle(s,Z,R,6,2.,1e-10))
        @test MC.isolated_section(s,Z,R,q,1e-8,1e-10)==iszero(d)
    end
    # Requiring a positive lower bound at both tips excludes a pinch
    # between samples. Check a quadratic with two interior roots.
    @test MC.dome_regular([1. 0. 1.; 0 0 0; 0 0 0],nothing,1.e-6)
    @test !MC.dome_regular([.24 0. 1.; -1 0 0; 1 0 0],nothing,1.e-6)
end
