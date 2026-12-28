using Test
@testset "Conditional jumps on a short radial sweep" begin
    # These hypotheses are supplied from the generating model.
    # A smooth rounded trajectory through the same samples is outside it.
    t=collect(0:8)./8
    z=t+.025sinpi.(2t)
    y=.74 .- .18z+.23z.^2+.21sin.(4.4z)
    for (j,k) in enumerate((3,5,7))
        y+=(-1)^j*.083max.(0.,z.-z[k])
    end
    a=bounded_profile(z,y;radial_error=8.e-5,jumps=:equal)
    @test a.status===:compatible && a.required==[3,5,7]
    @test a.witness.minimum_radius>0 && a.witness.residual<=8.e-5
    b=bounded_profile(z,y;radial_error=8.e-5,jumps=:free)
    @test b.status===:compatible && b.required==[5]

    s=[0,87,248,372,518,631,788,861,1000]./1000
    r=@. .811-.15s+.19s*s+.168cos(4.67s-.39)
    for (k,h) in ((3,84),(5,-57),(7,116))
        r+=(h/1000)*max.(0.,s.-s[k])
    end
    c=bounded_profile(s,r;radial_error=1.e-6,jumps=:equal)
    @test c.status===:incompatible && isempty(c.required) && isnothing(c.witness)
    d=bounded_profile(s,r;radial_error=1.e-6,jumps=:free)
    @test d.status===:compatible && isempty(d.required)

    x=collect(0:8).//8
    q=[4//5-u//2+u*u//3+max(0//1,u-x[3])//7 for u in x]
    @test bounded_profile(x,q;radial_error=0,jumps=:equal).required==[3]
    # All samples positive, but this interpolating polynomial goes below
    # zero inside a gap. Necessity alone must not give a positive answer.
    h=bounded_profile(x,(x.-7//16).^2 .- 3//1000;radial_error=0,jumps=:equal)
    @test h.status===:unresolved && isempty(h.required) && isnothing(h.witness)
    @test_throws ArgumentError bounded_profile(x,q;radial_error=-1,jumps=:free)
    @test_throws ArgumentError bounded_profile(x,q;radial_error=0,jumps=:unknown)
    @test_throws ArgumentError bounded_profile(zeros(9),q;radial_error=0,jumps=:equal)
end

@testset "Independently known upper limit on the number of corners" begin
    # Three-jump designs avoid both true positions in this nine-ring
    # example. If a drawing restricts the count to two, the two positions
    # are necessary even with completely independent jump heights.
    heights=[j*64+((13j+j^2)%33) for j in 0:8]
    r=setprecision(BigFloat,256) do
        x=BigFloat.(heights)./heights[end]
        f=prevfloat(sqrt(40.))
        [Float64(BigFloat(.97)+t*(.012-.03t)+.104cos(f*(t-.5)+.3)+
                 BigFloat(.083)*(-max(0,t-x[3])+max(0,t-x[8]))) for t in x]
    end
    check(k)=bounded_profile(heights,r;radial_error=1e-7,jumps=:free,max_jumps=k)
    a=check(3)
    @test a.status===:compatible && isempty(a.required)
    b=check(2)
    @test b.status===:compatible && b.required==[3,8]
    @test b.witness.at==[3,8] && b.witness.residual<=1e-7
    for k in (0,1)
        c=check(k)
        @test c.status===:incompatible && isempty(c.required) && isnothing(c.witness)
    end
    for k in (-1,4,true,false,1.0,missing,nothing)
        @test_throws ArgumentError check(k)
    end
    @test bounded_profile(heights,fill(1,9);radial_error=0,jumps=:free,max_jumps=0).status===:compatible
end

@testset "Near-limit radial fits" begin
    z=[0,13,19,31,43,51,65,72,88,97]
    s=Rational{BigInt}.(z)./97
    e=big(1)//2^34
    # Use f^2 to evaluate 11/200 cos(f*x) + 19/100 sin(f*x)/f
    # independently at low frequency and at the upper band edge.
    # Since f^2*x^2 <= 10, terms after i=22 contribute < 1e-34.
    function sample(t,f2)
        x=t-1//2
        wave=sum((-f2*x*x)^i*(11//200/factorial(big(2i))+
                 x*(19//100)/factorial(big(2i+1))) for i in 0:22)
        7//8+t/8+t*t/16+floor(BigInt,wave*big(10)^20)//big(10)^20
    end
    for f2 in (1//4096,40//1)
        base=[sample(t,f2)+(-1)^i*(e-1//10^18) for (i,t) in enumerate(s)]
        for (k,at) in zip(0:3,(Int[],[2],[2,9],[2,5,9]))
            mode=iseven(k) ? :free : :equal
            y=copy(base)
            for (j,id) in enumerate(at)
                step=k==2 && j==2 ? -5//32 : (-1)^(j+1)//8
                y+=step.*max.(0,s.-s[id])
            end
            a=bounded_profile(z,y;radial_error=e,jumps=mode,max_jumps=k)
            @test a.status===:compatible && a.required==at
            @test a.witness.at==at && a.witness.minimum_radius>0
            @test a.witness.residual<=e && a.witness.frequency^2<=40
        end
    end
end

@testset "Minimax proposals on a binary grid" begin
    RC=MeshCreases.RadialCertificates
    Q=RC.GRID
    t=BigInt[-2,-1,0,1,2]
    B=Q.*hcat(ones(BigInt,5),t)
    # The best line through these data is 2+3t with alternating
    # errors of one at the left end, the middle and the right end.
    y=Q.*(2 .+ 3t .+ [1,0,-1,0,1])
    fit=RC.minimax(B,y)
    @test fit.c==[2,3] && fit.loss==1
    @test all(iszero,B[fit.at,:]'*fit.weights)
    @test iszero(dot(y[fit.at],fit.weights)-Q*sum(abs,fit.weights))
    @test isnothing(RC.minimax(hcat(B,B[:,2]),y))
    @test isnothing(RC.minimax(B[1:2,:],y[1:2]))
    @test RC.minimax(B,B*[2,3]).loss==0
end
