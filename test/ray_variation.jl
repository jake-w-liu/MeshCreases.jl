using Test,Random
@testset "Exact changes in one complex field component" begin
    rng=MersenneTwister(152877)
    for n in 0:10, trial in 1:20
        z=complex.(rand(rng,-5:5,n),rand(rng,-5:5,n))
        m=bitrand(rng,n)
        v=trial<=10 ? trues(n) : bitrand(rng,n)
        saved=deepcopy((z,m,v))
        a=ray_variation(z,m;variable=v)
        value(s)=sum(z[s];init=0im)-sum(z[m];init=0im)
        best=maximum(0:(1<<n)-1) do b
            s=xor.(m,v .& [isodd(b>>k) for k in 0:n-1])
            abs2(value(s))
        end
        @test a.squared==best==abs2(a.change)
        @test value(a.mask)==a.change
        @test a.mask[.!v]==m[.!v]
        e=trial//7
        box(x)=(abs(real(x))+e)^2+(abs(imag(x))+e)^2
        bounded=ray_variation(z,m;variable=v,component_error=e)
        worst=maximum(0:(1<<n)-1) do b
            s=xor.(m,v .& [isodd(b>>k) for k in 0:n-1])
            box(value(s))
        end
        @test bounded.squared==worst==box(value(bounded.mask))
        @test value(bounded.mask)==bounded.change
        @test bounded.mask[.!v]==m[.!v]
        @test saved==(z,m,v)
        @test a.squared==ray_variation(reverse(z),reverse(m);variable=reverse(v)).squared
        @test a.squared==ray_variation(im.*z,.!m;variable=v).squared
    end
    @test ray_variation([im],falses(1)).change==im
    @test ray_variation([im,im],trues(2)).squared==4
    @test ray_variation(Union{Real,Complex}[im,1],trues(2)).change==-1-im
    @test ray_variation([3,4im],falses(2)).squared==25
    @test ray_variation([1,-1],falses(2)).squared==1
    @test ray_variation([1,-1],[false,true]).squared==4
    @test ray_variation([3//4,-2im],falses(2)).squared==73//16
    @test ray_variation(Float64[],Bool[];component_error=2//3).squared==8//9
    @test ray_variation([3,4im],falses(2);component_error=1//2).squared==65//2
    for e in (-1,NaN,1im,false,missing)
        @test_throws ArgumentError ray_variation([1],[true];component_error=e)
    end
    for T in (Float16,Float32,Float64)
        h,l=floatmax(T),nextfloat(zero(T))
        a=ray_variation([complex(h,0),complex(h,l)],falses(2))
        @test a.squared==4*Rational{BigInt}(h)^2+Rational{BigInt}(l)^2
        @test a.mask==trues(2)
    end
    for z in ([missing], [NaN],[complex(1.,Inf)],[false], [big(1)//big(0)],nothing)
        @test_throws ArgumentError ray_variation(z,[true])
    end
    @test_throws ArgumentError ray_variation([1],[1])
    @test_throws ArgumentError ray_variation([1],[true];variable=[true,false])
end

@testset "Gradual underflow in field and profile certificates" begin
    for T in (Float16,Float32,Float64)
        tiny = nextfloat(zero(T))
        q = Rational{BigInt}(tiny)
        heights = collect(1:9)
        radii = fill(tiny,9)
        a = ray_variation([tiny],[false];component_error=tiny)
        @test a.change == q && a.squared == 5q^2
        b = bounded_profile(heights,radii;radial_error=0,jumps=:free)
        @test b.witness.minimum_radius == q
        start = get_zero_subnormals()
        try
            if set_zero_subnormals(true) && get_zero_subnormals()
                @test_throws ArgumentError ray_variation([tiny],[false])
                @test_throws ArgumentError ray_variation([1],[true];component_error=tiny)
                @test_throws ArgumentError bounded_profile(heights,radii;radial_error=0,jumps=:free)
                @test_throws ArgumentError bounded_profile(heights,ones(9);radial_error=tiny,jumps=:free)
            end
        finally
            set_zero_subnormals(start)
        end
        @test get_zero_subnormals()==start
    end
end
