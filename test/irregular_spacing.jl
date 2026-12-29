@testset "Spacing from chords on irregular meshes" begin
    # No pair of adjacent cell rows shares an exact direction.
    # The original integer coordinates give a distance oracle.
    rng=MersenneTwister(7326)
    for n in (3,4,7,16), bits in (14,18,20)
        E=NTuple{2,Int}[]
        for i=1:n, j=1:n
            k=(i-1)*n+j
            i<n && push!(E,(k,k+n))
            j<n && push!(E,(k,k+1))
            i<n && j<n && push!(E,isodd(i+j) ? (k,k+1+n) : (k+1,k+n))
        end
        W=Point[]
        for i=1:n, j=1:n
            z=n*sinpi(i/n)*cospi(2j/n)/3
            x=Point(i,j,z)+.08randn(rng,3)
            push!(W,round.(x*(2.0^bits/n)))
        end
        for unit in (1.,1000.,.001,1/.0254,sqrt(2.),1.e-62,1.e99)
            h=ldexp(unit,-bits)
            Q=Matrix(qr(randn(rng,3,3)).Q)
            Y=[Point(Q*(h*w))+unit*Point(97.,-44.,80.) for w in W]
            X,power=MC.local_frame(Y)
            step=ldexp(h,power)
            noise=max(ldexp(eps(MC.largest_coordinate(Y)),power),eps(2.))
            center=sum(X)/length(X)
            lower=4eps(Float32)*maximum(x->norm(x-center),X)
            shuffle!(rng,E)
            m=(;points=X,edges=E)
            g=MC.unstructured_storage(m,lower,noise)
            @test !isnothing(g)
            if !isnothing(g)
                @test isapprox(g.step,step;rtol=1.e-10)
                @test all(E) do (i,j)
                    sum(abs2,g.records[i]-g.records[j])==sum(abs2,W[i]-W[j])
                end
            end
            # One moved vertex violates the common isometry, even
            # when none of its incident edges supplied the proposal.
            X[end]+=step*Point(.049,-.056,.067)
            @test isnothing(MC.unstructured_storage(m,lower,noise))
        end
    end
end

@testset "Even scalar products need a finer grid" begin
    for wide in (6,9), u in (1.,1000.,.001,1/.0254)
        P=[Point(x+y,x-y,2max(y,0))*u for x in (0,wide,2wide) for y in -2:2]
        F=NTuple{3,Int}[]
        for i in 0:1,j in 1:4
            k=i*5+j
            push!(F,(k,k+5,k+6),(k,k+6,k+1))
        end
        A=MeshAnalysis(P,F)
        s=decide(A,u/2)
        i=only(findall(==((3,8)),s.edges))
        @test s.ray[i]
        @test s.decision[i]===:undecided
        @test s.reason[i]===:facets
        E=only(A.groups).profile.base
        _,power=MC.local_frame(P)
        g=MC.unstructured_storage(E.mesh,2E.resolution/sqrt(3),eps(2.))
        @test !isnothing(g)
        isnothing(g) || @test isapprox(g.step,ldexp(u,power);rtol=1.e-10)
    end
end

@testset "A single plane within the rounding radius" begin
    # The two panels are mirror images. The best common plane
    # is horizontal. The three heights occur equally often.
    A=collect(1:9)
    B=collect(10:18)
    for slope in (0.,1/1024,1/8), unit in (.001,1.,1000.)
        X=[unit*Point(sign*x,y,slope*x) for sign in (-1,1) for x in 0:2 for y in -1:1]
        rms=unit*slope*sqrt(2/3)
        @test !MC.distinct_plates(X,A,B,rms)
        @test !MC.distinct_plates(X,A,B,2rms)
        @test MC.distinct_plates(X,A,B,rms/2)==(slope>0)
        @test MC.distinct_plates(X,reverse(B),A,rms/2)==(slope>0)
    end
end

@testset "A rounded tube after rotation and conversion" begin
    R=SMatrix{3,3}(Matrix(qr(randn(MersenneTwister(77),3,3)).Q))
    # The shortest sides on the second tube all follow the axis.
    for (n,h) in ((13,5),(25,8))
        P=Point[]
        F=NTuple{3,Int}[]
        for j=0:h, i=1:n
            x=R*Point(.5cospi(2i/n),.5sinpi(2i/n),j/h)
            push!(P,round.(x*2^18)/2^18+Point(100.,60.,-80.))
            j==h && continue
            a=j*n+i
            b=j*n+mod1(i+1,n)
            push!(F,(a,b,b+n),(a,b+n,a+n))
        end
        base=decide(MeshAnalysis(P,F),.25)
        @test count(base.ray)==2n
        @test all(i->base.ray[i]==(base.kind[i]===:boundary),eachindex(base.edges))
        for unit in (1.,1000.,.001,1/.0254), Q in (SMatrix{3,3}(1.0I),R)
            s=decide(MeshAnalysis([Q*(x*unit) for x in P],F),.25unit)
            @test s.edges==base.edges
            @test s.decision==base.decision
            @test s.reason==base.reason
            @test s.ray==base.ray
        end
    end
end

@testset "A one-cell strip beside a sampled plate" begin
    # Each panel covers four rows. The first has four columns,
    # the second just one. Rounding cannot put both on one plane.
    # Only the common border remains ambiguous in this test.
    for unit in (1.,.001,1000.)
        P=[unit*Point(i<=4 ? 19i : 84,19j,i<=4 ? 0 : 8) for j=0:4 for i=0:5]
        F=NTuple{3,Int}[]
        for j=0:3, i=1:5
            a=6j+i
            push!(F,(a,a+1,a+7),(a,a+7,a+6))
        end
        E=MC.collect_evidence(P,F,Settings())
        pl=MC.SurfaceModels.plates(E)
        sampled=MC.sampled_plates(E,pl)
        @test length(sampled)==2
        @test count(sampled)==1
        n=length(E.mesh.edges)
        blocked=falses(n)
        MC.coarse_borders!(blocked,E,pl,sampled,zeros(Int,n),fill(NaN,n),
                           falses(n),eps(MC.largest_coordinate(P)))
        @test count(blocked)==4
        @test all(e->MC.is_inner(E.mesh,e) && !E.flat[e],findall(blocked))
    end
end

@testset "Sheet fits use the spacing recovered from side products" begin
    # The first two grids are planar. The second stays exactly
    # representable when multiplied by 1,000. The remaining sheets
    # have one change in tangent on the center column. In the third,
    # even after differencing the shortest gap between distinct
    # scalar products spans 25,001 squared coordinate steps.
    R=SMatrix{3,3}(Matrix(qr(randn(MersenneTwister(77),3,3)).Q))
    I3=SMatrix{3,3}(1.0I)
    for (a,b,k,c) in ((15,16,1,0),(2401,2401,0,0),(25001,30001,0,3000),
                     (25001,30001,0,3001),(30001,35001,0,3000))
        P=[Point(a*i+j,k*i+b*j,c*max(0,i)+((c+1)÷2)*j^2) for j=-5:5 for i=-5:5]
        for back in (false,true)
            F=NTuple{3,Int}[]
            for j=0:9,i=0:9
                v=1+i+11j
                append!(F,back ? ((v,v+1,v+11),(v+1,v+12,v+11)) :
                                 ((v,v+1,v+12),(v,v+12,v+11)))
            end
            target=Set((i,i+11) for i=6:11:105 if c!=0)
            for (Q,u) in ((I3,1.),(I3,1000.),(I3,.001),(R,.001),(R,1/.0254))
                A=MeshAnalysis([Q*(p*u) for p in P],F)
                s=decide(A,iszero(c) ? 10u : 10u*a)
                core=findall(!=(:boundary),s.kind)
                @test length(core)==280
                @test count(s.ray)==40+length(target)
                @test Set(minmax(s.edges[i]...) for i in core if s.ray[i])==target
                @test all(i->s.decision[i]===:undecided,core)
            end
        end
    end
end
