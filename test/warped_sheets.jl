@testset "Resolution of a bend on a warped grid" begin
    # The slope jump in the transverse coordinate is 2a times
    # a positive function. The rest of the height is differentiable.
    # The transverse coordinate also varies along the curved trace.
    for (p,q,grade) in ((6,5,0.),(9,6,.24)), a in (-.6,0.,.6)
        X=Point[]
        F=NTuple{3,Int}[]
        for j in -q:q, i in -p:p
            u,v=i/p,j/q
            d=u*(1+grade*(1-abs(u))*(.1+.4v^2))
            w=1.3/p
            r=d/w
            rounded=p==6 ? hypot(1.,r*r)^.5 : exp(-r^2/2)
            z=.12d^2+.063v^2+.029d*v+.071*(1-.125v^2)*(w*rounded+a*abs(d))
            push!(X,Point(d+.13v^2,v,z))
            (i==-p || j==-q) && continue
            b=length(X)-2p-2
            c,e,f=b+1,b+2p+1,length(X)
            append!(F,iseven(i+j) ? ((b,c,e),(c,f,e)) : ((b,c,f),(b,f,e)))
        end
        target=Set((k,k+2p+1) for k in p+1:2p+1:length(X)-(2p+1) if a!=0.)
        moved=[Point(2x[3],-2x[1],2x[2])+Point(.5,-4.,3.) for x in X]
        for (points,faces,scale) in ((X,F,1.),(moved,[(k,j,i) for (i,j,k) in reverse(F)],2.))
            model=MeshAnalysis(points,faces)
            g=only(model.groups)
            m=g.profile.base.mesh
            grid=MC.warped_grid(m)
            @test !isnothing(grid)
            @test sort(collect(size(grid)))==[2q+1,2p+1]
            for w in (.06,2.2)
                s=decide(model,scale*w)
                @test all(i->s.kind[i]!=:boundary || s.ray[i],eachindex(s.edges))
                rays=Set(minmax(s.edges[i]...) for i in eachindex(s.edges)
                         if s.kind[i]!=:boundary && s.ray[i])
                @test rays==target
                @test all(i->s.kind[i]==:boundary || s.decision[i]==:undecided ||
                          (s.decision[i]==:crease)==(minmax(s.edges[i]...) in target),eachindex(s.edges))
            end
        end
    end
end

@testset "A smooth transition narrower than a sample" begin
    # Over the integers, smoothing |x| inside (-w,w) changes just
    # the central sample. Adding a sharp part to the same transition
    # can reproduce the exact same samples with a different width.
    smooth(t,w)=abs(t)<w ? (w+t*t/w)/2 : abs(t)
    for i in -6:6
        @test smooth(i,.25)==.5smooth(i,.5)+.5abs(i)
    end
    d=Float64[i for j in -5:5 for i in -6:6]
    y=Float64[j/5 for j in -5:5 for i in -6:6]
    Y=MC.sheet_basis(y,6)
    z=(.2 .* smooth.(d,.25) .+ .03 .* d.^2)./6
    fit=MC.sheet_test(d./6,d./6,Y,z,1/6,1e-14,ones(length(d)),7:13:length(d))
    @test !isnothing(fit)
    @test fit.tied
    @test isnothing(MC.preferred_sheet([fit]))
end

@testset "Columns lost after removing a smooth background" begin
    for scale in (1e-5,1.,1e5)
        R=Matrix{Float64}(I,8,8)*scale
        work=zeros(8)
        @test MC.sheet_resolved(R,8,norm(R),work)
        R[8,8]=scale*eps()
        @test MC.sheet_resolved(R,4,norm(R),work)
        @test !MC.sheet_resolved(R,8,norm(R),work)
        @test !MC.sheet_resolved(R,4,scale/eps(),work)
    end
end

@testset "A smooth transition that shares a row with a fold" begin
    # A single rounded profile fits this sheet closely, even when
    # d*atan(d/w) shares its center with the genuine |d| term.
    # The jump of the transverse height derivative is positive
    # along the entire row. Preserve every segment of that row.
    for (n,m,k) in ((8,6,0),(10,9,2))
        X=Point[]
        F=NTuple{3,Int}[]
        for i in -n:n, j in -m:m
            u,v=i/n,j/m
            d=u-k/n
            x=u+.1v^2+.035cos(1.6v-.42)-.026u*v+.019u^2
            y=v+.028u^2-.029u*v
            z=.24*(1-cos(1.33u-.207v))-.063sin(1.22v)+.031u*v^2
            z+=(1+.1v+.03v^2)*(.017abs(d)+.052d*atan(d/(.2/n)))
            push!(X,Point(x,y,z))
        end
        for i in 0:2n-1, j in 0:2m-1
            a=i*(2m+1)+j+1
            b,c,e=a+2m+1,a+1,a+2m+2
            append!(F,iseven(i+j) ? ((a,b,c),(c,b,e)) : ((a,b,e),(a,e,c)))
        end
        model=MeshAnalysis(X,F)
        start=(n+k)*(2m+1)+1
        target=Set((i,i+1) for i=start:start+2m-1)
        for w in (.06,2.2)
            s=decide(model,w)
            selected=Set(minmax(s.edges[i]...) for i in eachindex(s.edges)
                         if s.kind[i]!=:boundary && s.ray[i])
            @test selected==target
            @test all(i->s.kind[i]==:boundary || s.decision[i]!=:seam ||
                       !(minmax(s.edges[i]...) in target),eachindex(s.edges))
        end
    end
end
