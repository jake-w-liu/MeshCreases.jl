@testset "Repeated grooves" begin
    # Three flat runs at the larger radius, two at the smaller.
    # The first transition is sampled at a third of its length.
    z=[0.,.2,.24,.32,.43,.57,.79,.94,1.2,1.36,1.51]
    r=[1.,1.,.96,.88,.88,1.,1.,.88,.88,1.,1.]
    at=[2,4,5,6,7,8,9,10]
    tol=1e-6
    for h in (1e-4,1.,1e6), sign in (-1.,1.)
        rad=@. h*(2+sign*r)
        @test MC.radial_steps(h*z,rad,h*tol)==at
        @test MC.radial_steps(-h*reverse(z),reverse(rad),h*tol)==12 .- reverse(at)
        noise=h*tol.*(-1.).^(1:length(z))
        @test MC.radial_steps(h*z,rad+noise,h*tol)==at
        # An extra point off the chord rejects the proposed ramp.
        rad[3]+=30h*tol
        @test isnothing(MC.radial_steps(h*z,rad,h*tol))
        @test isnothing(MC.radial_steps(h*z,h .+ noise,h*tol))
    end
    @test isnothing(MC.radial_steps(z[1:7],r[1:7],tol))
    @test isnothing(MC.radial_steps(z,r.+[i==8 ? .08 : 0 for i in 1:11],tol))
    @test isnothing(MC.radial_steps(z,r.+[i==1 ? -.09 : 0 for i in 1:11],tol))
    for n in (17,30), cycles in (2,5), divisions in (1,3)
        p=[(0.,0.),(1.,0.),(1.,.35)]
        for i in 0:cycles-1
            append!(p,[(.88,.47+.4i),(.88,.54+.4i),(1.,.66+.4i),(1.,.75+.4i)])
        end
        push!(p,(0.,p[end][2]))
        walls=[(line(a,b),a[1]==b[1] || min(a[1],b[1])==0 ? 1 : divisions)
               for (a,b) in zip(p,p[2:end])]
        body=revolved(walls,n)
        truth=true_creases(body)
        analysis=MeshAnalysis(body.points,body.triangles)
        for w in (.05,2.)
            y=decide(analysis,w)
            target=BitVector(truth[minmax(e...)] for e in y.edges)
            @test count(target)==n*(4cycles+2)
            @test y.ray==target
            @test all(y.decision[target].!==:seam)
            @test all(y.decision[.!target].!==:crease)
        end
    end
end
