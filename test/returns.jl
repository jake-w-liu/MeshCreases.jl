@testset "Surveyed open walls and a continuous shoulder" begin
    # A short group of uneven observations with direction changes caused
    # only by cross-track measurement errors, away from the actual corners.
    n,m=31,3
    x=collect(-15.:15.)
    x[8:9].=[-8.966,-8.93]
    for (ks,turns) in (((),()),((16,),(.32,)),((5,12,17,22,27),(.38,-.64,.78,-.65,.38))),
        noise in (false,true), smooth in (false,true)
        smooth && !isempty(ks) && continue
        function height(i)
            u=x[i]
            h=smooth ? .21*(abs(u)>3 ? abs(u)-1.5 : u*u/6) : -.11u
            for (k,t) in zip(ks,turns)
                h+=t*max(0.,u-x[k])
            end
            if noise
                h+=.004sin(i*1.91)+(i in 7:9 ? (-.009,.014,-.006)[i-6] : 0.)
            end
            h
        end
        F=NTuple{3,Int}[]
        for j in 0:m-1,i in 1:n-1
            a=i+j*n
            append!(F,((a,a+1,a+n),(a+1,a+1+n,a+n)))
        end
        for unit in (1.,1/1024)
            X=[unit*Point(x[i],j,height(i)) for j in 0:m for i in 1:n]
            A=MeshAnalysis(X,F)
            for wave in (.29,3.7)
                s=decide(A,wave*unit)
                truth=BitVector(s.kind[i]===:boundary || (mod1(a,n)==mod1(b,n) && mod1(a,n) in ks)
                                for (i,(a,b)) in enumerate(s.edges))
                @test count(truth)==2(n-1+m)+m*length(ks)
                @test s.ray==truth
                @test all(i->s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i],eachindex(truth))
            end
        end
    end
end
@testset "Localize a panel corner in a short pair" begin
    n,m=32,3
    x=collect(-14.:17.)
    x[24]=x[23]+.036
    F=NTuple{3,Int}[]
    for j in 0:m-1,i in 1:n-1
        a=i+j*n
        append!(F,((a,a+1,a+n),(a+1,a+1+n,a+n)))
    end
    # Each profile has two independent quadratic branches with the
    # same curvature. The hinge belongs at one, or neither, reading.
    for corner in (0,23,24), err in (false,true)
        function height(i)
            h=.024x[i]+.0018x[i]^2
            corner==0 || (h-=.39max(0.,x[i]-x[corner]))
            h+(err ? (i==23 ? -.011 : i==24 ? .013 : 0.) : 0.)
        end
        X=Point[Point(x[i],height(i),j) for j in 0:m for i in 1:n]
        s=analyze_edges(X,F,.15)
        truth=BitVector(s.kind[i]===:boundary || mod1(a,n)==mod1(b,n)==corner
                        for (i,(a,b)) in enumerate(s.edges))
        @test s.ray==truth
        @test count(truth)==2(n-1+m)+m*(corner!=0)
        @test all(i->s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i],eachindex(truth))
    end
end
