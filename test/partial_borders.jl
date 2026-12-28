@testset "A flat contact removes only its own interval" begin
    for e in (-48,-42,-20,-2), copies in (false,true)
        u = ldexp(1.,e)
        X = [(-1.,0.,0.),(1.,0.,0.),(0.,1.,0.),
             (-u,0.,0.),(u,0.,0.),(0.,-u,0.)]
        F = [(1,2,3),(5,4,6)]
        copies && append!(F,reverse.(F))
        a = MeshAnalysis(X,F)
        for wave in (1.,u/16)
            s = decide(a,wave)
            @test all(==(:undecided),s.decision[[1,4]])
            @test s.ray[1] && !s.ray[4]
            auto = ray_segments(a,wave)
            @test [(e,v) for (e,v) in zip(auto.edges,auto.sources) if 1 in v || 4 in v] ==
                  [((1,4),[1]),((2,5),[1])]
            @test length(auto.edges)==6
            # A drawing can request the seam explicitly.
            mask = falses(length(s.ray))
            mask[4] = true
            @test ray_segments(a,mask) == (edges=[(4,5)],sources=[[4]])
            @test ray_segments(a,wave) == auto
        end
    end

    X = [(0.,0.,0.),(6.,0.,0.),(1.,2.,0.),(2.,0.,0.),(4.,0.,0.),
         (3.,-2.,0.),(5.,-2.,2.)]
    F = [(1,2,3),(5,4,6),(2,5,7)]
    a = MeshAnalysis(X,F)
    s = decide(a,.25)
    h = ray_segments(a,.25)
    @test s.ray[[1,4,7]] == [true,false,true]
    @test [(e,v) for (e,v) in zip(h.edges,h.sources) if 1 in v] ==
          [((1,4),[1]),((2,5),[1,7])]
    @test all(i -> s.ray[i] == any(v -> i in v,h.sources),eachindex(s.ray))

    # A thin gap, a point, an overlap on the same side of the
    # line, an internal side and a three-sheet junction are different.
    for kind in (:gap,:point,:same,:internal,:third)
        Y = copy(X)
        G = F[1:2]
        if kind === :gap
            Y[4:6] = [(x,y,eps()) for (x,y,z) in Y[4:6]]
        elseif kind === :point
            Y[5] = (4.,-1.,0.)
        elseif kind === :same
            Y[6] = (3.,2.,0.)
        elseif kind === :internal
            push!(G,(2,1,7))
        else
            push!(G,(4,5,7))
        end
        @test isempty(MeshAnalysis(Y,G).rims)
    end
end
