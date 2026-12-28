@testset "Partial joins lost at the scale of an assembly" begin
    u = 0x1p-48
    for kind in (:middle,:start,:third,:gap,:point), power in (-1010,40)
        # A translated rotation with scale five, exact in these units.
        pose(x,y,z) = ldexp.((3x-4y+2,4x+3y-1,5z+3),power)
        m = kind == :start ? -1+u : 0.
        g = kind == :gap ? u/2 : 0.
        X = [pose(-1.,0.,0.),pose(1.,0.,0.),pose(0.,1.,0.),
             pose(m-u,0.,g),pose(m+u,0.,g),pose(m,-u,g)]
        F = [(1,2,3),(5,4,6)]
        if kind == :third
            push!(X,pose(0.,-1.,0.))
            push!(F,(2,1,7))
            X[6] = pose(0.,0.,u)
        elseif kind == :point
            X[4] = pose(-u,-u,0.)
        end
        p = facet_segments(X,F)
        mixed = kind in (:middle,:start,:third)
        @test (length(p.pieces[1]) > 1) == mixed
        a = MeshAnalysis(X,F)
        for wave in (ldexp(5.,power-52),ldexp(5.,power))
            s = decide(a,wave)
            @test s.decision[1] == (mixed ? :undecided : :crease)
            @test s.reason[1] == (mixed ? :errors : :none)
            @test s.ray[1] == (kind != :third)
            @test all(==(:crease),s.decision[2:3])
        end
    end
    # A shorter nested interval cannot hide a longer one. A contact
    # at just one endpoint and an exact subnormal gap do not count.
    X = Point[(-4,0,0),(8,0,0),(0,0,0),(1,0,0),(2,0,0),(3,0,0),
              (9,0,0),(2,0,nextfloat(0.)),(3,0,nextfloat(0.))]
    edges = [(1,2),(3,4),(5,6),(2,7),(8,9)]
    reasons = [:errors,:errors,:none,:none,:none]
    MC.lost_contacts!(reasons,X,edges,[2,1])
    @test reasons == [:errors,:errors,:errors,:none,:none]
end
