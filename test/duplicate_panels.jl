@testset "Repeated panels in open and closed assemblies" begin
    side = (s,e) -> only(findall(==(e),s.edges))

    @testset "A repeated lip cannot resolve a slot" begin
        # At 2^-20 the two borders are still distinct but fall inside
        # the CAD allowance. At 2^-13 they are separately resolved.
        for gap in (2.0^-20,2.0^-13)
            X = Point[(0,0,0),(1,0,0),(.18,1,0),(0,-gap,0),(1,-gap,0),(.85,-gap,1)]
            append!(X,X[1:3])
            F = [(1,2,3),(4,6,5)]
            for extra in ([(1,2,3)],[(9,8,7)],[(2,1,3),(1,2,1)])
                G = vcat(extra,F)
                a = MeshAnalysis(X,G)
                s = decide(a,.31)
                i,j = side(s,(1,2)),side(s,(4,5))
                @test length(s.sides)==length(G)
                @test s.kind[i] === (length(extra)==1 ? :overlap : :degenerate)
                @test s.kind[j] === :boundary
                @test s.decision[i] === :undecided
                @test s.decision[j] === (gap==2.0^-20 ? :undecided : :crease)
                @test s.reason[j] === (gap==2.0^-20 ? :joint : :none)
                @test s.ray[i] && s.ray[j]
            end
        end
    end

    @testset "A crossing keeps the perimeter and a genuine fin" begin
        # The vertical triangle meets z=0 along x=1/4, 1/4 <= y <= 1/2.
        # That segment lies wholly inside the first triangle of the square.
        X = Point[(0,0,0),(1,0,0),(0,1,0),(1,1,0),
                  (.25,.125,-.25),(.25,.625,-.25),(.25,.375,.25),(.5,.5,-1)]
        append!(X,X[1:3])
        for fin in (false,true)
            F = [(1,2,3),(3,2,4),(5,6,7)]
            fin && push!(F,(2,3,8))
            for extra in ([(3,2,1)],[(9,11,10)],[(1,2,3),(4,2,3)])
                a = MeshAnalysis(X,vcat(F,extra))
                s = decide(a,.31)
                selected = Set(ray_segments(a,.31).edges)
                for e in ((1,2),(1,3),(2,4),(3,4))
                    @test s.ray[side(s,e)] && e in selected
                end
                i,j = side(s,(1,2)),side(s,(2,3))
                @test s.kind[i] === :overlap && s.kind[j] === :junction
                @test s.decision[i] === s.decision[j] === :undecided
                @test s.ray[j]==fin && ((2,3) in selected)==fin
            end
        end
    end

    @testset "Copies alone cannot close a sheet or open a solid" begin
        gap = 1/64
        X = Point[(0,0,0),(1,0,0),(0,1,0),(0,0,gap),(1,0,gap),(0,1,gap),
                  (0,0,-1),(0,0,1+gap)]
        # The padded boxes touch. Only the two closed tetrahedra have
        # enough incidence to use a strict contact test for grouping.
        sheets = [(1,2,3),(4,5,6)]
        solids = vcat(sheets,[(1,2,7),(2,3,7),(3,1,7),(4,5,8),(5,6,8),(6,4,8)])
        for (F,n) in ((sheets,1),(solids,2))
            for G in (F,vcat(F,reverse.(F)))
                a = MeshAnalysis(X,G)
                @test length(a.groups)==n
                @test length(a.panels.sides)==length(G)
            end
        end
    end

    @testset "Keep both copies of an internal wall for the flat contact test" begin
        X = Point[(0,0,0),(1,0,0),(0,1,0),(0,-1,0),(0,0,1)]
        append!(X,X[[1,2,5]])
        F = [(1,2,3),(2,1,4),(1,2,5),(7,6,8)]
        for G in (F,vcat([(2,1,2)],F))
            a = MeshAnalysis(X,G)
            s = decide(a,.31)
            i = side(s,(1,2))
            @test i in a.flat_joints
            @test s.decision[i] === :undecided && !s.ray[i]
        end
    end
end
