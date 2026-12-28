# The extremal completion drops optional facet planes and retains
# every unconstrained ridge. Flipping a single representative must
# always yield a different, fully determined answer vector.
function exercise_questions(X,F,known=Pair{NTuple{2,Int},Symbol}[])
    q=chord_questions(X,F;exact_boundary=true,constraints=known)
    questions=vcat(q.facets,q.ridges)
    @test allunique(questions)
    adverse=[e=>(e in q.facets ? :interior : :crease) for e in questions]
    solid=convex_chords(X,F;exact_boundary=true,constraints=vcat(known,adverse))
    @test all(!=(:undecided),solid.decision)
    for (i,e) in enumerate(questions)
        partial=vcat(known,adverse[eachindex(questions).!=i])
        reduced=chord_questions(X,F;exact_boundary=true,constraints=partial)
        @test vcat(reduced.facets,reduced.ridges)==[e]
        push!(partial,e=>:seam)
        other=convex_chords(X,F;exact_boundary=true,constraints=partial)
        @test all(!=(:undecided),other.decision)
        @test other.decision!=solid.decision
    end
    return q
end

@testset "One question per unresolved facet or ridge" begin
    X = [(i,j,k) for i in 0:1 for j in 0:1 for k in 0:1]
    F = [(1,2,4),(1,4,3),(1,5,6),(1,6,2),(1,3,7),(1,7,5),
         (5,7,8),(5,8,6),(3,4,8),(3,8,7),(2,6,8),(2,8,4)]
    a=MeshAnalysis(X,F)
    q=exercise_questions(X,F)
    @test length(q.facets)==6 && length(q.ridges)==12
    @test chord_questions(a;exact_boundary=true)==q
    @test chord_questions(reduce(hcat,collect.(X)),F;exact_boundary=true)==q
    @test all(e->sum(X[e[1]].!=X[e[2]])==2,q.facets)
    @test all(e->sum(X[e[1]].!=X[e[2]])==1,q.ridges)
    for facts in ([(1,2)=>:seam,(1,4)=>:seam],[(1,2)=>:interior],
                  [(1,2)=>:crease,(3,4)=>:seam],[(1,4)=>:interior,(1,6)=>:interior])
        exercise_questions(X,F,facts)
    end
    for mask in 0:63
        # Retain a subset of facet planes and let the solver infer
        # their common intersections. All remaining ridges are free.
        facts=[e=>:seam for (i,e) in enumerate(q.facets) if isodd(mask>>(i-1))]
        after=chord_questions(a;exact_boundary=true,constraints=(f for f in facts))
        @test length(after.facets)==6-count_ones(mask)
        function covered(e)
            # A face fixes its single common coordinate.
            return count(facts) do (side,label)
                i,j=side
                k=only(findall(X[i].==X[j]))
                X[e[1]][k]==X[e[2]][k]==X[i][k]
            end
        end
        @test after.ridges==filter(e->covered(e)<2,q.ridges)
        more=[f=>:seam for f in after.facets]
        @test count(confirmed_mask(a;exact_convex_boundary=true,constraints=vcat(facts,more)))==12
    end
    @test_throws ArgumentError chord_questions(a;exact_boundary=false)
    @test_throws UndefKeywordError chord_questions(X,F)
    @test_throws ArgumentError chord_questions(a;exact_boundary=true,constraints=[(1,4)=>:crease])
    @test_throws ArgumentError chord_questions(X,F;exact_boundary=true,
        constraints=[(1,4)=>:seam,(1,6)=>:seam,(1,2)=>:seam])
end

@testset "Subdivisions, repeated sites and lower-dimensional samples" begin
    X=[(0,0,0),(2,0,0),(2,2,0),(0,2,0),(1,0,0),(1,0,0)]
    F=[(1,5,4),(6,3,4),(6,2,3)]
    q=exercise_questions(X,F)
    @test length(q.facets)==1 && length(q.ridges)==4
    @test length(exercise_questions(X,F,[(2,6)=>:seam]).ridges)==3
    @test_throws ArgumentError chord_questions(X,F;exact_boundary=true,constraints=[(2,6)=>:interior])
    L=[(i,0,0) for i in 0:4]
    g=exercise_questions(L,[(1,2,3),(3,4,5)])
    @test isempty(g.facets) && length(g.ridges)==1
    @test_throws ArgumentError chord_questions(L,NTuple{3,Int}[];exact_boundary=true)
    empty=exercise_questions(L,[(1,1,1)])
    @test isempty(empty.facets) && isempty(empty.ridges)
end
