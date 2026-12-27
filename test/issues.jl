@testset "Contacts beyond local panel incidence" begin
    F = [(1,2,3),(4,5,6)]
    T = Point[(0,0,0),(6,0,0),(0,6,0)]
    samples = [
        ([(0,0,0),(6,0,0),(0,6,0)], true),     # duplicate
        ([(0,0,0),(6,0,0),(1,2,0)], true),     # overlap on one side
        ([(0,0,0),(6,0,0),(1,-2,0)], false),   # continuation
        ([(0,0,0),(6,0,0),(1,0,2)], false),    # fold
        ([(0,0,0),(-1,1,0),(-1,-2,0)], false), # only the origin
        ([(0,0,0),(2,1,0),(2,-1,0)], true),
        ([(0,0,0),(3,1,1),(3,1,-1)], true),
        ([(0,0,0),(-3,1,1),(-3,1,-1)], false),
        ([(-1,2,0),(7,2,0),(7,3,0)], true),    # no vertex inside
        ([(3,0,0),(3,1,1),(3,-1,1)], true),    # hanging node
        ([(5,5,0),(1,2,1),(2,1,1)], false),
        ([(-2,1,0),(9,1,0),(9,1,1)], true),
        ([(1,1,1),(3,1,1),(2,4,1)], false)]
    for (U,hit) in samples, power in (-1074,0,1020), order in (F,reverse.(reverse(F)))
        X = [ldexp.(p,power) for p in vcat(T,Point.(U))]
        s = mesh_issues(X,order)
        @test isempty(s.degenerate_faces)
        @test s.intersections == (hit ? [(1,2)] : Tuple{Int,Int}[])
        @test s.panels.kind == facet_edges(X,order).kind
    end
    # A one-unit clearance is distinct from contact, even when the
    # exponents of the coordinates span the entire Float64 range.
    lo,hi = nextfloat(0.),floatmax()
    for z in (0.,lo)
        X = Point[(-hi,0,0),(hi,0,0),(0,hi,0),(1,1,z),(1,2,z),(2,1,z)]
        @test isempty(mesh_issues(X,F).intersections) == (z>0)
    end
    X = Point[(0,0,0),(1,0,0),(0,1,0),(0,0,-0.),(-1,0,0),(0,-1,0)]
    s = mesh_issues(X,[F; (2,1,5); (1,4,4)])
    @test s.disconnected_vertices == [1]
    @test s.degenerate_faces == [3,4]
    @test isempty(s.intersections)
    @test s.panels.vertex[4] == 1
    # Joining the two fans by a third triangle closes the gap at 1.
    @test isempty(mesh_issues(X,[F; (1,3,5)]).disconnected_vertices)
    @test mesh_issues(X,[(1,1,1)]).degenerate_faces == [1]
    for b in (box((1.,2.,3.),3),cylinder(1.,2.,13,3,3))
        s = mesh_issues(b.points,b.triangles)
        @test isempty(s.degenerate_faces)
        @test isempty(s.disconnected_vertices)
        @test isempty(s.intersections)
    end
end

@testset "Automatic rays always have a supporting segment" begin
    P = Point[(0,0,0),(1,0,0),(.5,0,0),(0,1,0),(0,2,0),(.5,1e-17,0)]
    a = MeshAnalysis(P,[(1,2,3),(1,2,4),(2,3,6),(4,4,5)])
    s = decide(a,1.)
    @test Set(findall(s.ray)) == Set(a.panels.sides[2])
    @test ray_segments(a,1.) == ray_segments(a,s.ray)
    @test all(==(:undecided),s.decision[.!s.ray])
    @test count(==(:boundary),s.kind[.!s.ray]) == 2
end

@testset "Subnormal triangles are not straight paths" begin
    for q in (-1074,-1072,-1070,-1024,-1022,0,1000), n in (4,5,8,16), side in (-1,0,1)
        X = [ldexp.(x,q) for x in Point[(0,0,0),(1,0,0),(n,side,0)]]
        D = Dict((1,2)=>[1],(1,3)=>[2],(2,3)=>[3])
        h = MC.split_ray_overlaps(D,X)
        if iszero(side)
            @test Dict(e=>sort(v) for (e,v) in h) == Dict((1,2)=>[1,2],(2,3)=>[2,3])
        else
            @test h == D
        end
    end
    X = [ldexp.(x,-1074) for x in Point[(0,0,0),(1,0,0),(4,1,0)]]
    a = MeshAnalysis(X,[(1,2,3)])
    s = decide(a,nextfloat(0.))
    @test all(s.ray)
    @test Set(ray_segments(a,s.ray).edges) == Set(s.edges)
end
