@testset "Exact incidence along parts of panel sides" begin
    X = [(0.,0.,0.), (6.,0.,0.), (1.,2.,0.), (2.,0.,0.), (4.,0.,0.),
         (3.,-2.,0.), (5.,-2.,2.)]
    F = [(1,2,3),(5,4,6),(2,5,7)]
    h = facet_segments(X,F)
    p = facet_edges(X,F)
    @test p.kind == h.panels.kind && p.sides == h.panels.sides
    @test p.edges == h.panels.edges && isequal(p.turn,h.panels.turn)
    @test p.kind[1] == p.kind[4] == p.kind[7] == :boundary
    parts = h.pieces[1]
    @test h.edges[parts] == [(1,4),(4,5),(2,5)]
    @test h.kind[parts] == [:boundary,:seam,:crease]
    @test isnan(h.turn[parts[1]]) && iszero(h.turn[parts[2]])
    @test h.turn[parts[3]] ≈ pi/4
    @test h.sources[parts] == [[1],[1,4],[1,7]]
    @test h.incidence[parts] == [[(1,1)],[(1,1),(2,1)],[(1,1),(3,1)]]
    @test h.pieces[4] == [parts[2]] && h.pieces[7] == [parts[3]]
    h2 = facet_segments(hcat(collect.(X)...),hcat(collect.(F)...))
    @test h.edges == h2.edges && h.sources == h2.sources && h.incidence == h2.incidence
    # The same long side, with a T subdivision on the other side.
    g = facet_segments(X,[(1,2,3),(1,4,6),(4,2,6)])
    @test g.edges[g.pieces[1]] == [(1,4),(2,4)]
    @test g.kind[g.pieces[1]] == [:seam,:seam]
    # Point-only contacts, a noncollinear crossing and an unused vertex.
    g = facet_segments([X; (3.,0.,0.); (1.,-1.,0.); (3.,1.,0.)],
                       [(1,2,3),(8,9,10),(4,4,4)])
    @test g.edges == g.panels.edges && g.kind == g.panels.kind
    @test g.panels.sides[3] == (0,0,0)
    # All input face occurrences, including both sides of a collapsed face.
    for (extra,expected) in (([(5,4,3)],:junction), ([(4,4,5)],:degenerate))
        a = facet_segments(X,[F; extra])
        k = a.pieces[1][2]
        @test a.kind[k] === expected && isnan(a.turn[k])
        @test count(q -> first(q)==4,a.incidence[k]) == (expected==:junction ? 1 : 2)
    end
    a = facet_segments(X,[(1,2,3),(5,4,3)])
    @test a.kind[a.pieces[1]] == [:boundary,:overlap,:boundary]
    @test isempty(facet_segments(X,[(2,2,2)]).edges)
    # An infinitesimal nonzero offset is still a gap. The same offset at
    # the opposite corner only gives a fold, even if its turn rounds to zero.
    t = nextfloat(0.)
    a = facet_segments([X; (2.,0.,t); (4.,0.,t)],[(1,2,3),(8,9,6)])
    @test a.edges == a.panels.edges && all(==(:boundary),a.kind)
    a = facet_segments([X; (3.,-2.,t)],[(1,2,3),(4,5,8)])
    @test a.kind[a.pieces[1]] == [:boundary,:crease,:boundary]
    # The projection may span subnormals and overflow a direct subtraction.
    u = floatmax()
    Z = [(-u,-u,1.), (u,u,1.), (0.,u,1.), (-t,-t,1.), (t,t,1.), (0.,-t,1.)]
    g = facet_segments(Z,[(1,2,3),(4,5,6)])
    @test g.kind[g.pieces[1]] == [:boundary,:seam,:boundary]
    @test g.edges[g.pieces[1]] == [(1,4),(4,5),(2,5)]
    @test_throws ArgumentError facet_segments(X,[(1,0,2)])
    @test_throws ArgumentError facet_segments([X; (NaN,0.,0.)],F)
end
