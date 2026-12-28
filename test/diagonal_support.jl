@testset "A flat pair inside a bending wall" begin
    # The mixed finite difference on a square cell is delta/16.
    # Whenever delta is nonzero the same samples support a smooth
    # graph and a faceted graph with a real crease on each diagonal.
    for alternate in (false,true)
        F = NTuple{3,Int}[]
        for j in 0:3, i in 0:3
            a = 1+i+5j
            b,c,d = a+1,a+5,a+6
            append!(F,alternate && isodd(i+j) ? ((a,b,c),(c,b,d)) : ((a,b,d),(a,d,c)))
        end
        for delta in (0.,0x1p-18,-0x1p-18)
            X = [(x,y,x^2/8 + y^2/4 + delta*x*y) for y in 0:.25:1 for x in 0:.25:1]
            s = analyze_edges(X,F,.25)
            diagonal = findall(e -> abs(e[1]-e[2]) in (4,6), s.edges)
            @test length(diagonal) == 16
            @test all(==(iszero(delta) ? :seam : :crease),s.kind[diagonal])
            @test all(==(:undecided),s.decision[diagonal])
            @test !any(s.ray[diagonal])
        end
        # Adjacent coplanar samples still support the seam estimate.
        X = [(x,y,x/8 + y/4) for y in 0:.25:1 for x in 0:.25:1]
        s = analyze_edges(X,F,.25)
        @test count(==(:seam),s.decision) == 40
    end
end
