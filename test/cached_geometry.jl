@testset "A stored geometry also needs gradual underflow when reused" begin
    # With flushing enabled the two panels below become coincident lines.
    # The original inputs must give four outer sides and three base pieces.
    t = nextfloat(0.)
    X = [(0.,0.,0.),(6.,0.,0.),(1.,0.,t),(2.,0.,0.),(4.,0.,0.),(3.,0.,-t)]
    F = [(1,2,3),(5,4,6)]
    a = MeshAnalysis(X,F)
    mask = trues(length(a.panels.edges))
    keep = ray_segments(a,mask)
    @test keep.edges == [(1,3),(1,4),(2,3),(2,5),(4,5),(4,6),(5,6)]
    @test keep == ray_segments(a,1.)
    # A gap of one subnormal step closes if checked in the wrong mode.
    Y = [(0.,0.,0.),(6.,0.,0.),(1.,2.,0.),(2.,0.,t),(4.,0.,t),(3.,-2.,t)]
    b = MeshAnalysis(Y,F)
    design = [(1,2)=>:seam,(4,5)=>:crease]
    @test bounded_edges(b;radius=1.,design).decision[[1,4]] == [:seam,:crease]
    e = Evidence([(0,0,0),(1,0,0),(0,1,0),(0,-1,1)],[(1,2,3),(1,2,4)])
    p = ProfileEvidence(e)
    before = get_zero_subnormals()
    try
        if set_zero_subnormals(true) && get_zero_subnormals()
            @test_throws ArgumentError ProfileEvidence(e)
            for s in (e,p,a)
                @test_throws ArgumentError decide(s,1.)
            end
            @test_throws ArgumentError ray_segments(a,mask)
            @test_throws ArgumentError ray_segments(a,1.)
            # Require the environment error before testing labeled overlaps.
            err = try
                bounded_edges(b;radius=1.,design)
            catch exception
                exception
            end
            @test err isa ArgumentError && occursin("gradual underflow",err.msg)
        end
    finally
        set_zero_subnormals(before)
    end
    @test get_zero_subnormals() == before
    @test ray_segments(a,mask) == keep
end
