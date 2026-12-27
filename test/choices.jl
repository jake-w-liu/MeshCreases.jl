@testset "Ray choices supplied by the caller" begin
    # The same side rulings describe a smooth cylinder and a prism.
    n, m = 15, 6
    X = Point[(cospi(2i/n),sinpi(2i/n),j/m) for j in 0:m for i in 0:n-1]
    index(i,j) = n*j+mod(i,n)+1
    F = NTuple{3,Int}[]
    for j in 1:m, i in 1:n
        a,b = index(i-1,j-1),index(i,j-1)
        c,d = index(i,j),index(i-1,j)
        push!(F,(a,b,c),(a,c,d))
    end
    a = MeshAnalysis(X,F)
    s = decide(a,.5)
    before = copy(s.ray)
    @test ray_segments(a,s.ray) == ray_segments(a,.5)
    @test_throws DimensionMismatch ray_segments(a,trues(length(s.ray)+1))
    @test isempty(ray_segments(a,falses(length(s.ray))).edges)
    mask = s.kind .=== :boundary
    @test length(ray_segments(a,mask).edges) == 2n
    for (k,(i,j)) in enumerate(s.edges)
        j == i+n && (mask[k] = true)
    end
    h = ray_segments(a,view(collect(mask),:))
    @test length(h.edges) == n*(2+m)
    @test Set(h.edges) == Set(s.edges[mask])
    @test all([e] == s.edges[p] for (e,p) in zip(h.edges,h.sources))
    @test decide(a,.5).ray == s.ray == before
    # A discarded collinear triangle still has nonzero input sides.
    g = MeshAnalysis(Point[(0,0,0),(1,0,0),(2,0,0)], [(1,2,3)])
    @test_throws ArgumentError ray_segments(g,trues(length(g.panels.edges)))
end

@testset "A selected parent keeps the common part of a ray" begin
    x = Point[(0,0,0),(1,0,0),(.5,0,0),(.5,1,0),(.5,0,1),(.5,-1,0)]
    a = MeshAnalysis(x,[(1,2,4),(1,3,5),(3,2,5),(1,2,6)])
    long,left,right = [a.panels.sides[i][1] for i in 1:3]
    want = falses(length(a.panels.edges))
    for choice in (Int[],[long],[left],[right],[long,left],[left,right],[long,left,right])
        fill!(want,false)
        want[choice] .= true
        h = ray_segments(a,want)
        @test Set(Iterators.flatten(h.sources)) == Set(choice)
        @test (isempty(choice) == isempty(h.edges))
        @test sum((norm(x[i]-x[j]) for (i,j) in h.edges); init=0.) ==
            (long in choice ? 1.0 : length(choice)/2)
        @test allunique(h.edges)
    end
end

# Each material curve rises while the elliptical section rotates.
# The height coordinate and the nonzero elliptic derivative give a
# regular parametrization, including where the diagonals alternate.
function screw_sample(n,bands,delta,style)
    X = Point[]
    F = NTuple{3,Int}[]
    for j in 0:bands
        step = style == :reverse ? min(j,bands-j) : j
        s,c = sincospi(step*delta/n)
        radius = style == :lip && j==bands÷2 ? 1.01 : 1.0
        for i in 0:n-1
            x,y = cospi(2i/n),.61sinpi(2i/n)
            push!(X,Point(radius*(c*x-s*y),radius*(s*x+c*y),j*.17))
        end
    end
    idx(i,j) = j*n+mod(i,n)+1
    for j in 1:bands, i in 1:n
        style == :slit && i==1 && continue
        a,b = idx(i-1,j-1),idx(i,j-1)
        c,d = idx(i,j),idx(i-1,j)
        append!(F, isodd(i+j) ? [(a,b,c),(a,c,d)] : [(a,b,d),(b,c,d)])
    end
    if style == :hole
        deleteat!(F,2n+1)
    elseif style == :caps
        push!(X,Point(0,0,0),Point(0,0,.17bands))
        for i in 1:n
            push!(F,(length(X)-1,idx(i,0),idx(i-1,0)))
            push!(F,(length(X),idx(i-1,bands),idx(i,bands)))
        end
    end
    return X,F
end

@testset "Twisted elliptical walls with caps, cuts and changes of slope" begin
    rng = Xoshiro(77668)
    n, bands = 24, 8
    for style in (:open,:slit,:hole,:caps,:reverse,:lip), delta in (1.9,-2.6)
        X,F = screw_sample(n,bands,delta,style)
        R = random_rotation(rng)
        Y = [R*x+Point(3,7,-1) for x in X]
        a = MeshAnalysis(Y,shuffle!(rng,F))
        g = only(a.groups)
        if style in (:reverse,:lip)
            # A single screw motion is incompatible with these vertices.
            E = g.profile.base
            ids = unique!(collect(Iterators.flatten(E.mesh.facets)))
            @test !MC.screw_turns!(copy(g.sections),E,ids,MC.SurfaceModels.plates(E),4E.resolution)
            continue
        end
        count_by_side = Dict{Tuple{Int,Int},Int}()
        for f in F, k in 1:3
            pair = minmax(f[k],f[mod1(k+1,3)])
            count_by_side[pair] = get(count_by_side,pair,0)+1
        end
        for wave in (.02,3.)
            s = decide(a,wave)
            expected = BitVector(count_by_side[(i,j)]==1 || style == :caps &&
                (j<=n || bands*n<i<j<=(bands+1)*n) for (i,j) in s.edges)
            @test s.ray == expected
            @test length(ray_segments(a,wave).edges)==count(expected)
        end
    end
end

@testset "Two intervals of a screw motion and coarse angular samples" begin
    for style in (:open,:hole,:slit,:caps), delta in (-1.3,2.0)
        X,F = screw_sample(18,2,delta,style)
        a = MeshAnalysis(X,F)
        s = decide(a,.05)
        expected = BitVector(s.kind[e] === :boundary || style == :caps &&
            (j<=18 || 36<i<j<=54) for (e,(i,j)) in enumerate(s.edges))
        @test s.ray == expected
        @test ray_segments(a,.05) == ray_segments(a,expected)
        # A hole meeting a rim leaves two fans at that point. The
        # aperture still has physical sides but needs a mesh check.
        issues = mesh_issues(X,F)
        @test isempty(issues.disconnected_vertices) == (style != :hole)
    end
    X,F = screw_sample(6,5,1.2,:open)
    # A hexagonal bar is outside the default angular assumption. With
    # a known elliptic design we can admit its coarse normal samples.
    s = analyze_edges(X,F,.1; settings=Settings(steepest_turn=pi))
    @test s.ray == (s.kind .=== :boundary)
    E = only(MeshAnalysis(X,F).groups).profile.base
    ids = unique!(collect(Iterators.flatten(E.mesh.facets)))
    @test !MC.screw_turns!(fill(NaN,length(E.mesh.edges)),E,ids,
                           MC.SurfaceModels.plates(E),4E.resolution)
end
