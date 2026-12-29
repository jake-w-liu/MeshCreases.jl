@testset "An orientation cut is not a crease" begin
    function band(n,m,kind)
        X = Point[]
        F = NTuple{3,Int}[]
        id(i,j) = i == n ? m-j+1 : i*(m+1)+j+1
        rays = Set{Tuple{Int,Int}}()
        for i in 0:n-1
            t = 2pi*i/n
            u = t + .085*(sin(2t+.7)-sin(.7))
            g = u/2+.27
            # The height and twist hinges are at the reversal of the
            # strip. The tangent jump at the center of a twist is zero.
            h = kind === :height ? .35abs(sin(u/2)) : 0.0
            g += kind === :twist ? .08abs(sin(u/2)) :
                 kind === :weak ? .08sin(u)+.04abs(sin(u/2)) :
                 kind === :smooth ? .15cos(2u)+.1 : 0.0
            center = Point(cos(u),1.14sin(u),.02sin(3u)+h)
            axis = Point(cos(g)*cos(u),cos(g)*sin(u),sin(g))
            side = Point(-sin(g)*cos(u),-sin(g)*sin(u),cos(g))
            for j in 0:m
                v = .4*(j/m-.5)
                curve = kind === :height ? (.4v)^2*cos(g)*side : zero(center)
                push!(X,center+(.9+.13sin(3u))*v*axis+curve)
            end
            for j in (0,m)
                push!(rays,minmax(id(i,j),id(i+1,j)))
            end
            for j in 0:m-1
                a,b,c,d = id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
                isodd(i+j) ? push!(F,(a,b,c),(a,c,d)) : push!(F,(a,b,d),(b,c,d))
                i==0 && kind in (:height,:twist,:weak) && push!(rays,minmax(a,d))
            end
        end
        return X,F,rays
    end

    rng = Xoshiro(4328)
    for (n,m) in ((12,2),(23,5),(48,1)), kind in (:plain,:smooth,:height,:twist,:weak)
        X,F,expected = band(n,m,kind)
        for power in (0,-800,800)
            if power==0
                Y,G = X,F
            else
                M = Matrix(qr(randn(rng,3,3)).Q)
                b = 2randn(rng,3)
                Y = [Point(ldexp.(M*p+b,power)) for p in X]
                G = [Tuple(shuffle(rng,collect(t))) for t in shuffle(rng,F)]
            end
            a = MeshAnalysis(Y,G)
            w = ldexp(.06,power)
            s = decide(a,w)
            r = ray_segments(a,w)
            @test Set(s.edges[s.ray]) == expected
            @test Set(r.edges) == expected
            @test Set(Iterators.flatten(r.sources)) == Set(findall(s.ray))
            @test all(i -> s.decision[i] === :undecided ||
                          (s.edges[i] in expected)==(s.decision[i] === :crease),eachindex(s.edges))
            @test all(==(:undecided),s.decision[s.kind .!= :boundary])
            group = only(a.groups)
            @test count(==(:strip),group.fit) == 3n*m-n
            @test count(==(:boundary),s.kind) == 2n
            @test all(s.ray[s.kind .== :boundary])
            @test !any(decide(a,ldexp(1e5,power)).ray[s.kind .!= :boundary])
        end
    end

    # The two rims alone cannot show a change of slope inside the
    # section. Measure a hinge in its height and a smooth alternative
    # with the same end points.
    for n in (12,48,120), m in (2,4), bent in (false,true)
        X,F,rim = band(n,m,:plain)
        for i in 0:n-1,j in 0:m
            u = 2pi*i/n
            v = 0.5*(j/m-0.5)
            radius = 1+v*cos(u/2)
            h = bent ? abs(sin(u/2)) : sin(u/2)^2
            X[i*(m+1)+j+1] = Point(radius*cos(u),radius*sin(u),
                                      v*sin(u/2)+0.01*(1-16v^2)*h)
        end
        a = MeshAnalysis(X,F)
        s = decide(a,.01)
        @test Set(s.edges[s.kind .== :boundary]) == rim
        target = bent ? union(rim,Set((j,j+1) for j in 1:m)) : rim
        @test Set(s.edges[s.ray]) == target
        @test Set(ray_segments(a,.01).edges) == target
        @test all(==(:undecided),s.decision[s.kind .!= :boundary])
    end

    # Change only the center curve. The added velocity at the hinge
    # vanishes, so the normal jump due to twist is unchanged.
    for (n,m) in ((12,2),(23,5),(48,1)), kind in (:plain,:smooth,:twist,:weak)
        X,F,target = band(n,m,kind)
        for i in 0:n-1
            t = 2pi*i/n
            u = t+.085*(sin(2t+.7)-sin(.7))
            for j in 0:m
                X[i*(m+1)+j+1] += Point(.001cos(4u),0,0)
            end
        end
        for Y in (X,[Point(Float32.(x)) for x in X])
            a = MeshAnalysis(Y,F)
            s = decide(a,.06)
            @test Set(s.edges[s.ray]) == target
            @test Set(ray_segments(a,.06).edges) == target
            @test all(==(:undecided),s.decision[s.kind .!= :boundary])
            if kind in (:twist,:weak)
                # At the first station the angular rate changes at
                # both ends. Check the larger limiting normal turn.
                rate,jump = kind === :twist ? (.5,.04) : (.58,.02)
                function angle_at(v)
                    p = 1.14+.9v*cos(.27)
                    q = .06cos(.27)+.9v*rate
                    d = .9v*jump
                    return abs(atan(q+d,p)-atan(q-d,p))
                end
                @test maximum(only(a.groups).angle) ≈ max(angle_at(.2),angle_at(-.2)) rtol=.02
            end
        end
    end

    # Check the orientation double cover separately. There are two
    # copies of every edge. Their signed turns are opposites and their
    # magnitudes agree with the angle between the incident panels.
    X,F,_ = band(23,3,:height)
    group = only(MeshAnalysis(X,F).groups)
    m = group.profile.base.mesh
    @test any(a -> a[2]==MC.TWISTED,m.neighbors)
    u,ids = MC.lifted_patch(m,eachindex(m.facets))
    @test length(u.facets)==2length(F)
    @test length(u.points)==2length(X)
    @test sort(ids)==repeat(1:length(m.edges);inner=2)
    @test all(e -> e[2]>=0,u.neighbors)
    @test count(e -> e[2]==0,u.neighbors)==92
    opposite = [Int[] for _ in m.edges]
    for (f,t) in enumerate(m.facets), k in 1:3
        push!(opposite[m.facet_edges[f][k]],t[mod1(k+2,3)])
    end
    slopes = zeros(length(m.edges))
    for (j,e) in enumerate(ids)
        slopes[e] += u.turns[j]
        a,b = m.edges[e]
        x = m.points[a]
        v = m.points[b]-x
        p,q = u.edges[j]
        @test Set([u.points[p],u.points[q]])==Set(m.points[[a,b]])
        length(opposite[e])==2 || continue
        left,right = [normalize(cross(v,m.points[d]-x)) for d in opposite[e]]
        turn = atan(norm(cross(left,right)),-dot(left,right))
        @test abs(u.turns[j]) ≈ turn atol=2e-13
    end
    @test maximum(abs,slopes)<2e-13

    # With a missing interior triangle the boundary is no longer
    # a single cycle. No strip model may fill in the missing facet.
    X,F,_ = band(32,5,:plain)
    deleteat!(F,5)
    a = MeshAnalysis(X,F)
    s = decide(a,.1)
    @test count(==(:boundary),s.kind)==67
    @test all(s.ray[s.kind .== :boundary])
    @test all(==(:undecided),s.decision[s.kind .!= :boundary])
    @test any(==(:lifted),only(a.groups).fit)
    @test !any(==(:strip),only(a.groups).fit)
    @test s.ray == (s.kind .== :boundary)
    @test Set(ray_segments(a,.1).edges) == Set(s.edges[s.kind .== :boundary])

    # With the same edge count a slit between disconnected panels can
    # overlap in projection. Only an entire circuit facing away from
    # its center supplies the independent evidence of an aperture.
    for flat in (true,false), remove in ([5],[5,6],[5,17],collect(5:8),[5,6,17,18,29,30,41,42])
        n,m = 32,6
        X,F,_ = band(n,m,:plain)
        if flat
            resize!(F,length(F)-2m)
            for i in 0:n-1,j in 0:m
                X[i*(m+1)+j+1] = Point(6i/n,.4*j/m,0)
            end
        end
        deleteat!(F,8m .+ remove)
        incidences = Dict{Tuple{Int,Int},Int}()
        for t in F, i in 1:3
            e = minmax(t[i],t[mod1(i+1,3)])
            incidences[e] = get(incidences,e,0)+1
        end
        rim = Set(e for (e,k) in incidences if k==1)
        for power in (-641,0,721)
            M = Matrix(qr(randn(rng,3,3)).Q)
            b = 2randn(rng,3)
            Y = [Point(ldexp.(M*p+b,power)) for p in X]
            G = [Tuple(shuffle(rng,collect(t))) for t in shuffle(rng,F)]
            a = MeshAnalysis(Y,G)
            wave = ldexp(.01,power)
            s = decide(a,wave)
            r = ray_segments(a,wave)
            @test Set(s.edges[s.kind .== :boundary]) == rim
            @test Set(s.edges[s.ray]) == rim
            @test Set(r.edges) == rim
            @test Set(Iterators.flatten(r.sources)) == Set(findall(s.ray))
            @test all(i -> s.decision[i] === :undecided ||
                      (s.edges[i] in rim)==(s.decision[i] === :crease),eachindex(s.edges))
            @test s.ray==decide(a,wave).ray
        end
    end

    # Holes away from a fold expose real edges. They do not remove
    # the transverse sections that witness the fold at the other end.
    # Count the boundary from face incidences, independently of sewing.
    for (n,m) in ((16,5),(32,8),(57,5)), shape in (:plain,:smooth,:height,:twist,:weak)
        X,F,expected = band(n,m,shape)
        for holes in ((1,), (2,), (4,), (1,2))
            G = copy(F)
            cuts = Int[]
            for (i,h) in enumerate(holes)
                first = (i*n÷3)*2m+3
                append!(cuts,first:first+h-1)
            end
            deleteat!(G,cuts)
            counts = Dict{Tuple{Int,Int},Int}()
            for face in G, j in 1:3
                side = minmax(face[j],face[mod1(j+1,3)])
                counts[side] = get(counts,side,0)+1
            end
            boundary = Set(e for (e,k) in counts if k==1)
            target = union(boundary,expected)
            @test length(boundary)==2n+sum(2+h for h in holes)
            @test length(target)-length(boundary)==(shape in (:plain,:smooth) ? 0 : m)
            for power in (0,-670,670)
                if power==0
                    Y,H = X,G
                else
                    M = Matrix(qr(randn(rng,3,3)).Q)
                    b = 2randn(rng,3)
                    Y = [Point(ldexp.(M*p+b,power)) for p in X]
                    H = [Tuple(shuffle(rng,collect(f))) for f in shuffle(rng,G)]
                end
                a = MeshAnalysis(Y,H)
                w = ldexp(.06,power)
                s = decide(a,w)
                g = only(a.groups)
                @test any(==(:lifted),g.fit)
                @test !any(==(:strip),g.fit)
                @test all(==(:undecided),s.decision[s.kind .!= :boundary])
                @test Set(s.edges[s.kind .== :boundary])==boundary
                @test Set(s.edges[s.ray])==target
                @test Set(ray_segments(a,w).edges)==target
                @test !any(decide(a,ldexp(1e5,power)).ray[s.kind .!= :boundary])
            end
        end
    end
end
