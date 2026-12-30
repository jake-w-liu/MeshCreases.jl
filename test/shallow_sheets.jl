@testset "Shallow sheets" begin
    S = MeshCreases.SheetModels
    function grid(z; nx=3, ny=6, turn=0, scale=1., alternating=true)
        si,co = sincosd(turn)
        X = [scale*SVector(co*x-si*y,si*x+co*y,z(x,y)) for y in -ny:ny for x in -nx:nx]
        w = 2nx+1
        F = NTuple{3,Int}[]
        for j in 0:2ny-1, i in 0:2nx-1
            a = 1+i+j*w
            b,c,d = a+1,a+1+w,a+w
            append!(F,alternating && iseven(i) ? ((a,b,d),(b,c,d)) : ((a,b,c),(a,c,d)))
        end
        return X,F,collect(nx+1:w:length(X))
    end

    @testset "A smooth surface and a sharp one round to the same points" begin
        # The quartic has the value and first two derivatives of |x|/2
        # at either end. Only x = 0 samples its interior.
        w = 1/64
        height(x) = abs(x)>=w ? .005abs(x) : .01w*(3+6(x/w)^2-(x/w)^4)/16
        sharp,_,_ = grid((x,y) -> round(.005abs(x),digits=4))
        smooth,_,_ = grid((x,y) -> round(height(x),digits=4))
        @test 0 < height(0) < .00005
        @test sharp==smooth
        for rough in (false,true), rounded in (false,true)
            function z(x,y)
                h = height(x) + (rough ? .0001*cos(5.1x)*cos(2.3y) : 0.)
                return rounded ? round(h,digits=4) : h
            end
            P,F,line = grid(z)
            wave = maximum(norm(p-q) for p in P for q in P)/20
            a = MeshAnalysis(P,F)
            b = Evidence(P,F)
            c = ProfileEvidence(b)
            for (m,s) in ((a,decide(a,wave)),(b,decide(b,wave)),(c,decide(c,wave)))
                ids = findall(e -> all(in(line),e),s.edges)
                labels = m===a ? s.decision : decisions(s)
                @test length(ids)==12
                @test all(==(:undecided),labels[ids])
                @test all(!=(:none),s.reason[ids])
                if rounded && !rough
                    rays = m===b ? s.label.===:crease : s.ray
                    @test all(rays[ids])
                end
            end
        end
    end

    @testset "A supported fold needs a complete path" begin
        z(x,y) = round(.005abs(x)+.0001*cos(5.1x)*cos(2.3y),digits=4)
        P,F,line = grid(z)
        wave = maximum(norm(p-q) for p in P for q in P)/8
        a = MeshAnalysis(P,F)
        g = only(a.groups)
        s = decide(a,wave)
        idx = findall(e -> all(in(line),e),s.edges)
        @test length(idx)==12
        @test length(g.sheet.line)==12
        @test all(s.ray[idx])
        @test all(==(:undecided),s.decision[idx])

        # An isolated proposal to suppress part of this line has
        # support for a fold on either side. Two consecutive votes
        # for a smooth shoulder can corroborate each other.
        m = g.profile.base.mesh
        edges = collect(g.sheet.line)
        firstedge = first(edges)
        other = first(e for e in edges if e!=firstedge &&
                      !isdisjoint(m.edges[e],m.edges[firstedge]))
        state = (;ray=trues(length(m.edges)))
        adjacent = MeshCreases.SurfaceModels.incident(m)
        input = g.sheet.input
        @test !S.supported_drop(firstedge,m,adjacent,BitSet([firstedge]),state,input,cospi(1/6))
        pair = BitSet([firstedge,other])
        @test all(e -> S.supported_drop(e,m,adjacent,pair,state,input,cospi(1/6)),pair)
    end

    @testset "An arbitrary basis in the tangent plane" begin
        for turn in (0,15,30,45,90), scale in (1.,1024.)
            X,F,line = grid((x,y)->.01*(1-2abs(x)/3);ny=3,turn,scale,alternating=false)
            a = MeshAnalysis(X,F)
            s = decide(a,.55scale)
            ids = findall(e -> all(in(line),e),s.edges)
            @test length(ids)==6
            @test all(s.ray[ids])
            @test all(==(:undecided),s.decision[ids])
            @test all(==(:facets),s.reason[ids])
            g = only(a.groups)
            d,k = g.sheet.competitor
            wave = MeshCreases.working_wave(g.profile.base,ldexp(.55scale,g.power))
            @test d/wave ≈ .01/.55 atol=1.e-7
            @test k*wave ≈ .24*.55 atol=1.e-6
        end
    end

    @testset "A single graph with no overlapping projections" begin
        X,F,_ = grid((x,y)->abs(x)*.005)
        m = Evidence(X,F).mesh
        @test !isnothing(S.chart(m))
        @test isnothing(S.chart(Evidence(X,F[setdiff(eachindex(F),[42,43])]).mesh))
        a = [SVector{3,Float64}(x,y,0) for (x,y) in ((0,0),(1,0),(2,0),(2,2),(1,2),(0,2))]
        @test S.simple_border(a,1:6)
        @test !S.simple_border(a,[1,4,2,3,5,6])
        @test !S.simple_border(a,[1,3,2,4,5,6])
        # A nearby sample need not share an edge. The height bump
        # beneath this sample would overlap a non-neighbour's bump.
        Y,r = S.chart(m)
        u = first(i for i in 2:length(Y) if all(e -> !(1 in e && i in e),m.edges))
        Y[u] = Y[1]+SVector(1.e-5,0.,0.)
        @test isnothing(S.smooth_competitor(m,Y,r,pi/3))
    end

    @testset "Smooth shoulders on a bent sheet" begin
        for k in (0.,-.04,.04), mode in (:raw,:rounded,:noisy,:both)
            function bent(x,y)
                t = abs(x)>=.5 ? abs(x)/2 : (3+24x^2-16x^4)/32
                z = .01*(t+k*x^2)
                mode in (:noisy,:both) && (z+=.0001*cos(5.1x)*cos(2.3y))
                return mode in (:rounded,:both) ? round(z,digits=4) : z
            end
            X,F,_ = grid(bent)
            E = Evidence(X,F)
            chart = S.sheet_data(E)
            @test !isnothing(chart)
            @test isempty(S.fold(chart.X,S.connectivity(E.mesh)))
        end
        # Compare all four bending energies on the same points.
        for mode in (:round,:sharp,:quadratic,:flat)
            B = [(x,y) for x in -3:3 for y in -2:2]
            H = zeros(length(B),3)
            for (i,(x,y)) in enumerate(B)
                ridge = mode===:round ? S.shoulder(x,1.) : mode===:sharp ? abs(x)/2 :
                        mode===:quadratic ? x*x : 0.
                H[i,:] .= (x,y,.02ridge)
            end
            @test S.smoother_wall(S.shoulder_fit(H)) == (mode===:round)
            H[1,:] .= H[2,:]
            @test isnothing(S.shoulder_fit(H))
        end
    end

    @testset "A smooth wall sampled with height errors" begin
        # Every pair of adjacent panels turns. On the generating
        # wall the interior sides are all seams. The graph test can
        # cost correct marks without changing the binary guesses.
        P,F,_ = grid((x,y) -> -.024hypot(x-.3,.25)+sin(2x+3y+x*y/4)/128; nx=5,ny=5)
        E = Evidence(P,F)
        inside = [i for (i,k) in E.parts if MC.is_inner(E.mesh,k)]
        @test length(inside)==280
        @test all(abs(E.mesh.turns[k])>1e-5 for (_,k) in E.parts if MC.is_inner(E.mesh,k))
        for (wave,marked,covered) in ((3.,31,true),(10.,155,false))
            old = MC.local_decision(E,wave,0.)
            current = decide(E,wave)
            ids = findall(old.proven .& (old.label .=== :seam))
            @test length(ids)==marked
            @test issubset(ids,inside)
            @test count(old.proven)==marked+40
            @test sheet_alternative(E,wave;model=:tangents).automatic==covered
            expected = deepcopy(old)
            if covered
                expected.proven[ids] .= false
                expected.reason[ids] .= :facets
            end
            @test all(isequal(getfield(expected,k),getfield(current,k))
                      for k in fieldnames(typeof(old)))
        end
    end
end

@testset "Directional and combined bending on a sheet" begin
    # At the top of a rotationally symmetric bump both principal
    # curvatures have magnitude 6 * height / radius². The spacing
    # across the fold is 1/5. The spacing along it is 1/4.
    slope = tand(.5)
    limit = deg2rad(1) * 2pi * sqrt(8.)
    h = slope/2
    k = 6h/.1^2
    for scale in (1.,16.), sign in (-1,1)
        body = sheet((x,y) -> sign*slope*abs(x), [-1,0,1],[5,5],8)
        E = Evidence([scale*p for p in body.points],body.triangles)
        w = limit/1.05
        result = sheet_alternative(E,w*scale)
        @test result.height ≈ h/w rtol=1.e-6
        @test result.principal ≈ k*w rtol=1.e-6
        @test result.combined ≈ hypot(k*w,k*w) rtol=1.e-6
        @test result.directional && !result.automatic
        @test sheet_alternative(E,.6limit*scale).automatic
        @test !sheet_alternative(E,.25limit*scale).directional
        @test !sheet_alternative(E,1.2limit*scale).directional
        @test_throws ArgumentError sheet_alternative(E,0.)
    end
    X = [(0.,0.,0.),(1.,0.,0.),(0.,1.,0.)]
    @test isnothing(sheet_alternative(Evidence(X,[(1,2,3)]),1.))
end

@testset "C¹,¹ extension with a strict margin" begin
    S = MeshCreases.SheetModels
    # The closest two samples in projection need not share a side.
    chain = (;edges=[(1,2),(2,3),(3,4)])
    X = [SVector(-1.,0.,0.),SVector(0.,0.,.125),SVector(1.,0.,.25),
         SVector(-1+1/1024,0.,.25)]
    g = fill(SVector(0.,0.),4)
    @test maximum(S.pair_bound(X[i],X[j],g[i],g[j]) for (i,j) in chain.edges)<1
    @test S.gradient_bound(chain,X,g,0.)>2^20
    X[4] = SVector(-1.,0.,.25)
    @test isinf(S.gradient_bound(chain,X,g,0.))

    # Both signs of z = (x²+y²)/2 attain the error bound at
    # the center of an equilateral triangle of side one.
    tri = (;edges=[(1,2),(2,3),(3,1)])
    for sign in (-1,1)
        Z = [SVector(0.,0.,0.),SVector(1.,0.,sign/2),SVector(.5,sqrt(.75),sign/2)]
        G = [sign*S.project(z) for z in Z]
        K = S.gradient_bound(tri,Z,G,1.)
        @test 1 < K < 1+1.e-7
        slope2,height = S.triangle_bounds(tri,Z,G,K)
        @test 0 <= slope2 < 1.e-7
        @test 1/6 <= height < 1/6+1.e-7
    end

    # The search distance for omitted pairs must also work when
    # the gradient varies and the worst pair is a nonneighbor.
    rng = Xoshiro(7331)
    for n in (511,513,1200)
        Y = [rand(rng,Point) for _ in 1:n]
        G = [rand(rng,SVector{2,Float64}) for _ in Y]
        m = (;edges=[(i-1,i) for i in 2:n])
        oracle = maximum(S.pair_bound(Y[i],Y[j],G[i],G[j]) for j in 2:n for i in 1:j-1)
        @test S.gradient_bound(m,Y,G,maximum(norm,G)) ≈ oracle rtol=1.e-12
    end

    # A nearly flat graph can put every pair in range, above the
    # initial budget. The bound must remain valid on a rotated grid.
    Y = [SVector(i/48,j/48,.02*(i^2+j^2)/48^2) for j in -33:32 for i in -33:32]
    G = [.04S.project(y) for y in Y]
    m = (;edges=[(i-1,i) for i in 2:length(Y)])
    bounds = Float64[]
    @test length(Y)*(length(Y)-1)÷2 > (1<<23)+128length(Y)
    @test isnothing(S.nearby_pairs(Y,G,2.,0.,1))
    for turn in (0,37)
        co,si = cosd(turn),sind(turn)
        R = @SMatrix [co -si 0.; si co 0.; 0. 0. 1.]
        V = [R*y for y in Y]
        H = [.04S.project(v) for v in V]
        push!(bounds,S.gradient_bound(m,V,H,maximum(norm,H)))
    end
    @test .04 < bounds[1] < 1
    @test bounds[1] ≈ bounds[2] rtol=1.e-10
end

@testset "Multiple folds and grooves between sample rows" begin
    S = MeshCreases.SheetModels
    function panel(z; n=8, m=8, jitter=true)
        rng = Xoshiro(9233)
        id(i,j) = (j+m)*(2n+1)+i+n+1
        P = Point[]
        for j in -m:m, i in -n:n
            x = i + (jitter && i ∉ (-n,-2,2,n) ? rand(rng)*.26-.13 : 0)
            y = j + (jitter && j ∉ (-m,-2,0,1,m) ? rand(rng)*.26-.13 : 0)
            push!(P,Point(x+.17y,y,z(x,y)))
        end
        F = NTuple{3,Int}[]
        for j in -m:m-1, i in -n:n-1
            a,b,c,d = id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            append!(F,rand(rng,Bool) ? ((a,b,d),(b,c,d)) : ((a,b,c),(a,c,d)))
        end
        return P,F
    end

    crossfold(x,y) = .004abs(y)-.003abs(x-2)
    three(x,y) = crossfold(x,y)+.006abs(x+2)
    gap(x,y) = .004abs(y)+.003abs(x-2)*clamp(abs(y)-1,0,1)
    rounded(x,y) = .004abs(y)-.006S.shoulder(x-2,.24)
    both(x,y) = .008S.shoulder(y,.1)-.006S.shoulder(x-2,.24)
    mild(x,y) = crossfold(x,y)+1.e-5*cos(2.13x)*cos(5.14y)
    skewed(x,y) = .008S.shoulder(y-.04,.25)-.006S.shoulder(x-2+.1,.38)
    solitary(x,y) = .008S.shoulder(y-.08,.25)
    shifted(x,y) = .004abs(y+.08)
    for (z,expected) in ((crossfold,(0,16,16)),(three,(16,16,16)),(gap,(0,0,0)),
                         (rounded,(0,0,16)),(both,(0,0,0)),(mild,(0,16,16)),
                         (skewed,(0,0,0)),(solitary,(0,0,0)),(shifted,(0,0,0)))
        P,F = panel(z)
        for moved in (false,true)
            if moved
                P = [Point(14.,3.,1.)+4Point(q[3],q[1],q[2]) for q in reverse(P)]
                F = [map(i->length(P)+1-i,reverse(f)) for f in reverse(F)]
            end
            function rows(v)
                x,y = moved ? ((P[v][2]-3)/4,(P[v][3]-1)/4) : (P[v][1],P[v][2])
                return (x-.17y+2,x-.17y-2,y)
            end
            E = Evidence(P,F)
            chart = S.sheet_data(E)
            @test !isnothing(chart)
            topology = S.connectivity(E.mesh)
            curves = BitSet[]
            L = S.fold(chart.X,topology,S.path_charts(chart.X,topology),curves)
            tracks = (z===both || z===skewed) ? 2 : (z===rounded || z===solitary) ? 1 : 0
            @test length(curves)==tracks
            @test all(t->length(t)==16,curves)
            ids = [E.edges[chart.input[k]] for k in L]
            @test length(L)==sum(expected)
            @test ntuple(j->count(e->all(i->abs(rows(i)[j])<1.e-7,e),ids),3)==expected
            if z===crossfold || tracks>0 || z===shifted
                s = analyze_edges(P,F,moved ? 5.25 : 1.3125)
                picked = Set(minmax(e...) for (k,e) in pairs(s.edges) if s.ray[k] && s.kind[k]!==:boundary)
                if z===shifted
                    @test length(picked)==16
                    @test all(e->all(i->abs(rows(i)[3])<1.e-7,e),picked)
                else
                    @test picked==Set(minmax(e...) for e in ids)
                end
                @test all(i->!s.ray[i] || s.kind[i]===:boundary || s.decision[i]===:undecided,eachindex(s.edges))
            end
        end
    end

    # A short rounded interval can leave the full-row jump almost
    # unchanged. Only its own line should fail the continuity check.
    function varying(x,y)
        width = .25max(1-(x/3)^2,0)^3
        return .008S.shoulder(y,width)-.003abs(x-2)
    end
    for (surface,wanted) in ((varying,(true,false)),(crossfold,(false,false)),
                             (rounded,(false,true)),(both,(true,true)))
        P,F = panel(surface)
        E = Evidence(P,F)
        X = S.sheet_data(E).X
        charts = S.path_charts(X,S.connectivity(E.mesh))
        # Match the two physical lines using the input coordinates.
        ids = [only(i for (i,c) in pairs(charts) if all(k->abs(f(P[k]))<1.e-8,c.line))
               for f in (p->p[2], p->p[1]-.17p[2]-2)]
        x,y,z = ntuple(k->[a[k] for a in X],3)
        B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
        for order in (ids,reverse(ids))
            fit = S.extrapolate(charts,order,B,z)
            @test !isnothing(fit)
            @test ntuple(i -> S.interrupted(fit,i,z),2)==(order==ids ? wanted : reverse(wanted))
            if surface===both
                @test Set(S.rounded_paths(fit,z))==Set(ids)
                # Disturb only the crossing. Neither extrapolation nor
                # either width sees that height during estimation.
                faulty = copy(z)
                hit = only(intersect(charts[ids[1]].line,charts[ids[2]].line))
                faulty[hit] += 1.e-5
                @test isnothing(S.rounded_paths(S.extrapolate(charts,order,B,faulty),faulty))
            elseif surface===varying
                @test isnothing(S.rounded_paths(fit,z))
            end
        end
    end

    # The center formula alone overestimates the width when
    # the sampling line misses the intersection of the branches.
    for offsets in (zeros(7),fill(-.5,7),fill(1.5,7),collect(-1.5:.5:1.5))
        mean_lift = sum(t -> (9+2t^2-t^4/27)/16,offsets)/length(offsets)
        @test S.shoulder_width(offsets,mean_lift,5.) ≈ 3.
        @test isnothing(S.shoulder_width(offsets,mean_lift,1.5))
        @test isnothing(S.shoulder_width(offsets,0.,5.))
    end
    @test isnothing(S.shoulder_width([1.],.5,4.))
    @test isnothing(S.shoulder_width([0.],3/16,1.))

    # A narrow smooth shoulder has a genuine nonzero turn in the
    # triangles. The original local method marks 48 such sides.
    shoulder(x,y) = -.011S.shoulder(y+2,.025/8)+.008S.shoulder(y-1,.18/8)+.008S.shoulder(x,1.25/8)
    P,F = panel(shoulder;n=12,jitter=false)
    E = Evidence(P,F)
    w = 1.3125
    base = MC.local_decision(E,w,0.)
    @test count(i->base.proven[i] && base.label[i]===:crease,eachindex(base.edges))==48+80
    @test !sheet_alternative(E,w).automatic
    @test sheet_alternative(E,w; model=:tangents).automatic
    @test_throws ArgumentError sheet_alternative(E,w; model=:other)
    for a in (E,ProfileEvidence(E),MeshAnalysis(P,F))
        r = decide(a,w)
        @test count(==(:crease),decisions(r))==80
    end

    # The flat sheet and the shallow groove have identical vertices.
    # Even a long straight row on this sheet cannot prove a seam.
    P,F = panel((x,y)->0.)
    R,T = panel((x,y)->.004abs(y)*max(1-4y^2,0)^3)
    @test P==R && F==T
    for a in (Evidence(P,F),ProfileEvidence(P,F),MeshAnalysis(P,F))
        r = decide(a,w)
        ids = findall(e->all(i->iszero(P[i][2]),e),r.edges)
        @test length(ids)==16
        @test all(==(:undecided),decisions(r)[ids])
        @test all(==(:facets),r.reason[ids])
        @test count(==(:seam),decisions(r))>0
    end
end
