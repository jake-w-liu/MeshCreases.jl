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
