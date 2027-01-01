@testset "A twisting crease on an irregular sheet" begin
    S = MeshCreases.SheetModels

    # A shear changes the along-track coordinate away from the
    # crease. The jump reverses at y/m = -0.15. At a single zero
    # every incident segment still contains a nonzero jump.
    function twisted_panel(shape,trial)
        n,m = 6+trial%3,8+trial%4
        rng = Xoshiro(733+trial)
        id(i,j) = (j+m)*(2n+1)+i+n+1
        P = SVector{3,Float64}[]
        for j in -m:m, i in -n:n
            x = i+(abs(i) in (n,0) ? 0. : .5rand(rng)-.25)
            y = j+(abs(j)==m ? 0. : .4rand(rng)-.2)
            t = y/m
            jump = .02*(t+.15)
            q = abs(x)
            if shape===:rounded
                width = 1.25
                r = min(1.,q/width)^2
                q = max(q,width)*(3+r*(6-r))/8
            elseif shape in (:contact,:narrow)
                # A C² splice that touches the fold at x = 0.
                width = shape===:contact ? 1.5 : .5
                if q<width
                    r = (q/width)^2
                    q = width*r*(15+r*(-10+3r))/8
                end
            elseif shape===:interrupted
                h = clamp((abs(t)-1/3)*3,0.,1.)
                jump *= h^3*(10+h*(-15+6h))
            end
            z = .00025*(x*y+y*y/3-x*x/4)+q*jump/2
            push!(P,SVector(x+.13y,y,z))
        end
        F = NTuple{3,Int}[]
        for j in -m:m-1, i in -n:n-1
            a,b,c,d = id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            append!(F,rand(rng,Bool) ? ((a,b,d),(b,c,d)) : ((a,b,c),(a,c,d)))
        end
        return P,F,Set((id(0,j),id(0,j+1)) for j in -m:m-1)
    end

    R = (@SMatrix [2. -2. 1.; 1. 2. 2.; -2. -1. 2.])/3
    for trial in 1:4
        P,F,L = twisted_panel(:sharp,trial)
        @test (P,F,L)==twisted_panel(:narrow,trial)
        for moved in (false,true)
            Y = moved ? [4R*p+SVector(13.,-5.,10.) for p in P] : P
            faces = moved ? reverse(reverse.(F)) : F
            a = MeshAnalysis(Y,faces)
            g = only(a.groups)
            @test length(g.sheet.twists)==1
            w = moved ? 8. : 2.
            s = decide(a,w)
            side = findall(e->minmax(e...) in L,s.edges)
            @test length(side)==length(L)
            @test all(s.ray[side])
            @test all(==(:undecided),s.decision[side])

            # Remove just this proposal. Every new ray must lie
            # on the physical track. No mark or reason can change.
            previous = deepcopy(a)
            empty!(only(previous.groups).sheet.twists)
            b = decide(previous,w)
            added = findall(s.ray .& .!b.ray)
            @test !isempty(added) && issubset(added,side)
            @test all(s.ray[b.ray])
            @test s.decision==b.decision && s.reason==b.reason

            # A competing interpretation on even one of the missing
            # segments prevents adding any part of this track.
            idx = only(i for (e,i) in g.mapping if e==first(added))
            k = only(findall(==(idx),g.sheet.input))
            @test k in only(g.sheet.twists)
            g.alternative[k] = true
            @test !any(decide(a,w).ray[added])
        end
    end
    for shape in (:rounded,:contact,:interrupted)
        P,F,L = twisted_panel(shape,1)
        a = MeshAnalysis(P,F)
        @test isempty(only(a.groups).sheet.twists)
    end

    # Every off-track vertex lies midway between two stations.
    # A gap must still interrupt the track, also after reversal.
    stations = collect(-1.:.125:1.)
    for offset in (0.,-1.e-5,1.e-5), direction in (-1,1)
        half = stations[1:end-1] .+ .0625 .+ offset
        x = vcat(zeros(length(stations)),repeat([-2.,-1.,1.,2.],length(half)))
        t = direction .* vcat(stations,repeat(half,inner=4))
        A = hcat(ones(length(t)),x,t,abs.(x)/2,t.*abs.(x)/2)
        for gap in (false,true)
            z = .02A[:,end]
            gap && (z[abs.(t).<.35].=0)
            fit = S.regression(A,z)
            @test S.unbroken_twist(A,z,4,t,collect(eachindex(stations)),fit,1)==!gap
        end
    end

    # Fitting each branch separately can suggest close endpoints
    # even when the two slopes become equal at different heights.
    for shear in (-.5,0.,.5), gap in (0.,.0002)
        x = repeat([-3.,-2.,-1.,1.,2.,3.],17)
        t = repeat(collect(-1.:.125:1.),inner=6)
        A = hcat(ones(length(t)),x,t,abs.(x)/2,t.*abs.(x)/2,
                 x.*abs.(x)/2,sign.(x),t.*sign.(x))
        z = .01 .* abs.(x) .* (t .+ shear.*x)+gap*sign.(x)
        # With only the two inner distances, x*abs(x)/2 equals
        # 1.5x - sign(x). A step and a shear cannot be separated.
        inner = abs.(x).<=2
        @test isnothing(S.regression(A[inner,:],z[inner]))
        fit = S.regression(A,z)
        @test fit.coef[4:8] ≈ [0.,.02,.02shear,gap,0.] atol=1.e-13
        @test S.meeting_at_reversal(fit,4,1.,length(t))==iszero(gap)
    end
end

@testset "A fan whose outer vertices follow the same path" begin
    S = MeshCreases.SheetModels
    function track_fan()
        s=[-1.,-.99,-.98,-.965,-.9,.9,.965,.98,.99,1.]
        x=[.00359,.00169,.00024,-.0012,-.00432,-.00432,-.0012,.00024,.00169,.00359]
        a=collect(zip(s,x))
        F=[(1,i,i+1) for i in 2:9]
        function layer(prev,r,stations)
            start=length(a)+1
            append!(a,[(q,r) for q in stations])
            for j in 0:length(stations)-2
                i=prev+j
                k=start+j
                push!(F,(i,i+1,k),(k,i+1,k+1))
            end
            return start
        end
        start=layer(1,-.25,s)
        for k in 0:4
            start=layer(start,-.34-.09k,range(-1.,1.,length=10))
        end
        start=length(a)+1
        append!(a,[(q,.25) for q in range(-1.,1.,length=11)])
        push!(F,(1,10,start+5))
        append!(F,[(1,start+j,start+j+1) for j in 0:4])
        append!(F,[(10,start+j,start+j+1) for j in 5:9])
        for k in 0:4
            start=layer(start,.34+.09k,range(-1.,1.,length=11))
        end
        function shift(t)
            b=searchsortedfirst(s,t)
            s[b]==t && return x[b]
            return x[b-1]+(x[b]-x[b-1])*(t-s[b-1])/(s[b]-s[b-1])
        end
        z=[.01q*abs(r-shift(q)) for (q,r) in a]
        C=hcat(ones(length(z)),first.(a),last.(a))
        z .-= C*(C\z)
        P=[SVector(q,r,u) for ((q,r),u) in zip(a,z)]
        for (l,(i,k,h)) in enumerate(F)
            if cross(P[k]-P[i],P[h]-P[i])[3]<0
                F[l]=reverse(F[l])
            end
        end
        return P,F
    end

    # One of the two opposite vertices belongs to the path on
    # all nine segments. Flipping the transverse axis can reverse
    # the empty side. Neither orientation supports a twist.
    P,F = track_fan()
    for i in (1.,-1.), j in (1.,-1.), k in (1.,-1.)
        V = [p .* SVector(i,j,k) for p in P]
        T = i*j<0 ? reverse.(F) : F
        E = Evidence(V,T)
        topo = S.connectivity(E.mesh)
        X = first(S.chart(E.mesh))
        charts = S.path_charts(X,topo)
        fan = only(c for c in charts if Set(c.line)==Set(1:10))
        @test isnothing(S.contact_width(topo,S.track_distance(fan)))
        a = MeshAnalysis(V,T)
        @test isempty(only(a.groups).sheet.twists)
        for w in (.1,.01)
            @test length(decide(a,w).edges)==length(E.mesh.edges)
        end
    end
end

@testset "Two descriptions of a narrow wall" begin
    MC = MeshCreases
    P = [SVector(0.,0.,0.),SVector(1.,0.,0.),SVector(0.,1.,0.),SVector(0.,0.,1.)]
    F = [(1,3,2),(1,2,4),(1,4,3),(2,3,4)]
    m = Evidence(P,F).mesh
    settings = Settings(straight=.75)
    walls = MC.Walls(m,falses(length(m.edges)),settings)
    edge = 1
    turn = m.turns[edge]
    row(bend,k) = MC.FirstRow(bend,abs(bend),1.,false,0.,0.,k,1)
    for k in (2,3)
        walls.rows[k] = (row(0.,0),row(0.,0))
    end
    # Both faces meet the one-cell condition. Each reading and
    # its full uncertainty interval must survive a side exchange.
    u,v = row(.1turn,2),row(.2turn,3)
    walls.rows[edge] = (u,v)
    r = MC.remaining_turn(walls,edge)
    walls.rows[edge] = (v,u)
    @test MC.remaining_turn(walls,edge)==r
    @test r.excess ≈ .85turn
    @test r.least ≈ abs(.8turn)
    for t in (u,v)
        @test abs(turn-t.mean-r.excess)+settings.crease_part*abs(t.mean) <= r.error
    end

    # The input triangle heights define the unit of distance.
    # At zero, a ratio of two tiny residuals has no significance.
    f,g = m.neighbors[edge]
    h = (m.heights[f][MC.side_of(m,f,edge)]+m.heights[g][MC.side_of(m,g,edge)])/2
    for flipped in (false,true), (x,y,allowed) in
        ((0.,0.,true),(1.e-17,1.e-19,true),(.3,.1,true),(.5,.1,false),
         (4.e-8,1.e-8,true),(5.e-8,1.e-8,false),(2.e-9,0.,false))
        sides = (MC.CLOSED,MC.NO_ROW)
        distances = (h*x,h*y)
        walls.rows[edge] = flipped ? reverse(sides) : sides
        view = MC.WallView(.1turn,0.,0.,flipped ? reverse(distances) : distances,0.,0.,15,0.)
        walls.views[edge] = (view,MC.NO_VIEW,MC.NO_VIEW)
        @test MC.remaining_turn(walls,edge).excess ≈ (allowed ? .1turn : turn)
    end
end

@testset "Wall offsets on either side of the distance margin" begin
    # The common edge has opposite heights 2L and 4L. The distance
    # allowance is therefore 3L times the angular tie, including
    # when neither offset is close to zero.
    M = MeshCreases
    for L in (2.0^-30,1.,2.0^30)
        P = [SVector(0.,0.,0.),SVector(L,0.,0.),SVector(0.,2L,0.),SVector(0.,0.,4L)]
        F = [(1,3,2),(1,2,4),(1,4,3),(2,3,4)]
        m = Evidence(P,F).mesh
        e = only(i for (i,edge) in pairs(m.edges) if minmax(edge...)==(1,2))
        walls = M.Walls(m,falses(length(m.edges)),Settings())
        @test extrema(map(f -> M.height_over(m,f,e),m.neighbors[e])) == (2L,4L)
        b = L/32
        boundary = 4b+1.e-9*(3L)
        for reverse_order in (false,true)
            walls.rows[e] = reverse_order ? (M.NO_ROW,M.CLOSED) : (M.CLOSED,M.NO_ROW)
            for (a,usable) in ((prevfloat(boundary),true),(boundary,true),(nextfloat(boundary),false))
                d = reverse_order ? (b,a) : (a,b)
                v = M.WallView(.125,0.,0.,d,0.,0.,15,0.)
                walls.views[e] = (v,M.NO_VIEW,M.NO_VIEW)
                @test isequal(M.remaining_turn(walls,e).excess,usable ? v.excess : m.turns[e])
            end
        end
    end
end

@testset "The maximum over one triangle" begin
    S = MeshCreases.SheetModels
    @test S.barycentric_maximum(-3.,-2.,-1.) == 0.
    @test S.barycentric_maximum(1.,1.,1.) == 1/3
    @test S.barycentric_maximum(2.,1.,1.) == .5
    @test S.barycentric_maximum(1.,-2.,3.) == .75
    # The maximum of a yz + b zx + c xy is inside for sides
    # 3, 4 and 5 and on the longest edge when a ≥ b + c.
    for (a,b,c) in ((3.,4.,5.),(4.,5.,3.),(5.,3.,4.))
        @test S.barycentric_maximum(a,b,c) ≈ 15/11
    end
    # The right triangle has its largest quadratic interpolation
    # error halfway along the hypotenuse. Neither leg is that long.
    tri = (;edges=[(1,2),(2,3),(3,1)],facet_edges=[(1,2,3)])
    for sign in (-1,1)
        X = [SVector(0.,0.,0.),SVector(1.,0.,.5sign),SVector(0.,1.,.5sign)]
        G = [sign*S.project(x) for x in X]
        slope2,height = S.triangle_bounds(tri,X,G,1.)
        @test slope2 == 0.
        @test height == .25
    end
end

@testset "A crease that fades into a curved sheet" begin
    # The height has a transverse slope jump along x=-24 above
    # and below the middle band. On the end interval the jump
    # decays to zero at one vertex. A seam mark there is false.
    function panel(x,y)
        u,v = x/96,y/72
        bed = (8u*v+3u^2-4v^2+u*v^2-u^3*v+u^4)/64
        t = clamp(4abs(v)-2,0.,1.)
        lift = abs(x+24)*(4+20v)*t^3*(10-15t+6t^2)/2048
        return SVector(x+y/4,y,bed+lift)
    end
    id(i,j) = i+1+17j
    P = [panel(12.0i,12.0j) for j in -6:6 for i in -8:8]
    for pattern in (0,1,2)
        F = NTuple{3,Int}[]
        for j in 0:11,i in 0:15
            a,b,c,d = id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            append!(F,pattern==0 || (pattern==1 && isodd(i+j)) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        E = Evidence(P,F)
        w = 9.5
        graph = sheet_alternative(E,w; model=:tangents)
        @test graph.automatic
        for method in (E,ProfileEvidence(E))
            s = decide(method,w)
            d = decisions(s)
            for j in (0,1,2,9,10,11)
                i = only(findall(e -> minmax(e...) == (id(6,j),id(6,j+1)),s.edges))
                @test d[i] !== :seam
            end
        end
    end
end

@testset "A change of tangent axes near a rank loss" begin
    S = MeshCreases.SheetModels
    # The two tangent directions have the same second moment.
    # Away from the fold nearly all samples lie on three pairs
    # of lines. The sixth degree fit approaches a rank loss as
    # these lines straighten.
    ij = [(i,j) for j in -7:7 for i in -3:3 if abs(i)!=1 || abs(j)%3==1]
    for spread in (3.6e-7,6e-7)
        x = [sign(i)*(0.,.5,1.,3.)[abs(i)+1]*(1+spread*(sin(3.1j^2)+.2cos(3i*j))) for (i,j) in ij]
        y = Float64[j for (i,j) in ij]
        t = y/7
        y *= norm(x)/norm(y)
        off = findall(!iszero,x)
        u,v = x[off],y[off]
        z = .01abs.(u).*t[off]
        H = hcat(abs.(u),abs.(u).*t[off],u.*abs.(u),sign.(u),sign.(u).*t[off])
        for a in (0.,20.,32.5,45.,82.5)
            s,c = sind(a),cosd(a)
            q,r = c*u+s*v,c*v-s*u
            A = hcat([q.^i .* r.^(k-i) for k in 0:6 for i in 0:k]...,H)
            fit = S.regression(A,z,6)
            @test isnothing(fit) == (spread==3.6e-7)
            if !isnothing(fit)
                @test fit.resid < 1.e-14
                @test fit.coef[30] ≈ .01 atol=2.e-10
            end
        end
        # Restrict to a subset as in the shoulder check. The row
        # Gram matrix of each scaled block depends only on dot products.
        for k in (2,4,6)
            B = hcat([u.^i .* v.^(d-i) for d in 0:k for i in 0:d]...)
            Q = B./S.fit_scales(B,k)'
            G = u*u'+v*v'
            expected = sum((d+1)*G.^d/sum(diag(G).^d) for d in 0:k)
            @test Q*Q' ≈ expected rtol=5.e-15
        end
    end
end

@testset "A fold through coplanar triangles at a reversal" begin
    # Across x=0 the slope jumps by .02y/m. Only the point y=0
    # has zero jump, yet the four incident triangles there are flat.
    function reversal_panel(n,m)
        index(i,j) = (j+m)*(2n+1)+i+n+1
        P = SVector{3,Float64}[]
        for j in -m:m, i in -n:n
            x = i + (abs(i) in (0,n) ? 0. : (mod(5i+3j^2,17)-8)/64)
            y = j + (abs(j) in (0,m) ? 0. : (mod(7j+2i^2,19)-9)/64)
            push!(P,SVector(x,y,.01abs(x)*y/m))
        end
        F = NTuple{3,Int}[]
        for j in -m:m-1, i in -n:n-1
            a,b,c,d = index(i,j),index(i+1,j),index(i,j+1),index(i+1,j+1)
            direct = i in (-1,0) && j in (-1,0) ? (i== -1)==(j==0) : isodd(i+j)
            append!(F,direct ? ((a,b,d),(d,c,a)) : ((a,b,c),(b,d,c)))
        end
        path = [(index(0,j),index(0,j+1)) for j in -m:m-1]
        return P,F,path
    end
    n,m = 5,6
    points,faces,path = reversal_panel(n,m)
    for moved in (false,true)
        scale = moved ? 8. : 1.
        P = moved ? [scale*SVector(-p[2],p[3],-p[1]) for p in points] : points
        F = moved ? reverse(reverse.(faces)) : faces
        a = MeshAnalysis(P,F)
        g = only(a.groups)
        w = 0.25*scale
        s = decide(a,w)
        ids = Dict(minmax(e...)=>i for (i,e) in pairs(s.edges))
        track = [ids[e] for e in path]
        flat = track[m:m+1]
        @test all(==(:seam),s.kind[flat])
        @test all(==(:undecided),s.decision[flat])
        @test all(==(:facets),s.reason[flat])
        @test all(s.ray[track])
        local_id = Dict(g.mapping)
        near = ldexp(w,g.power)
        prior = MC.wall_choices(g,near,a.points)
        MC.complete_ridges!(prior,g,near,a)
        @test all(i -> prior.decision[local_id[i]]===:seam,flat)
        b = deepcopy(a)
        empty!(only(b.groups).sheet.twists)
        withheld = decide(b,w)
        @test !any(withheld.ray[flat])
        @test s.decision==withheld.decision && s.reason==withheld.reason
        @test issubset(findall(s.ray .!= withheld.ray),track)
        # A seam would contradict the nonzero slope jump on
        # every open interval even outside the height allowance
        # for fitting a smooth surface.
        E = Evidence(P,F)
        for model in (a,E,ProfileEvidence(E)), lambda in (.01,64.)
            result = decide(model,lambda*scale)
            lookup = Dict(minmax(e...)=>i for (i,e) in pairs(result.edges))
            labels = decisions(result)
            @test all(e -> labels[lookup[e]]!==:seam,path)
        end
        # A real veto on any missing segment must still block the track.
        k = only(findall(==(local_id[first(flat)]),g.sheet.input))
        @test !g.alternative[k]
        g.alternative[k] = true
        @test !any(decide(a,w).ray[flat])
    end
end

@testset "A reversal with only two segments" begin
    # The smooth sheet z=x²y/64 and the fold z=|x|y/64
    # produce the very same nine samples.
    P = [SVector(float(i),float(j),abs(i)*j/64) for j in -1:1 for i in -1:1]
    @test all(p -> p[3]==p[1]^2*p[2]/64,P)
    for pattern in 0:15
        F = NTuple{3,Int}[]
        for j in 0:1, i in 0:1
            a = 1+i+3j
            b,c,d = a+1,a+3,a+4
            direct = !iszero(pattern & (1<<(i+2j)))
            append!(F,direct ? ((a,b,d),(d,c,a)) : ((a,b,c),(b,d,c)))
        end
        E = Evidence(P,F)
        for model in (E,ProfileEvidence(E),MeshAnalysis(P,F)), w in (.01,64.)
            out = decide(model,w)
            ids = findall(e -> minmax(e...) in ((2,5),(5,8)),out.edges)
            @test length(ids)==2
            @test all(==(:undecided),decisions(out)[ids])
        end
    end
end

@testset "A reversal needs coherent turns" begin
    # Two successive pairs of intervals can overlap although no
    # decreasing sequence passes through all three. Here a turn
    # of 10 units just reaches the upper limit from the first side.
    line = collect(1:5)
    index = Dict((i,i+1)=>i for i in 1:4)
    for s in (1.,-1.), last_turn in (10,11)
        E = (mesh=(turns=s.*[8.,9.,last_turn,-8.] ./ 128,),
             roundoff=fill(1/128,4))
        ordered = MC.SheetModels.coherent_turns
        @test ordered(E,line,index,s)==(last_turn==10)
        @test ordered(E,reverse(line),index,-s)==(last_turn==10)
    end
end

@testset "Curved paths on open panels" begin
    S = MC.SheetModels
    # The quadratic and the interpolated residual have to satisfy
    # the slope bound together, including at the final station.
    t = collect(-1.:1/32:1.)
    for (noise,accept) in ((0.,true),(1/2000,false))
        y = [(999/2000)*s^2 + (abs(s)==1 ? noise : abs(s)==31/32 ? -noise : 0.) for s in t]
        @test S.bend!(copy(y),t,collect(eachindex(t)),2.)==accept
        @test S.bend!(copy(y),t,reverse(collect(eachindex(t))),2.)==accept
    end

    # A step can appear to place the two faces close to each other
    # even when their quadratic extensions never meet. With a linear
    # gap the same step has an intersection at -0.025.
    h = 1/8
    x = Float64[i for j in -8:8 for i in -8:8]
    u = Float64[j/8 for j in -8:8 for i in -8:8]
    v = h*x + (3/16)*u.^2
    H = h.*abs.(x)./2
    B = hcat([v.^i .* u.^(k-i) for k in 0:6 for i in 0:k]...)
    A = hcat(B,H,H.*u,H.*x)
    c = (data=(;outside=x.!=0,x,h),)
    for flip in (-1,1), q in (0.,.004)
        z = flip.*(H.*(.002 .+ q.*x) .+ .000025 .* sign.(x))
        fit = S.regression(A,z,6)
        @test !isnothing(fit)
        @test S.meets_curve(A,z,29,u,c,fit)==iszero(q)
    end

    # The cubic resolves a reversal hidden at the weak end of the
    # affine fit. A constant sign on the path is not supported.
    z = H.*(.020137795733369903 .+ .02 .* u .- .0002 .* u.^2)
    fit = S.regression(A,z,6)
    @test fit.coef[29]>abs(fit.coef[30])
    @test !S.cubic_support(A,z,29,u,fit,true)

    # Compare every mask with a simultaneous decision. Rays added
    # across one gap cannot support the next.
    function trial(bits,order)
        flags = BitVector(!iszero(bits & (1<<(i-1))) for i in 1:8)
        a = copy(flags)
        S.interior_rays!(a,collect(8:-1:1),order)
        expected = copy(flags)
        for i in 1:8
            flags[i] && continue
            p = findprev(identity,flags,i)
            r = findnext(identity,flags,i)
            expected[i] = !isnothing(p) && !isnothing(r) && p>1 && r<8 &&
                          flags[p-1] && flags[r+1]
        end
        return a==expected
    end
    for order in (collect(1:8),collect(8:-1:1))
        @test all(bits -> trial(bits,order),0:255)
    end

    # Scanned panel with a shallow parabolic crease. There is no
    # evidence to extend the trace beyond its first or last ray.
    function scanned(rounded)
        P = Point[]
        F = NTuple{3,Int}[]
        for j in 0:16, i in 0:16
            y = (j-8)/8
            abs(y)<1 && (y += (mod(5j^2+11j+21,13)-6)/512)
            u = (i-8)/8
            0<abs(u)<1 && (u += (mod(3i^2+7i*j+2j+3,9)-4)/256)
            r = 2abs(u)
            profile = rounded && r<1 ? (15r^2-10r^4+3r^6)/16 : abs(u)
            z = (-u^2+8y^2+5u*y+u^3-(1+y/2)*profile)/128
            noise = (mod(7i+5j*i+13j+3,17)-8)/65536
            push!(P,Point(u-3y^2/16,y,z+noise))
            if i>0 && j>0
                e = length(P)
                a,b,c = e-18,e-17,e-1
                append!(F,mod(2i+j+j÷3+4,3)>0 ? ((a,b,e),(a,e,c)) : ((a,b,c),(b,e,c)))
            end
        end
        return P,F
    end
    for rounded in (false,true)
        X,F = scanned(rounded)
        a = MeshAnalysis(X,F)
        prior = deepcopy(a)
        empty!(only(prior.groups).sheet.curves)
        for w in (.125,1.5)
            r,s = decide(prior,w),decide(a,w)
            added = Set(minmax(s.edges[i]...) for i in eachindex(s.ray) if !r.ray[i] && s.ray[i])
            links = Set((9+17i,9+17(i+1)) for i in 12:13)
            @test added==(rounded || w<1 ? empty(links) : links)
            @test r.decision==s.decision && r.reason==s.reason
            @test all(r.ray .<= s.ray)
        end
    end
end
