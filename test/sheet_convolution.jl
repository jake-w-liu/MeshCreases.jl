@testset "A smooth graph below the projected spacing" begin
    S = MC.SheetModels
    L = S.GRAPH_SLOPE
    # Independent integration of the unit kernel along a radius.
    mean_radius = 8*(1/3-3/5+3/7-1/9)
    directional = 16/pi*(1-1+3/5-1/7)
    @test isapprox(mean_radius,128/315;atol=1e-15)
    @test isapprox(directional,256/(35pi);atol=1e-15)

    # A vertex may be close to the middle of a nonincident edge,
    # although it is far from both ends. Minimize the quadratic
    # directly in higher precision, including both endpoints.
    function margin(p,q)
        a = BigFloat.(p)
        b = BigFloat.(q).-a
        bil(u,v) = u[1]*v[1]+u[2]*v[2]-256u[3]*v[3]
        safety(u) = MC.TIE*clamp(norm(u),MC.TIE,1.)
        h,k = safety(a),safety(BigFloat.(q))
        A,B,C = bil(a,a)-h,bil(a,b)+(h-k)/2,bil(b,b)
        C>0 && -C<B<0 && return A-B^2/C
        return min(A,A+2B+C)
    end
    # A constant squared-distance margin rejects both offsets.
    # The margin in chord lengths separates these two cases.
    for (dy,pass) in ((2.0^-15,true),(2.0^-16,false))
        p,q = SVector(-.25,dy,0.),SVector(.5,dy,0.)
        @test dy^2 < MC.TIE
        @test (margin(p,q)>0)==pass
        @test S.segment_slope(p,q)==S.segment_slope(q,p)==pass
    end
    for dy in (1.e-7,.001,.1)
        p,q = SVector(-.5,dy,.012),SVector(1.,dy,.012)
        @test !S.segment_slope(p,q)
        @test !S.segment_slope(q,p)
    end
    @test S.segment_slope(SVector(-.5,.3,.012),SVector(1.,.3,.012))
    rng = MersenneTwister(417)
    for k in 1:192
        p,q = ntuple(_ -> (SVector{3,Float64}(rand(rng,3)).-.5).*SVector(2.,2.,.25),2)
        c = margin(p,q)
        @test abs(c)>1.e-12
        @test S.segment_slope(p,q)==S.segment_slope(q,p)==(c>0)
    end
    # Across a recessed border two samples without a common edge can
    # be closer than the shortest side. A crowded search abstains.
    m = (edges=[(1,2),(2,3),(3,4)],)
    chain(d) = [SVector(0.,0.,0.),SVector(1.,0.,0.),SVector(1.,1.,0.),SVector(0.,d,0.)]
    @test S.projected_spacing(m,chain(.7))≈.7-2MC.TIE
    @test iszero(S.projected_spacing(m,chain(.25)))
    @test iszero(S.projected_spacing(m,chain(0.)))
    @test iszero(S.projected_spacing(m,chain(.7).*1.e-12))

    E = (settings=Settings(),)
    for w in (floatmin(Float64),.25,1.,0x1p920)
        @test isnothing(S.convolution(E,w,w))
        @test isnothing(S.convolution(E,w,w/2))
        z = S.convolution(E,w,2w)
        @test z.directional && z.automatic
        @test z.height≈mean_radius*L
        @test z.principal≈2L*(directional+6mean_radius)
        @test z.combined≈sqrt(2)*z.principal
    end
    @test !S.convolution((settings=Settings(tolerance=1/64),),.25,1.).automatic
    @test isnothing(S.convolution((settings=Settings(steepest_turn=.2),),.25,1.))
end

@testset "An unobserved change of slope along a bent strip" begin
    S = MC.SheetModels
    # Let q(y) be the lateral shift of the center row. In each
    # interval j < y < j+1 a groove may add
    #   sinpi(y)^4 * |x-q(y)| * max(1-4(x-q(y))^2,0)^3 / 32.
    # The value, slope and second derivative vanish at the two
    # stations. Any subset of the intervals can carry the groove
    # without changing one sample, including after a bend.
    for bends in 1:6
        # For slopes of one, a mesh diagonal can extend one or both
        # straight arms for an extra interval beyond the bend.
        shift(v) = bends<=2 ? 3abs(v)/8-v/8-(bends==2 ? max(v-4,0)/2 : 0.) :
                   (bends==3 ? .75 : 1.)*max(v,0)
        x(u,v) = u+shift(v)
        P = [SVector(x(u,v),Float64(v),x(u,v)/32-v/64) for v in -5:8 for u in -4:4]
        F = NTuple{3,Int}[]
        for j in 0:12, i in 0:7
            a = 1+i+9j
            b,c,d = a+1,a+10,a+9
            ac = bends<=2 ? isodd(i+j) :
                 bends<=4 ? (i,j)==(2,6) :
                 bends==5 ? xor(isodd(i+j),(i,j) in ((2,3),(2,6))) :
                            (i,j) in ((2,6),(3,4))
            append!(F,ac ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        ids = collect(5:9:length(P))
        track = Set(zip(ids,Iterators.drop(ids,1)))
        E = Evidence(P,F)
        data = S.sheet_data(E)
        @test !isnothing(data)
        topo = S.connectivity(E.mesh)
        disputed = BitSet()
        rows = S.paths(data.X,topo;disputed)
        actual = Set(minmax(E.edges[data.input[k]]...) for k in disputed)
        @test issubset(track,actual)
        @test all(k -> MC.is_inner(E.mesh,k),disputed)
        @test length(actual)<count(p -> p[2]>0,E.mesh.neighbors)
        raw = MC.local_decision(E,4.,0.)
        @test count(i -> minmax(raw.edges[i]...) in track && raw.proven[i] &&
                         raw.label[i]===:seam,eachindex(raw.edges))==13
        for model in (E,ProfileEvidence(E),MeshAnalysis(P,F))
            s = decide(model,4.)
            pos = findall(e -> minmax(e...) in track,s.edges)
            @test length(pos)==13
            marks = model isa MeshAnalysis ? s.decision : decisions(s)
            @test all(==(:undecided),marks[pos])
            @test all(==(:facets),s.reason[pos])
            rays = model===E ? s.label.===:crease : s.ray
            @test !any(rays[pos])
        end
        bends in (3,5) || continue
        @test_throws ArgumentError sheet_alternative(E,.1;model=missing)
        @test !isnothing(sheet_alternative(E,.1;model=:convolution))
        # An unused point must change neither the chart nor a
        # public edge. Test the vertex map in both directions.
        far = SVector(0.,0.,1.e18)
        for offset in 0:1
            Q = offset==0 ? [P;[far]] : [[far];P]
            G = [f.+offset for f in F]
            A = Evidence(Q,G)
            other = S.sheet_data(A)
            @test !isnothing(other)
            @test other.X == data.X
            @test other.mesh.edges == E.mesh.edges
            @test other.mesh.facets == E.mesh.facets
            for model in (:convolution,:bumps,:tangents)
                @test isequal(sheet_alternative(E,.1;model),sheet_alternative(A,.1;model))
            end
            for (a,b) in ((E,A),(ProfileEvidence(E),ProfileEvidence(A)),
                          (MeshAnalysis(P,F),MeshAnalysis(Q,G))), w in (.1,4.)
                s,t = decide(a,w),decide(b,w)
                @test [e.+offset for e in s.edges]==t.edges
                @test s.reason==t.reason
                @test (a isa MeshAnalysis ? s.decision==t.decision : decisions(s)==decisions(t))
                @test (a===E ? s.label==t.label : s.ray==t.ray)
            end
        end
    end
    # Complete rows crossing near a rim need no extra dispute.
    P = [SVector(Float64(i),Float64(j),0.) for i in 0:24, j in 0:24]
    F = NTuple{3,Int}[]
    for j in 0:23, i in 1:24
        a = i+25j
        append!(F,((a,a+1,a+26),(a,a+26,a+25)))
    end
    E = Evidence(vec(P),F)
    @test count(t -> t[2]>0,E.mesh.neighbors)==1680
    disputed = BitSet()
    rows = S.paths(S.sheet_data(E).X,S.connectivity(E.mesh);disputed)
    @test !isempty(rows)
    @test isempty(disputed)
end

@testset "A slope change fitted away from the tested row" begin
    S = MC.SheetModels
    ids = collect(6:11:121)
    for angle in (0.,.12,1.7), scale in (.25,1.)
        sn,cs = sincos(angle)
        function sample(jump,bias)
            return [scale*SVector(cs*u-sn*v,sn*u+cs*v,
                    (u*u-2v*v+u*v)/16+jump*abs(u)+(u==0 ? bias : 0.))
                    for v in -1:.2:1 for u in -1:.2:1]
        end
        @test S.held_jump(sample(.01,0.),ids)
        @test S.held_jump(sample(-.01,0.),reverse(ids))
        @test !S.held_jump(sample(.01,.001),ids)
        @test !S.held_jump(sample(0.,0.),ids)
        @test !S.held_jump(sample(.01,0.),ids.-5)
        @test !S.held_jump(sample(.01,0.),[1,2,3,4,5,6,40,120])
    end
end

@testset "Numerical separation along short border segments" begin
    S = MC.SheetModels
    # Minimize the quadratic in the segment parameter in 256 bits.
    # An affine length allowance has no quadratic coefficient.
    function difference(p,q,l)
        u,v=BigFloat.(p),BigFloat.(q)
        w=v-u
        form(a,b) = dot(a,b)-(1+inv(l)^2)*a[3]*b[3]
        m(z) = BigFloat(MC.TIE)*clamp(norm(z),MC.TIE,1.)
        a = form(w,w)
        b = 2form(u,w)+m(u)-m(v)
        c = form(u,u)-m(u)
        return a>0 && -2a<b<0 ? c-b^2/(4a) : min(c,a+b+c)
    end
    rng = MersenneTwister(3311)
    for slope in (1/16,1/32), k in 1:96
        h = ldexp(1.,-rand(rng,1:26))
        p = h*SVector(1.,0.,slope*(2rand(rng)-1))
        for q in (SVector(0.,1.,slope/2),SVector(-1.,h/8,0.),SVector(1.,0.,slope*rand(rng)*1.25))
            answer = difference(p,q,slope)>0
            @test S.segment_slope(p,q,slope)==S.segment_slope(q,p,slope)==answer
        end
    end
end

@testset "A close sample on an unchanged plane" begin
    S = MC.SheetModels
    function remote_split(delta,offset=0.,border=false)
        P = [SVector(Float64(x),Float64(y),abs(x)/64) for y in -4:4 for x in -4:4]
        F = NTuple{3,Int}[]
        for j in 0:7, i in 0:7
            h = 1+i+9j
            if h==1 && delta>0
                p = P[1]+delta*(P[2]-P[1])
                border || (p += delta*(P[11]-P[1]))
                push!(P,p+SVector(0.,0.,offset))
                border || push!(F,(1,2,82))
                append!(F,[(2,11,82),(11,1,82)])
            else
                push!(F,(h,h+1,h+10))
            end
            push!(F,(h,h+10,h+9))
        end
        return P,F
    end
    # Smooth |x| only in |x|<1/2. At one the value and the
    # first two derivatives of f agree with t. On [0,1],
    # t² <= f(t) <= t, so |t|-f(t) <= 1/4. Also |f''|<=15/4.
    f(t) = abs(t)>=1 ? abs(t) : (15t^2-10t^4+3t^6)/8
    wave = 1/8
    @test 1/512<wave/(32MC.ALLOWANCE) && wave*15/128<1/MC.ALLOWANCE
    for border in (false,true), d in (1/64,1/8192)
        P,F = remote_split(d,0.,border)
        @test all(p -> p[3]==f(2p[1])/128,P)
        s = Evidence(P,F)
        b = S.sheet_data(s)
        @test !isnothing(b)
        @test b.radius*S.projected_spacing(b.mesh,b.X)<wave
        @test sheet_alternative(s,wave;model=:convolution).automatic
        for m in (s,ProfileEvidence(s),MeshAnalysis(P,F))
            a = decide(m,wave)
            I = findall(e -> all(k->iszero(P[k][1]),e),a.edges)
            mark = m isa MeshAnalysis ? a.decision : decisions(a)
            rays = m===s ? a.label.===:crease : a.ray
            @test length(I)==8
            @test all(==(:undecided),mark[I])
            @test all(==(:facets),a.reason[I])
            @test all(rays[I])
        end
        # Even a tiny displacement out of the plane must put the
        # short spacing back into the bound. Use a dyadic offset.
        Q,G = remote_split(d,2.0^-26,border)
        m = (;points=Q,facets=G)
        @test S.patch_spacing(m,Q./6,0.)*6 < wave
        # A slight tilt on an isolated pair still permits a joint
        # correction. A smooth witness adds A*u*(1-u²-v²)₊³ with
        # u=x+4 and v=y+4. It vanishes at every original sample.
        for dz in (2.0^-26,-2.0^-26)
            X,T = remote_split(d,dz,border)
            u,v = X[end][1]+4,X[end][2]+4
            A = dz/(u*(1-u^2-v^2)^3)
            @test abs(A)<1/4096
            @test 1/512+abs(A)+abs(dz)<wave/(32MC.ALLOWANCE)
            @test all(X) do p
                x,y,z = p
                f(2x)/128+A*(x+4)*max(0.,1-(x+4)^2-(y+4)^2)^3==z
            end
            e = Evidence(X,T)
            @test sheet_alternative(e,wave;model=:convolution).automatic
            for model in (e,ProfileEvidence(e),MeshAnalysis(X,T))
                out = decide(model,wave)
                ids = findall(t->all(k->iszero(X[k][1]),t),out.edges)
                marks = model isa MeshAnalysis ? out.decision : decisions(out)
                guess = model===e ? out.label.===:crease : out.ray
                @test length(ids)==8 && all(==(:undecided),marks[ids])
                @test all(==(:facets),out.reason[ids]) && all(guess[ids])
            end
        end
    end
end

@testset "A measured fold on a single diagonal" begin
    # Two compatible shapes. A literal faceted design folds along
    # the isolated diagonal for nonzero b. Smoothing |x-2| in a
    # strip of half-width 1/4 preserves all the sampled heights.
    f(t) = abs(t)>=1 ? abs(t) : (15t^2-10t^4+3t^6)/8
    wave = 1/8
    for b in (0.,1/8192,1/2048,1/1024)
        X = [SVector(Float64(x),Float64(y),abs(x-2)/32+b*x*y) for y in -4:4 for x in -4:4]
        F = NTuple{3,Int}[]
        for j in 0:7, i in 0:7
            a = 1+i+9j
            append!(F,a==41 ? ((a,a+1,a+9),(a+1,a+10,a+9)) :
                              ((a,a+1,a+10),(a,a+10,a+9)))
        end
        @test all(p -> p[3]==f(4(p[1]-2))/128+b*p[1]*p[2],X)
        @test 1/512+b/4<wave/(32MC.ALLOWANCE) && wave*sqrt(2.)*(15/32+b)<1/MC.ALLOWANCE
        p = facet_edges(X,F)
        @test p.kind[only(findall(==((42,50)),p.edges))]==(b==0 ? :seam : :crease)
        E = Evidence(X,F)
        @test sheet_alternative(E,wave;model=:convolution).automatic
        for m in (E,ProfileEvidence(E),MeshAnalysis(X,F))
            a = decide(m,wave)
            i = only(findall(e -> minmax(e...)==(42,50),a.edges))
            mark = m isa MeshAnalysis ? a.decision : decisions(a)
            @test mark[i]==(b==0 ? :seam : :undecided)
            @test a.reason[i]==(b==0 ? :none : :facets)
            @test !(m===E ? a.label[i]===:crease : a.ray[i])
        end
    end
end

@testset "Two samples restored by one correction" begin
    S = MC.SheetModels
    # Independent comparison with all sorted intersample distances.
    rng = MersenneTwister(3329)
    F = [(1,2,3),(1,3,4),(4,3,5)]
    m = (; facets=F)
    for k in 1:64
        a = ldexp(rand(rng),-mod(k,20))
        x = [SVector(0.,0.,0.),SVector(a,-a/8,0.),SVector(1.,0.,0.),
             SVector(0.,1.,0.),SVector(1.,1.,0.)]
        d = minimum(sort([norm(p-q) for q in x if p!=q])[2] for p in x)
        h = minimum(max(norm(x[i]-x[j]),norm(x[i]-x[l]),norm(x[j]-x[l])) for (i,j,l) in F)
        @test S.projected_spacing(m,x;paired=true)≈(d>h/2 ? d-2MC.TIE : 0.)
        # An unrelated third neighbor counts even without a shared edge.
        push!(x,SVector(-a/2,a/5,0.))
        G = [F; [(1,4,6)]]
        h = minimum(max(norm(x[i]-x[j]),norm(x[i]-x[l]),norm(x[j]-x[l])) for (i,j,l) in G)
        d = minimum(sort([norm(p-q) for q in x if p!=q])[2] for p in x)
        @test S.projected_spacing((;facets=G),x;paired=true)≈(d>h/2 ? d-2MC.TIE : 0.)
    end
    # Here g is the radial bump. The value and first two
    # derivatives vanish at one. The linear term restores the
    # difference of two residuals. Check both signs at both points.
    J,μ,D = 1/48,128/315,256/(35pi)
    @test J*(μ/2+31/64+21/40)<μ/16
    @test J*(1+2*31/64+21/10)<(1+2μ)/16
    @test J*(2D+6*31/64+19*21/20)<(D+6μ)/8
    for t in (2.0^-20,.01,.1,μ/4,1/sqrt(7.),.5)
        g = (1-t^2)^3
        r = μ*J/2
        for (y,z) in ((r,r),(r,max(-r,r-4J*t)))
            a,b = (y+z)/(2g),(y-z)/(2t*g)
            @test abs(a)<=J*31/64 && abs(b)<=J*21/10
            @test (a+b*t)*g≈y && isapprox((a-b*t)*g,z;atol=eps(Float64))
        end
    end
end

@testset "A cluster of samples at one end of a long side" begin
    # The first term smooths |x|/64 between the columns x=±1/2.
    # The second moves a cluster near (-4,-4) on a C² bump.
    # The supports of the two changes are disjoint.
    S = MC.SheetModels
    f(t) = abs(t)>=1 ? abs(t) : (15t^2-10t^4+3t^6)/8
    @test 1/512+1/1024 < 1/(8*32MC.ALLOWANCE)
    @test sqrt(2.)*(15/128+19/512)/8 < 1/MC.ALLOWANCE
    J,K,B = 1/32,1/2,1/200
    @test 5J^2/2<K*B
    @test J+sqrt(2K*B)+2K/200 < (1+2*128/315)/16
    @test K+6K/200 < (256/(35pi)+6*128/315)/8

    for step in (1/32,1/64,1/128), n in (2,4,8), a in (-1/256,1/256)
        P = [SVector(Float64(x),Float64(y),abs(x)/64) for y in -4:4 for x in -4:4]
        F = NTuple{3,Int}[]
        for j in 0:7, i in 0:7
            h = 1+i+9j
            if h==1
                prev = 1
                for t in 1:n
                    u = step*t
                    push!(P,SVector(-4+u,-4.,(4-u)/64+a*u*(1-u^2)^3))
                    push!(F,(prev,length(P),11))
                    prev = length(P)
                end
                push!(F,(prev,2,11))
            else
                push!(F,(h,h+1,h+10))
            end
            push!(F,(h,h+10,h+9))
        end
        @test all(P) do p
            x,y,z = Rational{BigInt}.(p)
            f(2x)/128+Rational{BigInt}(a)*(x+4)*max(0,1-(x+4)^2-(y+4)^2)^3==z
        end
        # Also exchange axes, reverse the face order and change units.
        for scale in (1., n==2 ? 0x1p-700 : 0x1p700)
            Q = scale==1 ? P : [SVector(y,-z,x)*scale for (x,y,z) in P]
            T = scale==1 ? F : reverse(F)
            wave = scale/8
            E = Evidence(Q,T)
            data = S.sheet_data(E)
            m,X = data.mesh,data.X
            w = MC.working_wave(E,wave)/data.radius
            @test S.projected_spacing(m,X;paired=true)/3 < w
            @test S.patch_spacing(m,X,0.) < w
            jets = S.tangent_data(m,X)
            @test jets.largest < J && jets.k*w < K
            @test S.graph_spacing(m,X,data.radius,nothing) < w*data.radius
            @test sheet_alternative(E,wave;model=:convolution).automatic
            for model in (E,ProfileEvidence(E),MeshAnalysis(Q,T))
                out = decide(model,wave)
                ids = findall(e->all(k->iszero(P[k][1]),e),out.edges)
                marks = model isa MeshAnalysis ? out.decision : decisions(out)
                guess = model===E ? out.label.===:crease : out.ray
                @test length(ids)==8 && all(==(:undecided),marks[ids])
                @test all(==(:facets),out.reason[ids]) && all(guess[ids])
            end
        end
    end
end
