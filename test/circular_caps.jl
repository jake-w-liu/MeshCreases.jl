@testset "Circular sections normal to polygon sides" begin
    function cap_mesh(n,R,mode)
        angles = (.14,.41,.78)
        widths = [2+mod(i,3) for i in 1:n]
        N = sum(widths)
        at(k,j) = 1+(k-1)*N+mod1(j,N)
        X = [Point(0,0,R)]
        F = NTuple{3,Int}[]
        for (k,t) in enumerate(angles)
            # The normal section passes through the chord midpoint.
            # Each strip has a horizontal chord and a circular profile.
            a,z = R*sin(t),R*cos(t)
            if mode==:fold && k>1
                # Rotate the outer arc about the first station. The radii
                # agree, but the tangents jump by .18 radians at the rim.
                u = first(angles)
                a = R*(sin(u)+sin(t+.18)-sin(u+.18))
                z = R*(cos(u)+cos(t+.18)-cos(u+.18))
            end
            mode==:third && k==3 && (z -= .02R)
            r = mode in (:sphere,:corners) ? a : a/cospi(1/n)
            point(v) = Point(r*cospi(2v/n),r*sinpi(2v/n),z)
            for i in 1:n, j in 0:widths[i]-1
                s = (j/widths[i])^(1+.1k)
                p = mode==:sphere ? point(i-1+s) : (1-s)*point(i-1)+s*point(i)
                push!(X,p)
            end
        end
        push!(X,Point(0,0,last(X)[3]))
        for j in 1:N
            push!(F,(1,at(1,j),at(1,j+1)),(length(X),at(3,j+1),at(3,j)))
            for k in 1:2
                a,b = at(k,j),at(k,j+1)
                c,d = at(k+1,j),at(k+1,j+1)
                push!(F,(a,c,d),(a,d,b))
            end
        end
        starts = cumsum([1;widths[1:end-1]])
        sectors = [(at(1,j),at(2,j),[at(1,h) for h in j:j+m]) for (j,m) in zip(starts,widths)]
        return X,F,sectors
    end

    for (n,R,moved) in ((5,2.5,false),(5,.0025,true),(7,2500.,true))
        X,F,sectors = cap_mesh(n,R,:circle)
        ids = collect(eachindex(X))
        if moved
            move((x,y,z)) = Point(2x+2y-z+4R,-2x+y-2z,-x+2y+2z-3R)/3
            order = vcat(length(X):-2:1,length(X)-1:-2:1)
            ids = invperm(order)
            X = [move(X[i]) for i in order]
            F = [(ids[c],ids[b],ids[a]) for (a,b,c) in reverse(F)]
        end
        E = Evidence(X,F)
        caps = MC.circular_caps(E,MC.SurfaceModels.plates(E))
        @test length(caps)==1
        cap = only(caps)
        @test cap.radius ≈ ldexp(R,E.power) rtol=1e-10
        @test 0 < cap.lower < ldexp(R,E.power)
        vertex = E.connection.vertex[ids]
        index = Dict(minmax(a,b)=>e for (e,(a,b)) in enumerate(E.mesh.edges))
        edge(a,b) = index[minmax(vertex[a],vertex[b])]
        @test sort(cap.fan)==sort([(edge(1,u),edge(u,v)) for (u,v,_) in sectors])
        # The first spoke and orientation are arbitrary. Each rim must
        # traverse its whole chord in the direction of the next spoke.
        paths = Dict{NTuple{2,Int},Vector{Int}}()
        for (_,_,line) in sectors
            a,b = edge(1,first(line)),edge(1,last(line))
            paths[(a,b)] = [edge(line[j-1],line[j]) for j in 2:length(line)]
            paths[(b,a)] = reverse(paths[(a,b)])
        end
        @test length(cap.rims)==n
        for i in 1:n
            a,b = first(cap.fan[i]),first(cap.fan[mod1(i+1,n)])
            @test cap.rims[i]==paths[(a,b)]
        end
    end

    # The perturbed third station leaves the first two exact. Circular
    # paths of the corners alone produce elliptical normal sections.
    for mode in (:third,:sphere,:fold,:corners)
        X,F,_ = cap_mesh(6,2.5,mode)
        E = Evidence(X,F)
        @test isempty(MC.circular_caps(E,MC.SurfaceModels.plates(E)))
    end
end

@testset "A false continuation on a sampled circular cap" begin
    # At vertex 2 a known outgoing ridge (4) could not continue along
    # its spoke (1). Line growth restored the first two rim edges,
    # stopping at vertex 9. The rest of the rim remains unselected.
    function branch_example(mode,fit=(;radius=1.,lower=1.),wave=.5)
        edges = [(1,2),(1,3),(1,4),(2,5),(3,6),(4,7),
                 (2,8),(8,9),(9,10),(10,3),(3,11),(11,4),(4,12),(12,2),
                 (8,13),(9,14)]
        n = length(edges)
        fan = [(1,4),(2,5),(3,6)]
        rims = [[7,8,9,10],[11,12],[13,14]]
        if mode==:reverse
            fan = fan[[1,3,2]]
            rims = reverse.(reverse(rims))
            edges = reverse.(edges)
        end
        mesh = (; edges, points=1:14, turns=fill(.22,n))
        E = (; mesh, parts=[(i,i) for i in eachindex(edges)])
        s = (; edges, ray=falses(n), ruling=falses(n),
             decision=fill(:undecided,n), reason=fill(:weak,n))
        s.ray[2:8] .= true
        s.decision[4:6] .= :crease
        s.reason[4:6] .= :none
        s.reason[1] = :wave
        restored = zeros(Int,n)
        restored[7:8] .= (2,8)
        mode==:branch && (s.ray[15]=true)
        mode==:through && (s.ray[16]=true)
        mode==:present && (s.ray[1]=true)
        mode==:marked && (s.decision[8]=:crease;s.reason[8]=:none)
        mode==:joint && (s.reason[8]=:joint)
        mode==:ruling && (s.ruling[8]=true)
        mode==:original && (restored[8]=0)
        mode==:two && (restored[8]=-1)
        mode==:other && (restored[8]=9)
        mode==:closed && (s.ray[9:10].=true;restored[9:10].=(9,10))
        mode==:doubt && (s.decision[4]=:undecided;s.reason[4]=:weak)
        mode==:missing && (s.ray[6]=false;s.decision[6]=:undecided;s.reason[6]=:facets)
        mode==:seam && (s.decision[1]=:seam;s.reason[1]=:none)
        mode==:faint && (mesh.turns[1]=.033)
        mode==:long && (wave=1.)
        caps = mode==:unsupported ? MC.CircularCap[] : [(;fan,rims,fit...,tracks=NTuple{2,Int}[],second=Vector{Int}[])]
        before=deepcopy(s)
        MC.continue_rays!(s,E,[fan],.05,caps,restored,wave)
        @test s.reason==before.reason && s.decision==before.decision
        return s.ray,before.ray
    end
    for mode in (:correct,:reverse,:present)
        rays,_ = branch_example(mode)
        @test findall(rays)==collect(1:6)
    end
    for mode in (:branch,:through,:marked,:joint,:ruling,:original,:two,:other,:closed)
        rays,old = branch_example(mode)
        @test rays[1] && rays[2:end]==old[2:end]
    end
    for mode in (:unsupported,:doubt,:missing,:seam,:faint,:long)
        rays,old = branch_example(mode)
        @test rays==old
    end

    # Three chords of the unit circle, in a plane normal to each
    # generator. A change of origin can shift the last sampled depth.
    function section(scale,z,rows)
        X = [Point(0,0,z)]
        for (r,h) in rows, x in (-.5,0.,.5)
            push!(X,Point(scale*x,-scale*r,z-scale*h))
        end
        axis = Point(0,0,1)
        return MC.cap_circle(X,first(X),axis,-axis,(2:4,5:7,8:10),scale*1e-6)
    end
    for scale in (1.,3.,.001,1000.), z in (0.,ldexp(scale,29))
        fit = section(scale,z,((.28,.04),(.6,.2),(.8,.4)))
        @test fit.lower < scale
        for cutoff in (.99,1.,1.00000001,1.01)
            rays,old = branch_example(:correct,fit,scale*cutoff/MC.ALLOWANCE)
            @test cutoff<1 ? findall(rays)==collect(1:6) : rays==old
        end
    end

    # Opposite offsets at two stations can leave a common interval
    # even when a fit to only the last station leaves it.
    for offset in (0.,.85e-6,4e-6)
        rows = ((.28,.04),(sqrt(.51)-offset,.3),(.8+offset,.4))
        fit = section(1.,0.,rows)
        if offset<1e-6
            @test !isnothing(fit)
            @test all(abs(hypot(r,fit.radius-h)-fit.radius)<=1e-6 for (r,h) in rows)
        else
            @test isnothing(fit)
        end
    end
end

@testset "Independent support beyond the second ring" begin
    function vote(mode)
        # At 5 the continuation 4 was missed and the line grew along
        # 10. The complete ridge should follow 7, 4, 1 toward the tip.
        edges = [(1,2),(1,3),(1,4),(2,5),(3,6),(4,7),(5,8),(6,9),(7,10),
                 (5,11),(11,6),(6,7),(7,5),(2,3),(3,4),(4,2)]
        fan = [(1,4),(2,5),(3,6)]
        tracks = [(4,7),(5,8),(6,9)]
        n = length(edges)
        mesh = (;edges,points=1:11,turns=repeat([.11,.11,.11,.34,.34,.34,.56,.56],2))
        E = (;mesh,parts=[(i,i) for i in 1:n],roundoff=fill(1e-5,n),creases=trues(n))
        s = (;edges,ray=falses(n),decision=fill(:undecided,n),reason=fill(:weak,n),ruling=falses(n))
        s.ray[[2,3,5,6,7,8,9,10]] .= true
        s.reason[4] = :facets
        s.reason[5:9] .= :hidden
        E.creases[4] = false
        restored = zeros(Int,n)
        restored[10] = 5
        mode==:restored && (restored[7]=8)
        mode==:missing && (s.ray[8]=false)
        mode==:local && (E.creases[8]=false)
        jumps = nothing
        if mode in (:quadric,:smooth,:cutoff,:negative,:fit,:absent,:infinite,:patched,:lost)
            E = merge(E,(excess=copy(mesh.turns),errors=fill(.02,n)))
            E.creases[8] = false
            jumps = fill(NaN,n)
            jumps[8] = .40
            mode==:smooth && (jumps[8]=0.)
            mode==:cutoff && (jumps[8]=.055005)
            mode==:negative && (E.excess[8]*=-1)
            mode==:fit && (E.errors[8]=E.excess[8]-.055005)
            mode==:absent && (jumps[8]=NaN)
            mode==:infinite && (jumps[8]=Inf)
            mode==:patched && (restored[8]=9)
            mode==:lost && (s.ray[8]=false)
        end
        mode==:edge && (s.ruling[4]=true)
        mode==:ruling && (s.ruling[8]=true)
        mode==:seam && (s.decision[1]=:seam;s.reason[1]=:none)
        mode==:error && (s.reason[4]=:errors)
        mode==:joint && (s.reason[1]=:joint)
        mode==:faint && (mesh.turns[1]=.055)
        mode==:disputed && (s.reason[7]=:errors)
        mode==:direction && empty!(tracks)
        mode==:radius && (s.ray[4]=true;s.ray[10]=false;s.reason[1]=:wave)
        mode==:original && (restored[10]=0)
        cap = (;fan,radius=1.,lower=.999,tracks,rims=[[14],[15],[16]],second=[[10,11],[12],[13]])
        before = deepcopy(s)
        MC.continue_rays!(s,E,[fan],.05,[cap],restored,mode==:long ? 1. : .4,jumps)
        @test s.reason==before.reason && s.decision==before.decision
        return s.ray,before.ray
    end
    for mode in (:simple,:radius,:quadric)
        @test findall(first(vote(mode)))==collect(1:9)
    end
    @test findall(first(vote(:original)))==collect(1:10)
    for mode in (:restored,:missing,:local,:edge,:ruling,:seam,:error,:joint,
                 :faint,:disputed,:direction,:long,:smooth,:cutoff,:negative,:fit,
                 :absent,:infinite,:patched,:lost)
        after,before=vote(mode)
        @test after==before
    end

    # A nearby competitor need not pass the local crease test.
    # Only a flat subdivision can be ignored in the alignment check.
    X = [Point(0,0,0),Point(1,0,0),Point(2,.01,0),Point(2,0,0)]
    mesh = (;points=X,edges=[(1,2),(2,3),(2,4)])
    E = (;mesh,settings=Settings(),flat=falses(3))
    for order in ([1,2,3],[3,2,1])
        incident = [Int[],order,[2],[3]]
        E.flat[3]=false
        @test !MC.cap_direction(E,incident,2,1,2)
        E.flat[3]=true
        @test MC.cap_direction(E,incident,2,1,2)
        E.flat[3]=false
        p = X[4]
        X[4]=X[3]
        @test !MC.cap_direction(E,incident,2,1,2)
        X[4]=p
    end
end

@testset "Creases of intersecting unit cylinders" begin
    # On each sector, the distance to its cylinder axis is one.
    # Adjacent sectors meet along a ridge. The intermediate chords
    # are parallel to the generators, so none carries a crease.
    function cylinders(n,m,layout,seed)
        rng = Xoshiro(10000n+100m+layout+seed)
        widths = [rand(rng,3:7) for _ in 1:n]
        count = sum(widths)
        pole = (m-1)*count+2
        vertex(l,j) = l==0 ? 1 : l==m ? pole : 1+(l-1)*count+mod1(j,count)
        X = [Point(0,0,1)]
        F = NTuple{3,Int}[]
        for l in 1:m-1
            t = (l+(layout==3 ? .14sinpi(4l/m) : 0.))/m
            r,z = sinpi(t)/cospi(1/n),cospi(t)
            site(k) = Point(r*cospi(2k/n),r*sinpi(2k/n),z)
            for (i,w) in enumerate(widths), j in 0:w-1
                s = j/w
                layout==3 && (s += .16sinpi(s)*randn(rng)/w)
                push!(X,(1-s)*site(i-1)+s*site(i))
            end
        end
        push!(X,Point(0,0,-1))
        for l in 1:m, j in 1:count
            a,b = vertex(l-1,j),vertex(l-1,j+1)
            c,d = vertex(l,j),vertex(l,j+1)
            if l==1
                push!(F,(a,c,d))
            elseif l==m
                push!(F,(a,c,b))
            elseif rand(rng,Bool)
                push!(F,(a,c,d),(a,d,b))
            else
                push!(F,(a,c,b),(b,c,d))
            end
        end
        starts = cumsum([1;widths[1:end-1]])
        ridges = Set(minmax(vertex(l-1,j),vertex(l,j)) for l in 1:m for j in starts)
        return X,F,ridges
    end

    # In the first mesh both inward intervals were missing at one
    # corner. In the second only the spoke was missing at the longest
    # wavelength and the nearest supporting edge was undecided.
    # In the third, a separate ridge with a clear jump between fitted
    # surfaces lacked the local vote and blocked the entire fan.
    for (n,m,layout,seed) in ((3,24,2,0),(8,18,3,0),(4,22,3,62569))
        X,F,ridges = cylinders(n,m,layout,seed)
        analysis = MeshAnalysis(X,F)
        @test length(ridges)==n*m
        for wave in (.06,.25,sqrt(3)/4)
            s = decide(analysis,wave)
            @test Set(minmax(s.edges[i]...) for i in findall(s.ray))==ridges
            @test all(i -> s.decision[i]===:undecided ||
                 (s.decision[i]===:crease)==(minmax(s.edges[i]...) in ridges),eachindex(s.ray))
        end
    end
end
