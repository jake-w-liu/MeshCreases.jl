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
        caps = mode==:unsupported ? MC.CircularCap[] : [(;fan,rims,fit...)]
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
