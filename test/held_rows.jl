@testset "Height of a rounded row above two extrapolated branches" begin
    S = MeshCreases.SheetModels
    function sheet_with_crossings(seed,rounded; damage=false)
        rng = Xoshiro(seed)
        P = SVector{3,Float64}[]
        F = NTuple{3,Int}[]
        labels = [Int[] for _ in 1:3]
        slopes = (.014,-.008,-.013)
        radii = (.16,.53,.3)
        for j in -9:9, i in -11:11
            x = i+(i in (-11,-3,4,11) ? 0. : .4rand(rng)-.2)
            y = j+(j in (-9,3,9) ? 0. : .4rand(rng)-.2)
            q,t = x/11,y/9
            z = .017*(.7q^2+.4t^2+q^4-.9q*t+.32q^3*t)
            for (u,d) in pairs((x+3,x-4,y-3))
                w = u in rounded ? radii[u] : 0.
                z += slopes[u]*(abs(d)>=w ? abs(d)/2 : w*(3+6(d/w)^2-(d/w)^4)/16)
                iszero(d) && push!(labels[u],length(P)+1)
            end
            damage && i==-3 && j==3 && (z+=.001)
            push!(P,SVector(x+.218y,y-.1x,z))
            if i<11 && j<9
                a = length(P)
                b,c,d = a+1,a+23,a+24
                append!(F,rand(rng,Bool) ? ((a,b,c),(b,d,c)) : ((a,b,d),(a,d,c)))
            end
        end
        return P,F,labels
    end

    function trained_paths(P,F)
        a = MeshAnalysis(P,F)
        g = only(a.groups)
        S0 = g.sheet
        @test S0!==nothing
        m = g.profile.base.mesh
        X = first(S.chart(m))
        topology = S.connectivity(m)
        paths = S.path_charts(X,topology)
        x,y,z = ntuple(j -> [p[j] for p in X],3)
        B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
        selected = S.joint_shoulders(X,paths,B,z)
        # Recover input point numbers from full sides of the assembly.
        by_edge = Dict(i=>k for (k,i) in g.mapping)
        mapped(k) = minmax(a.panels.edges[by_edge[S0.input[k]]]...)
        edges = Set{NTuple{2,Int}}()
        for i in selected
            line = paths[i].line
            for (p,q) in zip(line,Iterators.drop(line,1))
                push!(edges,mapped(topology.index[minmax(p,q)]))
            end
        end
        return edges
    end

    function check_estimate(P,F,rows)
        a = MeshAnalysis(P,F)
        g = only(a.groups)
        s = g.sheet
        @test s!==nothing
        m = g.profile.base.mesh
        X = first(S.chart(m))
        graph = S.connectivity(m)
        previous = BitSet[]
        S.fold(X,graph,S.path_charts(X,graph),previous)
        @test s.rounded[1:length(previous)]==previous
        # Disable just the additional row fit on the same assembly.
        sampled = map(w -> decide(a,w),(3.,1.2))
        resize!(s.rounded,length(previous))
        count_changed = 0
        for (w,p) in zip((3.,1.2),sampled)
            b = decide(a,w)
            @test b.decision==p.decision && b.reason==p.reason
            @test all(b.ray .| .!p.ray)
            changed = findall(b.ray .!= p.ray)
            @test all(i -> p.decision[i]===:undecided && minmax(p.edges[i]...) in rows,changed)
            count_changed += length(changed)
        end
        return count_changed
    end

    total = 0
    for seed in (271,519), bits in 0:7
        rounded = [i for i in 1:3 if !iszero(bits & (1<<(i-1)))]
        P,F,tracks = sheet_with_crossings(seed,rounded)
        expected = Set((a,b) for j in rounded for (a,b) in zip(tracks[j],Iterators.drop(tracks[j],1)))
        @test trained_paths(P,F)==expected
        total += check_estimate(P,F,expected)
        n = length(P)
        moved = [8SVector(p[3],-p[1],p[2]) for p in reverse(P)]
        reversed = [map(i -> n+1-i,reverse(f)) for f in reverse(F)]
        @test trained_paths(moved,reversed)==Set((n+1-b,n+1-a) for (a,b) in expected)
        if bits==7
            Q,U,_ = sheet_with_crossings(seed,rounded; damage=true)
            @test isempty(trained_paths(Q,U))
        end
    end

    @test total>0

    # A rigid motion with matching units preserves the estimate for
    # the original coordinate precision. Close to a remote origin the
    # rounding budget alone can exceed the full residual threshold.
    function test_input_precision()
        P,F,_ = sheet_with_crossings(519,1:3)
        for shift in (0.,2.0^14,2.0^26), k in (-440,0,440)
            Q = [ldexp.(p+SVector(shift,-shift,shift),k) for p in P]
            a = MeshAnalysis(Q,F)
            g = only(a.groups)
            m = g.profile.base.mesh
            X,r = S.chart(m)
            power = g.power+g.profile.base.power
            bound = S.binary64_radius(Q,power)
            exact = maximum(norm(ldexp.(BigFloat.(p),power-53)) for p in Q)
            @test abs(BigFloat(bound)-exact)<=4eps(bound)
            @test (sqrt(length(X))*bound<r*S.TIE)==(shift<2.0^26)
            if shift==2.0^26
                graph = S.connectivity(m)
                previous = BitSet[]
                S.fold(X,graph,S.path_charts(X,graph),previous)
                @test only(a.groups).sheet.rounded==previous
            end
        end
        for k in (800,1010,1050)
            p = SVector(ldexp(1.,-k),0.,0.)
            @test S.binary64_radius([p],k) >= ldexp(eps(0.),k-1)
        end
    end
    test_input_precision()

    # A perturbation away from both rows can look like a systematic
    # lift on the first. Project its extrapolation weights off those
    # of the second row. Both corners are sharp.
    function check_perturbations()
        y = collect(-5:5).*1.4
        B = hcat([y.^i for i in 0:4]...,abs.(y.-y[4])/2,abs.(y.-y[8])/2)
        other = setdiff(1:11,[4,8])
        H = B[[4,8],:]*pinv(B[other,:])
        t,w = H[1,:],H[2,:]
        v = t-(dot(t,w)/dot(w,w))*w
        v ./= maximum(abs,v)
        @test dot(t,v)>2
        @test abs(dot(w,v))<1e-10
        rng = Xoshiro(462)
        F = NTuple{3,Int}[]
        for j in 0:9, i in 1:22
            a = 23j+i
            b,c,d = a+1,a+23,a+24
            append!(F,rand(rng,Bool) ? ((a,b,c),(b,d,c)) : ((a,b,d),(a,d,c)))
        end
        for fraction in (0.,.05,.25,.5,.9)
            delta = zeros(11)
            delta[other] .= -fraction*13*S.TIE.*v
            P = [SVector(Float64(x),y[j],.006abs(y[j]-y[4])-.004abs(y[j]-y[8])+
                         .0001x^2+.00004y[j]^2+delta[j]) for j in 1:11 for x in -11:11]
            @test length(y)==11 && size(B)==(11,7)
            @test isempty(trained_paths(P,F))
        end
    end
    check_perturbations()
end
