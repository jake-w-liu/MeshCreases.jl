@testset "A single affine coordinate through rounded stations" begin
    # Intersect the independent bounds on the slope from every
    # pair. This test uses adjacent Float32 numbers directly.
    function slope_ok(t,y)
        Q(x) = Rational{BigInt}(x)
        low(x) = (Q(x)+Q(prevfloat(x)))/2
        high(x) = (Q(x)+Q(nextfloat(x)))/2
        slopes = [( (low(y[j])-high(y[i]))/(t[j]-t[i]),
                    (high(y[j])-low(y[i]))/(t[j]-t[i]) )
                  for i in eachindex(t) for j in i+1:length(t)]
        return maximum(first,slopes)<minimum(last,slopes)
    end
    hi = Float64(floatmax(Float32))
    @test isnothing(MC.export_cell(2hi))
    @test isnothing(MC.export_cell(2.0^-150))
    @test isnothing(MC.export_cell(1+2.0^-25))
    @test isnothing(MC.export_cell(nextfloat(1.)))
    @test MC.export_cell(0.)==(-1,1)==MC.export_cell(-0.)
    @test MC.export_cell(2.0^-149)==(1,3)
    @test MC.export_cell(-2.0^-149)==(-3,-1)
    @test MC.export_cell(hi)==reverse(map(-,MC.export_cell(-hi)))
    @test MC.export_cell(-1.)==(-(big(1)<<150)-(big(1)<<126),-(big(1)<<150)+(big(1)<<125))
    @test !MC.common_coordinate([0,1,2],[0.,2.0^-149,0.])
    @test !MC.common_coordinate([0,1,2],[0.,.1,0.])
    rng=Xoshiro(625424)
    for e in (-145,-127,-65,-1,0,1,89,124), n in (3,4,11,17), shift in (-4,-1,0,1,4)
        t = sort!(randperm(rng,1024)[1:n])
        v = [Float32(ldexp((k-513)/512,e)) for k in t]
        for k in eachindex(v)
            @test MC.export_cell(Float64(v[k])) ==
                  map(x -> BigInt(ldexp(Float64(x)+Float64(v[k]),149)), (prevfloat(v[k]),nextfloat(v[k])))
        end
        v[2] = nextfloat(v[2],shift)
        expected = slope_ok(t,v)
        @test MC.common_coordinate(t,Float64.(v))==expected
        @test MC.common_coordinate(-reverse(t),Float64.(reverse(v)))==expected
    end
end

@testset "Strict feasibility and convex combinations" begin
    rng = Xoshiro(57714)
    for bits in (2,30,136), step in 1:12
        # All normals lie in the positive half-space of a given
        # direction. Opposite coordinate signs and repeated rows
        # exercise zero pivots and tied ratios.
        direct = BigInt.(shuffle(rng,[-3,1,1,-1,0]))
        a = Vector{BigInt}[]
        for i in 1:16
            v = BigInt.(rand(rng,-4:4,5))
            u = dot(direct,v)
            iszero(u) && (v .+= direct)
            u<0 && (v = -v)
            v .*= big(1)<<rand(rng,0:bits)
            push!(a,[v;big(-1)])
        end
        push!(a,copy(first(a)))
        z = MC.rail_solution(a)
        @test z!==nothing && z[end]>0 && all(x -> dot(x,z)>=0,a)
        # Add the negative sum of two generators. Equal positive
        # weights on the three now give the origin.
        push!(a,[-a[1][1:5]-a[2][1:5];big(-1)])
        @test MC.rail_solution(shuffle(rng,a))===nothing
    end
end

@testset "Unequal stations on a rounded straight line" begin
    # Every original affine coordinate has an exact rational value.
    # Exclude midpoint ties from the constructive positive controls.
    rng = Xoshiro(34099)
    for n in (6,19,71), p in (-122,-11,0,84), mask in 0:7
        r = big(2)//big(1)
        t = sort!(randperm(rng,1024)[1:n])
        direction = [iszero(mask & (1<<(k-1))) ? k+1 : -k-1 for k in 1:3]
        exact = [[(direction[k]*j+211k)*r^p/1031 for k in 1:3] for j in t]
        X = [Point(Float32.(x)) for x in exact]
        @test all(exact[i][k]*r^150 < last(MC.export_cell(X[i][k])) &&
                  exact[i][k]*r^150 > first(MC.export_cell(X[i][k]))
                  for i in eachindex(X), k in 1:3)
        @test MC.uneven_rail(X)
        @test MC.uneven_rail(reverse(X))
        # Preserve monotonicity but shift a single middle coordinate
        # by one tenth of the smallest step. No line through the end
        # boxes can account for the offset in this resolved coordinate.
        i = n÷2
        X[i] += Point(ldexp(1.,p-13),0.,0.)
        X[i] = Point(Float32.(X[i]))
        @test !MC.uneven_rail(X)
        @test !MC.uneven_rail(reverse(X))
    end
end

@testset "A shell with two differently rounded paths on one crease" begin
    for (m,n) in ((5,7),(7,4),(11,13)), s in (1.,1/128), flipped in (false,true)
        X = Point[(-1,0,0),(1,0,0),(0,1,0),(0,0,1)]
        F = NTuple{3,Int}[]
        stations = [1,2]
        for (count,v) in ((m,3),(n,4))
            last = 1
            for j in 1:count
                if j==count
                    k = 2
                else
                    u = -1+2j/count
                    push!(X,Point(u,0.,0.))
                    k = length(X)
                    push!(stations,k)
                end
                push!(F,(last,k,v))
                last = k
            end
        end
        append!(F,[(1,3,4),(2,4,3)])
        # Independent uniform stations, rounded after a change of frame.
        R = (@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3
        X = Point[Point(Float32.(s*(R*v+Point(.25,-.5,.375)))) for v in X]
        flipped && reverse!(F)
        a = MeshAnalysis(X,F)
        rim = first.(flipped ? a.panels.sides[3:end] : a.panels.sides[1:end-2])
        order = sort(stations,by=i->dot(X[i]-X[1],X[2]-X[1]))
        required = Set(minmax(i,j) for (i,j) in zip(order,order[2:end]))
        @test length(required)==m+n-1
        @test length(only(a.groups).profile.base.mesh.facets)==2(m+n)
        for w in (.02s,.7s)
            d = decide(a,w)
            @test all(==(:undecided),d.decision[rim])
            @test all(d.ray[rim])
            for rays in (ray_segments(a,w),ray_segments(a,d.ray))
                pairs = [(e,src) for (e,src) in zip(rays.edges,rays.sources)
                         if !isdisjoint(src,rim)]
                @test length(pairs)==length(required)
                @test Set(first.(pairs))==required
                @test all(p -> length(last(p))==2,pairs)
            end
        end
    end
end

@testset "An uneven joint exported in single precision" begin
    for flat in (true,false), backward in (false,true)
        X = Point[(0,0,0),(1,0,0),(0,1,0),flat ? (0,-1,0) : (0,0,1)]
        F = NTuple{3,Int}[]
        stations = [1,2]
        for (steps,v) in ((2:2:14,3),(1:2:15,4))
            tail = 1
            for i in steps
                push!(X,Point(i/16.,0.,0.))
                head = length(X)
                push!(stations,head)
                push!(F,(tail,head,v))
                tail = head
            end
            push!(F,(tail,2,v))
        end
        push!(X,Point(0.,-.5,-.8))
        r=length(X)
        append!(F,[(1,3,r),(3,2,r),(2,4,r),(4,1,r)])
        order = sort(stations,by=i->X[i][1])
        R = (@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3
        X = [Point(Float32.(R*x+Point(.25,-.5,.375))) for x in X]
        backward && reverse!(F)
        @test MC.uneven_rail(view(X,order))
        a = MeshAnalysis(X,F)
        rim = first.(backward ? a.panels.sides[5:end] : a.panels.sides[1:end-4])
        d = decide(a,2.0^-27)
        @test all(==(:undecided),d.decision[rim])
        @test all(==(!flat),d.ray[rim])
        mask = falses(length(d.ray))
        mask[rim] .= true
        h = ray_segments(a,mask)
        @test length(h.edges)==16 && all(z -> length(z)==2,h.sources)
        @test Set(h.edges)==Set(minmax(u,v) for (u,v) in zip(order,order[2:end]))
    end
end

@testset "Do not sew parallel lips between common tips" begin
    for flat in (true,false), cap in (true,false), tilt in (false,true)
        X = Point[(-1,0,0),(1,0,0),(0,1,0),flat ? (0,-1,0) : (0,0,1)]
        F = NTuple{3,Int}[]
        g = 2.0^-24
        for (count,v) in ((5,3),(7,4))
            tail = 1
            for j in 1:count
                k = 2
                if j<count
                    push!(X,Point(-1+2j/count,0,0)+g*X[v])
                    k = length(X)
                end
                push!(F,(tail,k,v))
                tail = k
            end
        end
        if cap
            push!(X,Point(0.,-.5,-.8))
            r = length(X)
            append!(F,[(1,3,r),(3,2,r),(2,4,r),(4,1,r)])
        end
        if tilt
            R = (@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3
            X = [R*v+Point(.25,-.5,.375) for v in X]
        end
        a = MeshAnalysis(X,F)
        rim = first.(a.panels.sides[1:12])
        @test length(only(a.groups).profile.base.mesh.facets)==length(F)
        d = decide(a,g/8)
        @test all(==(:undecided),d.decision[rim])
        @test all(d.ray[rim])
        for indices in (rim[1:5],rim[6:12],rim)
            mask = falses(length(d.ray))
            mask[indices] .= true
            h = ray_segments(a,mask)
            @test Set(h.edges)==Set(d.edges[indices])
            @test all(s -> length(s)==1,h.sources)
        end
    end
end

@testset "Interior gap samples and a rounded change of origin" begin
    for depth in (.75, .375), flat in (false,true), h in (1.6e-6,1.600001e-6)
        X=NTuple{3,Float64}[]; F=NTuple{3,Int}[]; R=NTuple{2,Int}[]
        for (sign,xx) in ((1,(-1.1,-.6,0.,.6,1.1)),(-1,(-.8,-.53,0.,.53,.8)))
            n=length(X)
            for x in xx
                push!(X,(x,sign*((flat || iszero(x)) ? h : .2e-6),0.))
            end
            push!(X,(0.,sign*depth,0.))
            for i in n+1:n+4
                push!(R,(i,i+1))
                push!(F,sign==1 ? (i,i+1,n+6) : (i+1,i,n+6))
            end
        end
        a=MeshAnalysis(X,F)
        s=decide(a,.44)
        ids=[only(findall(==(r),s.edges)) for r in R]
        # The shorter chord is 1.6. For h=1.6e-6 the x-axis fits
        # every input sample. Subtracting the remote apex can round
        # this exact width to opposite sides of the tolerance.
        expected = h == 1.6e-6 ? Int[] : [1,4]
        @test findall(s.ray[ids]) == expected
        @test all(==(:undecided),s.decision[ids])
        @test all(==(:joint),s.reason[ids])
    end
end

@testset "A closed shell near an open sheet or a slit" begin
    # The rounded ridge is within one shell. A separate opening
    # must neither break its paired intervals nor share their cuts.
    function sample_rims!(X,F,p,gap)
        middle = (X[p]+X[p+1])/2
        for (m,tip) in ((5,p+2),(7,p+3))
            tail = p
            for k in 1:m
                u = p+1
                if k<m
                    sample = ((m-k)*X[p]+k*X[p+1])/m
                    push!(X,sample+gap*(X[tip]-middle))
                    u = length(X)
                end
                push!(F,(tail,u,tip))
                tail = u
            end
        end
    end
    for sheet in (:slit,:panel,:pair,:thin,:pinched), backwards in (false,true), scale in (0.125,4.)
        X = Point[(-1,0,0),(1,0,0),(0,1,0),(0,0,1)]
        F = NTuple{3,Int}[]
        sample_rims!(X,F,1,0.)
        append!(F,[(1,3,4),(2,4,3)])
        R = (@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3
        X = Point[Point(Float32.(R*v+Point(.25,-.5,.375))) for v in X]
        n = length(X)
        a = X[argmax(p[3] for p in X)]+Point(0.,0.,.02)
        if sheet==:slit
            append!(X,[a+q for q in Point[(-1,0,0),(1,0,0),(0,1,0),(0,-1,0)]])
            sample_rims!(X,F,n+1,2.0^-24)
        else
            append!(X,[a+q for q in Point[(-.12,-.12,0),(.12,-.12,0),(0.,.12,0)]])
            push!(F,(n+1,n+2,n+3))
            h = 2.0^-25
            if sheet==:pair
                append!(X,[X[n+1]-Point(0.,h,0.),X[n+2]-Point(0.,h,0.),a+Point(0.,-.30,0.)])
            elseif sheet==:thin
                append!(X,[a+q for q in Point[(-.12,-.14,0),(.12,-.14,0),(.12,-.14-h,0)]])
            elseif sheet==:pinched
                append!(X,[X[n+1]-Point(0.,h,0.),X[n+1]-Point(0.,2h,0.),a+Point(-.2,-.4,0.)])
            end
            sheet==:panel || push!(F,(n+4,n+5,n+6))
        end
        @test minimum(p[3] for p in X[n+1:end])>maximum(p[3] for p in X[1:n])
        X .*= scale
        backwards && reverse!(F)
        A = MeshAnalysis(X,F)
        @test length(A.groups)==1
        original(i) = backwards ? length(F)+1-i : i
        rim = [A.panels.sides[original(i)][1] for i in 1:12]
        order = sort([1;2;5:n],by=i -> dot(X[i]-X[1],X[2]-X[1]))
        required = Set(minmax(i,j) for (i,j) in zip(order,order[2:end]))
        w = scale*2.0^-27
        b = decide(A,w)
        @test all(==(:undecided),b.decision[rim])
        @test all(b.ray[rim])
        other = sheet==:slit ? [b.sides[original(i)][1] for i in 15:26] :
                       collect(b.sides[original(15)])
        if sheet in (:slit,:panel)
            @test all(b.ray[other])
        end
        for r in (ray_segments(A,w),ray_segments(A,b.ray))
            function check(edges,want,count)
                pairs = [(e,q) for (e,q) in zip(r.edges,r.sources) if !isdisjoint(edges,q)]
                @test length(pairs)==length(want)
                @test Set(first.(pairs))==want
                @test all(p -> length(last(p))==count && issubset(last(p),edges),pairs)
            end
            check(rim,required,2)
            if sheet in (:slit,:panel)
                check(other,Set(b.edges[other]),1)
            end
        end
    end
end

@testset "The same export can describe a slit or a shared side" begin
    # Both paths sample the same straight line before rounding.
    # Read literally, one stored path stays below the other.
    unit = 2.0^-23
    sample(x) = Point(Float32(x),Float32(1.5+(8x-5/11)*unit),0)
    X = Point[(.5,2.,0.)]
    append!(X,sample.(collect(0:8)./8))
    append!(X,Point[(1.,2.5,0.),(0.,2.5,0.),(.5,1.,0.)])
    append!(X,sample.(collect(1:8)./9))
    append!(X,Point[(1.,.5,0.),(0.,.5,0.),(.5,2.5,.5),(0.,2.5,1.),(1.,2.5,1.),
                    (.5,1.5,1.),(0.,.5,1.),(1.,.5,1.),(.5,.5,.5),(0.,1.5,.5),(1.,1.5,.5)])
    p,q = collect(2:10), [2;14:21;10]
    @test all(i -> X[i][2]==1.5+8unit*X[i][1],p)
    @test all(i -> X[i][2]<1.5+8unit*X[i][1],q[2:end-1])
    F = NTuple{3,Int}[]
    for (center,path) in ((1,[p;11;12]),(13,[q;22;23]),(24,[12,25,26,11]),
                          (27,[25,28,29,26]),(30,[28,23,22,29]),
                          (31,[2,12,25,28,23]),(32,[10,11,26,29,22]))
        for (a,b) in zip(path,circshift(path,-1))
            push!(F,(a,b,center))
        end
    end
    @test length(F)==45
    for faces in (F,reverse(F))
        h = facet_segments(X,faces)
        borders = findall(==(:boundary),h.kind)
        want = Set(minmax(i,j) for path in (p,q) for (i,j) in zip(path,path[2:end]))
        @test length(borders)==length(want)==17
        @test Set(h.edges[borders])==want
        @test all(i -> length(h.sources[i])==length(h.incidence[i])==1,borders)
        d = analyze_edges(X,faces,2.0^-28)
        @test all(i -> d.decision[only(h.sources[i])]==:undecided,borders)
    end
end
