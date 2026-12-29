@testset "Repeated planar interfaces in a taper" begin
    # Near the apex the first two rows have samples on the outer
    # rails only. Farther down, each face acquires interior samples.
    function taper(n, wall)
        X = [(0.,0.,1.08)]
        F = NTuple{3,Int}[]
        ridge = Set{Tuple{Int,Int}}()
        point(t) = (cospi(2t/n),sinpi(2t/n),0.)
        tip = first(X)
        below = [[1] for _ in 1:n]
        for k in 1:7
            r = k/7
            m = wall==:rails ? 1 : cld(3k,7)
            current = [Int[] for _ in 1:n]
            for i in 1:n, j in 0:m-1
                a,b = point(i-1),point(i)
                v = wall==:round ? point(i-1+j/m) : a .+ (j/m).*(b.-a)
                push!(X, tip .+ r.*(v.-tip))
                push!(current[i],length(X))
            end
            for i in 1:n
                A,B = below[i],current[i]
                push!(B,first(current[mod1(i+1,n)]))
                push!(ridge,minmax(first(A),first(B)))
                u = v = 1
                while u<length(A) || v<length(B)
                    if u<length(A) && (v==length(B) || (2u-1)*m <= (2v-1)*(length(A)-1))
                        push!(F,(A[u],B[v],A[u+1]))
                        u += 1
                    else
                        push!(F,(A[u],B[v],B[v+1]))
                        v += 1
                    end
                end
            end
            below = current
        end
        push!(X,(0.,0.,0.))
        for row in below, (u,v) in zip(row,row[2:end])
            push!(F,(length(X),v,u))
            push!(ridge,minmax(u,v))
        end
        return X,F,ridge
    end
    for wall in (:panels,:rails,:round)
        X,F,ridge = taper(10,wall)
        # A circular cone also passes through every sample in :rails.
        for moved in (false,true)
            shift((x,y,z)) = Float64.(Float32.((2x+2y-z+4, -2x+y-2z, -x+2y+2z-3)))
            Y,T = moved ? (shift.(X),reverse.(reverse(F))) : (X,F)
            a = MeshAnalysis(Y,T)
            g = only(a.groups)
            votes = abs.(g.exterior) .== MC.PLATE_RIDGE
            @test any(votes) == (wall==:panels)
            if wall==:panels
                for w in (.075,1.2)
                    s = decide(a,moved ? 3w : w)
                    @test all(i -> s.ray[i]==(minmax(s.edges[i]...) in ridge),eachindex(s.ray))
                    @test any(i -> s.ray[i] && s.decision[i]===:undecided,eachindex(s.ray))
                    # The first two rows also sample a circular cone.
                    # A transverse point first appears in the third.
                    upper = findall(s.edges) do (u,v)
                        minmax(u,v) in ridge && min(X[u][3],X[v][3])>0.7
                    end
                    @test length(upper)==20
                    @test all(s.ray[upper])
                    @test all(==(:undecided),s.decision[upper])
                    @test length(g.unsupported)==20
                end
            end
        end
    end
end

@testset "A distant sample inside a face does not resolve a tip" begin
    # Triangulate each face as a fan. Every segment of a ridge has
    # an interior site opposite it, even when all such sites are far
    # below the segment. Vary only the station of those sites.
    for n in (8,11), station in (3/8,5/8,7/8), turned in (false,true)
        tip = SVector(.12,-.17,1.13)
        X = [tip]
        F = NTuple{3,Int}[]
        function add!(x)
            push!(X,x)
            return length(X)
        end
        function disk!(center,loop)
            c = add!(center)
            for (u,v) in zip(loop,circshift(loop,-1))
                push!(F,(u,v,c))
            end
        end
        ends = [SVector(.9cospi(2i/n),1.2sinpi(2i/n),0.) for i in 1:n]
        runs = [[1; [add!(tip+j/4*(x-tip)) for j in 1:4]] for x in ends]
        base = Int[]
        for i in 1:n
            j = mod1(i+1,n)
            center = (ends[i]+ends[j])/2
            edge = [last(runs[i]);[add!(ends[i]+k/4*(ends[j]-ends[i])) for k in 1:3]]
            append!(base,edge)
            disk!(tip+station*(center-tip),[runs[i][1:end-1];edge;reverse(runs[j][2:end])])
        end
        disk!(zero(tip),reverse(base))
        if turned
            X = [Float64.(Float32.(SVector(v[3]+2,v[1]-1,v[2]+3))) for v in X]
            F = reverse.(reverse(F))
        end
        a = MeshAnalysis(X,F)
        g = only(a.groups)
        selected = Set(minmax(g.original[i],g.original[j]) for (i,j) in g.profile.base.mesh.edges[collect(g.unsupported)])
        wanted = Set(minmax(run[j],run[j+1]) for run in runs for j in 1:4 if j/4<station)
        @test selected==wanted
        @test length(wanted)==n*floor(Int,4station)
        for w in (.05,.48)
            s = decide(a,w)
            ids = findall(e -> minmax(e...) in wanted,s.edges)
            @test length(ids)==length(wanted)
            @test all(==(:undecided),s.decision[ids])
        end
    end
end

@testset "A nonplanar ring around a corner" begin
    # The two poles are at z = ±2. The four other corners alternate
    # in height. The first sample inside each adjacent face is at
    # unit depth. A plane at this depth meets alternating ridges
    # before or after their second subdivision.
    for h in (0.,.25,-.25), moved in (false,true)
        X = [SVector(0.,0.,2.),SVector(0.,0.,-2.),
             SVector(1.,0.,h), SVector(0.,1.,-h),
             SVector(-1.,0.,h), SVector(0.,-1.,-h)]
        F = NTuple{3,Int}[]
        lines = Dict{Tuple{Int,Int},Vector{Int}}()
        function side(i,j)
            ids = get!(lines,minmax(i,j)) do
                a,b = minmax(i,j)
                ids = [a]
                for k in 1:3
                    push!(X, X[a]+k/4*(X[b]-X[a]))
                    push!(ids,length(X))
                end
                push!(ids,b)
            end
            return i<j ? ids : reverse(ids)
        end
        for pole in 1:2, i in 3:6
            u,v = i, i==6 ? 3 : i+1
            if pole==2
                u,v = v,u
            end
            push!(X,X[pole]/2+(X[u]+X[v])/4)
            center = length(X)
            for path in (side(pole,u),side(u,v),side(v,pole))
                for j in 1:4
                    push!(F,(center,path[j],path[j+1]))
                end
            end
        end
        expected = Set{Tuple{Int,Int}}()
        for pole in 1:2, i in 3:6
            ids = side(pole,i)
            push!(expected,minmax(ids[1],ids[2]))
            if X[pole][3]*X[i][3]>0
                push!(expected,minmax(ids[2],ids[3]))
            end
        end
        if moved
            X = [SVector(v[2]+3,v[3]-4,v[1]+1) for v in X]
            F = reverse.(reverse(F))
        end
        a = MeshAnalysis(X,F)
        g = only(a.groups)
        withheld = Set(minmax(g.original[i],g.original[j])
                       for (i,j) in g.profile.base.mesh.edges[collect(g.unsupported)])
        @test length(expected)==(iszero(h) ? 8 : 12)
        @test issubset(expected,withheld)
        for w in (.0625,.5)
            s = decide(a,w)
            rows = findall(e -> minmax(e...) in expected,s.edges)
            @test length(rows)==length(expected)
            @test all(s.ray[rows])
            @test all(==(:undecided),s.decision[rows])
        end
    end
end

@testset "Sparse subdivision at the far rim of a sampled tip" begin
    # The common oblique cone admits a smooth tip through s=.695.
    # Its transverse samples are all at depths s>.80.
    # A whole chord at the base must prevent voting while retaining the guard.
    function sparse_rim(n,mode)
        A=SVector(0.15,-0.21,1.4)
        X=[A]; F=NTuple{3,Int}[]
        labels=Dict{NTuple{2,Int},Int}()
        ring=map(1:n) do i
            t=(i+.061sin(4pi*i/n))/n
            SVector(1.3cospi(2t),.9sinpi(2t),0.)
        end
        put(v)=(push!(X,v);length(X))
        mark(i,j,k)=(labels[minmax(i,j)] = k)
        h=(.22,.40,.695,1.)
        rows = [[1;[put(A+s*(B-A)) for s in h]] for B in ring]
        for row in rows,k in 1:4
            mark(row[k],row[k+1],k)
        end
        base=Int[]
        function fan(v,L)
            c=put(v)
            for i in eachindex(L)
                push!(F,(L[i],L[mod1(i+1,length(L))],c))
            end
        end
        for i in 1:n
            j=mod1(i+1,n)
            m=(mode==:bare || mode==:one && i==3) ? 1 : 3
            edge=[rows[i][end];[put(ring[i]+(k/m)*(ring[j]-ring[i])) for k in 1:m-1];rows[j][end]]
            for k in 1:m
                mark(edge[k],edge[k+1],5)
            end
            append!(base,edge[1:end-1])
            b=.41+.09*sinpi(i*2/n)
            mid=ring[i]+b*(ring[j]-ring[i])
            c=A+(.82+.019cospi(i*2/n))*(mid-A)
            fan(c,[rows[i][1:4];edge;rows[j][4:-1:2]])
        end
        fan(SVector(0.,0.,0.),reverse(base))
        return X,F,labels
    end
    for mode in (:one,:bare)
        X,F,labels=sparse_rim(12,mode)
        a=MeshAnalysis(X,F)
        g=only(a.groups)
        @test length(g.unsupported)==36
        @test all(iszero,g.exterior)
        s=decide(a,.049)
        wanted=findall(e->1<=get(labels,minmax(e...),0)<=3,s.edges)
        @test length(wanted)==36
        @test all(==(:undecided),s.decision[wanted])
        @test all(i->s.ray[i]==haskey(labels,minmax(s.edges[i]...)),eachindex(s.edges))
    end
end

@testset "Unequal sampling on a convex shell" begin
    function cube_shell(missing)
        X = [Point(x,y,z) for z in (-1,1) for y in (-1,1) for x in (-1,1)]
        F = NTuple{3,Int}[]
        mid = Dict{NTuple{2,Int},Int}()
        for face in ((1,3,4,2),(5,6,8,7),(1,2,6,5),(3,7,8,4),(1,5,7,3),(2,4,8,6))
            push!(X,sum(i->X[i],face)/4)
            center = length(X)
            for i in eachindex(face)
                p,q = face[i],face[mod1(i+1,4)]
                pair = minmax(p,q)
                if pair in missing
                    push!(F,(center,p,q))
                else
                    k = get!(mid,pair) do
                        push!(X,(X[p]+X[q])/2)
                        length(X)
                    end
                    push!(F,(center,p,k),(center,k,q))
                end
            end
        end
        return X,F
    end

    for missing in ((), ((1,2),), ((1,3),(5,7),(3,7),(2,6))), moved in (false,true)
        X,F = cube_shell(missing)
        if moved
            X = [Point(2x+2y-z+4,-2x+y-2z,-x+2y+2z-3)/3000 for (x,y,z) in X]
            F = [(c,b,a) for (a,b,c) in reverse(F)]
        end
        E = Evidence(X,F)
        planes = MC.SurfaceModels.plates(E)
        @test length(planes.vertices)==6
        n = length(E.mesh.edges)
        result = zeros(Int8,n)
        MC.plate_ridges!(result,BitSet(),E,planes,fill(:unresolved,n),falses(n),falses(n))
        @test count(>(0),result)==2*(12-length(missing))
        for (e,(u,v)) in enumerate(E.mesh.edges)
            if E.flat[e]
                @test result[e]==(isempty(missing) ? -MC.PLATE_RIDGE : 0)
            elseif minmax(u,v) in missing
                @test iszero(result[e])
            else
                @test result[e]==MC.PLATE_RIDGE
            end
        end
    end
end

@testset "Continuation of polygonal vault ridges" begin
    # A smooth profile in each sector. Adjacent sectors meet along
    # ridges, whereas the chords between their stations are seams.
    function vault_mesh(n,mode)
        tip = Point(0,0,1)
        X = [tip]
        F = NTuple{3,Int}[]
        function add!(p)
            push!(X,p)
            return length(X)
        end
        function ring(level)
            r = sinpi(level/16)
            z = mode==:cone ? 1-r : cospi(level/16)
            point(t) = Point(r*cospi(2t/n),r*sinpi(2t/n),z)
            function corner(i)
                p = point(mod(i,n))
                mode==:shift && level==2 && mod(i,n)==0 ? p+Point(.013,.021,0) : p
            end
            strips = Vector{Int}[]
            for i in 1:n
                # Unequal subdivisions both around and between stations.
                m = 2+mod(i+level,3)
                mode==:rails && (m=1)
                mode==:short && level==2 && i==1 && (m=1)
                line = Int[]
                for j in 0:m-1
                    t = (j/m)^1.1
                    v = if mode==:round
                        point(i-1+t)
                    else
                        (1-t)*corner(i-1)+t*corner(i)
                    end
                    push!(line,add!(v))
                end
                push!(strips,line)
            end
            for i in 1:n
                push!(strips[i],first(strips[mod1(i+1,n)]))
            end
            return strips
        end
        rows = [ring(k) for k in 1:8]
        for side in first(rows), j in 2:length(side)
            push!(F,(1,side[j-1],side[j]))
        end
        for k in 2:length(rows), i in 1:n
            a,b = rows[k-1][i],rows[k][i]
            p = q = 1
            while p<length(a) || q<length(b)
                if q==length(b) || (p<length(a) && p*(length(b)-1)<q*(length(a)-1))
                    push!(F,(a[p],b[q],a[p+1]))
                    p += 1
                else
                    push!(F,(a[p],b[q],b[q+1]))
                    q += 1
                end
            end
        end
        center = add!(Point(0,0,0))
        for side in last(rows), j in 2:length(side)
            push!(F,(center,side[j],side[j-1]))
        end
        mode==:gap && popfirst!(F)
        mode==:flat && (X[1]=Point(0,0,X[2][3]))
        pairs = [(first(rows[1][i]),first(rows[2][i])) for i in 1:n]
        return X,F,pairs
    end

    for (n,scale,moved) in ((5,1.,false),(7,.001,true),(6,1000.,true))
        X,F,ridges = vault_mesh(n,:vault)
        ids = collect(eachindex(X))
        if moved
            # Change units, rotate, translate, permute vertices, and
            # reverse both triangle order and winding.
            move((x,y,z)) = Point(2x+2y-z+4,-2x+y-2z,-x+2y+2z-3)/3
            order = vcat(length(X):-2:1,length(X)-1:-2:1)
            ids = invperm(order)
            X = [scale*move(X[i]) for i in order]
            F = [(ids[c],ids[b],ids[a]) for (a,b,c) in reverse(F)]
        end
        expected = Set((minmax(ids[1],ids[u]),minmax(ids[u],ids[v])) for (u,v) in ridges)
        A = MeshAnalysis(X,F)
        g = only(A.groups)
        E = g.profile.base
        proposals = MC.tip_continuations(E,MC.SurfaceModels.plates(E))
        source(e) = minmax(map(i->g.original[i],E.mesh.edges[e])...)
        @test length(proposals)==1
        @test Set((source(i),source(j)) for fan in proposals for (i,j) in fan)==expected

        # Changing a hypothesis must leave the ray and the mark as
        # separate outputs. A cone through a single section is ambiguous.
        s = decide(A,.08scale)
        index = Dict(minmax(edge...)=>i for (i,edge) in enumerate(s.edges))
        @test all(pair->s.ray[index[last(pair)]],expected)
        @test all(pair->s.ray[index[first(pair)]],expected)
        @test all(pair->s.decision[index[first(pair)]]!==:seam,expected)
    end

    # No straight samples, no transverse samples, an unsupported second
    # chord, a displaced corner, a constant slope, a hole, or no tip.
    for mode in (:round,:rails,:short,:shift,:cone,:gap,:flat)
        X,F,_ = vault_mesh(6,mode)
        E = Evidence(X,F)
        @test isempty(MC.tip_continuations(E,MC.SurfaceModels.plates(E)))
    end
end

@testset "A fan needs independent support at the requested wavelength" begin
    # The second fan could borrow an anchor from the first if applied
    # sequentially. The internal mesh uses the reverse of the input order.
    function example()
        edges = [(i,i+1) for i in 1:10]
        reverse_edge(i) = 11-i
        mesh = (; edges, turns=fill(.25,10))
        E = (; mesh, parts=[(i,reverse_edge(i)) for i in eachindex(edges)])
        s = (; edges, ray=BitVector(i in (4,5,6,10) for i in eachindex(edges)),
             decision=fill(:undecided,10), ruling=falses(10), reason=fill(:facets,10))
        fan = [(reverse_edge(i),reverse_edge(i+3)) for i in 1:3]
        next = [(reverse_edge(7),reverse_edge(1)), (reverse_edge(8),reverse_edge(4)),
                (reverse_edge(9),reverse_edge(10))]
        return s,E,[fan,next]
    end
    for order in ((1,2),(2,1))
        s,E,fans = example()
        MC.continue_rays!(s,E,[fans[i] for i in order],.05)
        @test findall(s.ray)==[1,2,3,4,5,6,10]
        @test all(==(:undecided),s.decision)
        @test all(==(:facets),s.reason)
    end
    for obstruction in (:anchor,:seam,:ruling,:weak,:wave,:partial,:repeat,:split)
        s,E,fans = example()
        obstruction==:anchor && (s.ray[5]=false)
        obstruction==:seam && (s.decision[2]=:seam)
        obstruction==:ruling && (s.ruling[2]=true)
        obstruction==:weak && (E.mesh.turns[9]=.05)
        obstruction==:wave && (s.reason[2]=:wave)
        obstruction==:partial && pop!(E.parts)
        obstruction==:repeat && (E.parts[2]=(2,1))
        obstruction==:split && (E.parts[2]=(1,9))
        before = deepcopy(s)
        MC.continue_rays!(s,E,fans,.05)
        @test s==before
    end
end

@testset "Changing the first corner cannot move the section plane" begin
    tol = 1.0e-6
    for (d,ok) in ((0.,true),(.25,true),(.75,false))
        Z = tol*d*[0,1,-1,0,1,-1]
        X = [Point(cospi(i/3),sinpi(i/3),Z[i]) for i in 1:6]
        push!(X,Point(0,0,1))
        for shift in 0:5
            ids = circshift(collect(1:6),shift)
            for corners in (ids,reverse(ids))
                @test !isnothing(MC.tip_section(X,7,corners,tol))==ok
            end
        end
    end
end

@testset "A chord with two incoming sides" begin
    X = [Point(x,y,0) for (x,y) in ((0,0),(1,0),(0,1),(.6,1),(1,1),(.58,1+9.5e-9))]
    for branch in (false,true)
        edges = [(3,4),(4,5)]
        branch && push!(edges,(4,6))
        m = (; points=X,edges,neighbors=fill((1,2),length(edges)))
        incident = [findall(t->v in t,edges) for v in eachindex(X)]
        planes = (; byface=[1,2])
        for (a,b,p,q) in ((1,2,3,5),(2,1,5,3))
            @test MC.tip_chord(m,planes,incident,1,a,b,p,q,1e-8)==!branch
        end
    end
end
