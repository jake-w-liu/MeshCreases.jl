@testset "Panel contact under changes of units" begin
    # Faces 1 and 3 form a sheet in z=x. Only the first corner of
    # face 2 approaches its interior. Its signed distance is d/sqrt(2).
    # The large neighbor sets the assembly scale, not the local gap.
    F = [(1,2,3),(4,5,6),(3,2,7)]
    panels(d) = Point[(0,0,0),(1,0,1),(0,1,0),
                      (1/4,1/4,1/4+d),(1/2,1/4,3/4),(1/4,1/2,1/2),(4,4,4)]
    pose(p) = Point(3p[1]-4p[2]+2,4p[1]+3p[2]-1,5p[3]+3)
    for k in (-640,0,16,640), unit in (1.,1.5,.001)
        X = panels(k*eps()) .* unit
        @test mesh_issues(X,F).intersections == (k <= 0 ? [(1,2)] : Tuple{Int,Int}[])
        near = k <= 16
        # Reversing the order and winding, rotating and translating
        # the panels must not change the contact test.
        for Y in (X,pose.(X)), G in (F,reverse.(reverse(F)))
            Z,_ = MC.local_frame(Y)
            expected = [near,near,false]
            @test MC.contact_faces(Z,G,128eps()) == (G == F ? expected : reverse(expected))
        end
        # A separate, much larger component should have its own frame.
        for remote in (false,true)
            Y,G = copy(X),copy(F)
            if remote
                append!(Y,Point[(9,7,5),(9,11,9),(15,7,5)] .* (1e6unit))
                push!(G,(8,9,10))
            end
            a = MeshAnalysis(Y,G)
            @test length(a.groups) == 1 + remote
            s = decide(a,unit/5)
            i = s.sides[1][2]
            @test s.edges[i] == (2,3)
            @test a.reason[i] === (near ? :joint : :none)
            @test (s.reason[i] === :joint) == near
            near && @test s.decision[i] === :undecided
            @test !s.ray[i]
        end
    end

    # When both panels are small and far from the frame origin,
    # keep enough room for roundoff in the two projections.
    for k in (1,64)
        X = [Point(1,1,1) + 2.0^-18 * p for p in panels(0.)[1:6]]
        X[4] += Point(0,0,k*eps())
        @test isempty(mesh_issues(X,F[1:2]).intersections)
        @test all(MC.contact_faces(X,F[1:2],128eps())) == (k == 1)
    end
end

@testset "Nearly parallel contact axes" begin
    # The two long edges turn through a small angle in the plane
    # spanned by a and b. Their midpoints differ by d along the
    # perpendicular n. Both opposite corners recede from that plane.
    # Only the mutual edge normal separates the closest features.
    a, b = Point(11,12,13), Point(2,-1,-1)
    n = cross(a,b)
    P = (-a,a,b-n)
    for h in (1e-8,1e-7,1e-6), d in (-1e-12,0.,1e-14,1e-12)
        v = a + h*b
        Q = (-v+d*n,v+d*n,b+n)
        for factor in (1.,.001,1000.)
            A,B = P .* factor, Q .* factor
            hit = d <= 1e-14
            # Spot-check against exact incidence. A sub-tolerance
            # separation still counts as possible assembly contact.
            report = mesh_issues([A...,B...],[(1,2,3),(4,5,6)])
            @test !isempty(report.intersections) == (d <= 0)
            for i in 0:2, j in 0:2
                p = ntuple(k -> A[mod1(k+i,3)],3)
                q = ntuple(k -> B[mod1(k+j,3)],3)
                @test MC.possible_contact(p,q,128eps()) == hit
                @test MC.possible_contact(reverse(q),reverse(p),128eps()) == hit
            end
        end
    end
end

@testset "Contacts beyond matched borders" begin
    # The line of intersection lies at a barycentric distance
    # d/(d+h) from a shared edge or corner. Moving the third
    # vertex moves that line from the border to the interior.
    d = 2.0^-36
    p = (Point(0,0,0),Point(1,0,0),Point(0,1,0))
    for h in (1.,3d), edge in (false,true)
        q = (Point(0,0,-d),Point(1,0,edge ? -d : h),Point(0,1,h))
        x = (1,2,3)
        y = (1,edge ? 2 : 5,6)
        @test MC.possible_contact(p,q,128eps())
        @test mesh_issues([p...,q...],[(1,2,3),(4,5,6)]).interior_intersections==[(1,2)]
        for i in 0:2, j in 0:2, u in (1.,.001,1000.)
            a = ntuple(k -> mod1(k+i,3),3)
            b = ntuple(k -> mod1(j-k,3),3)
            P = map(k -> p[k]*u,a)
            Q = map(k -> q[k]*u,b)
            A = map(k -> x[k],a)
            B = map(k -> y[k],b)
            @test MC.contact_beyond_border(P,Q,A,B,128eps()) == (h==3d)
            @test MC.contact_beyond_border(Q,P,B,A,128eps()) == (h==3d)
        end
    end

    # An independently indexed base closes the four walls of a
    # pyramid. A small positive offset crosses the sloped walls,
    # a negative one leaves a physical gap. The base perimeter
    # stays undecided for either sign. This is also true if all
    # coordinates are shifted before changing units.
    F = [(1,2,5),(2,3,5),(3,4,5),(4,1,5),(6,8,7),(6,9,8)]
    walls = Point[(-1,-1,0),(1,-1,0),(1,1,0),(-1,1,0),(0,0,1)]
    for side in (-1,1), shift in (zero(Point),Point(731,-327,203)), u in (1.,.001,1000.)
        raw = [walls;[v+Point(0,0,side*d) for v in walls[1:4]]]
        X = [u*(v+shift) for v in raw]
        a = MeshAnalysis(X,F)
        s = decide(a,u/5)
        border = findall(==(:boundary),s.kind)
        @test length(border)==8
        @test all(i -> s.reason[i]===:joint && s.decision[i]===:undecided,border)
        @test isempty(mesh_issues(X,F).intersections)==(side<0)
        group = only(a.groups)
        Y,_ = MC.local_frame(X[group.original])
        index = Dict(p=>i for (i,p) in enumerate(group.original))
        H = sort!([Tuple(sort(SVector(map(i -> index[i],t)))) for t in F])
        base = group.profile.base
        @test isnothing(MC.stitched_shell(base,Y,H))
        G = MC.stitched_shell(base,Y,H;local_contact=true)
        @test !isnothing(G)
        @test !any(MC.contact_faces(base.mesh.points,G,128eps()))
        @test !any(MC.contact_faces(Y,H,128eps();matched=G))
        @test !any(a.crossed)
        # An incomplete match or an opening larger than the
        # local rounding allowance rules out this interpretation.
        @test isnothing(MC.stitched_shell(base,Y,H[1:end-1];local_contact=true))
        Z = copy(Y)
        Z[index[6]] += Point(0,0,1e-6)
        @test isnothing(MC.stitched_shell(base,Z,H;local_contact=true))
    end
end

@testset "A rounded vertex on two open fans" begin
    # The two x coordinates differ by one unit in the last place.
    # Multiplication by three rounds them to the same even mantissa.
    # A patch still ends on either side of that vertex.
    d = 2.0^-36
    x = 1.5 + 2eps()
    y = nextfloat(x)
    @test x != y && 3x == 3y
    F = [(1,2,5),(2,3,5),(3,4,5),(4,1,5),(6,8,7),(6,9,8)]
    for side in (-1,1), rev in (false,true)
        X = Point[(x,-1,0),(3.5,-1,0),(3.5,1,0),(1.5,1,0),(2.5,0,1),
                  (y,-1,0),(3.5,-1,side*d),(3.5,1,side*d),(1.5,1,side*d)]
        T = rev ? reverse.(reverse(F)) : F
        rays = Bool[]
        for u in (1.,3.,1024.)
            A = MeshAnalysis(u .* X,T)
            s = decide(A,u/5)
            @test (A.panels.vertex[1]==A.panels.vertex[6]) == (u==3.)
            @test length(s.edges) == 13
            v = A.panels.vertex[1]
            w = A.panels.vertex[6]
            near = findall(e -> v in e || w in e,s.edges)
            @test length(near) == 6
            @test all(i -> s.reason[i]===:joint && s.decision[i]===:undecided,near)
            if isempty(rays)
                append!(rays,s.ray)
            end
            @test s.ray == rays
        end
    end
end

@testset "A common corner and a rounded crossing" begin
    # The second triangle lies in z = h*(x+y)/(9/64). At (1/32,1/32)
    # both projected triangles are strictly inside their 0.001 rims.
    # The opposite edges miss the other face in 3D for nonzero h.
    F = [(1,2,3),(1,4,5),(1,6,7)]
    heights = (0.,0x1p-48,0x1p-46,0x1p-45,-0x1p-46,-0x1p-45)
    for h in heights, scale in (1.,0x1p-24,0x1p24), reverse_order in (false,true)
        X = Point[(0,0,0),(1/8,0,0),(0,1/8,0),(1/8,1/64,h),
                  (1/64,1/8,h),(-1,0,0),(0,-1,0)]
        if reverse_order
            X = [Point(1-z,1+x,y-1) for (x,y,z) in X]
        end
        X .*= scale
        G = reverse_order ? reverse.(reverse(F)) : F
        # The sine is sqrt(2)*abs(h)/hypot(9/64,sqrt(2)*h).
        hit = abs(h) <= 0x1p-46
        @test MC.crosses_cores(X,F[1],F[2],true) == hit
        @test MC.crosses_cores(X,F[1],F[2]) == iszero(h)
        @test isempty(mesh_issues(X,G).interior_intersections) == !iszero(h)
        Y,_ = MC.local_frame(X)
        for source in (X,Y)
            contact = MC.contact_faces(Y,G,128eps();source)
            @test contact == [hit && 6 ∉ f for f in G]
            @test MC.crossed_vertices(X,G,contact) == [hit,hit,hit,hit,hit,false,false]
        end
        A = MeshAnalysis(X,G)
        s = decide(A,scale/8)
        patch = findall(e -> maximum(e) <= 5,s.edges)
        @test length(patch)==6
        @test A.crossed[patch] == fill(hit,6)
        @test (A.reason[patch] .=== :joint) == fill(hit,6)
        if hit
            @test all(==(:undecided),s.decision[patch])
            @test all(s.ray[patch])
        end
    end

    # A common apex by itself and an almost flat change in direction
    # do not imply overlap. The second triangle lies across y=0.
    for h in heights
        X = Point[(0,0,0),(1/8,0,0),(0,1/8,0),(1/8,-1/64,h),(1/64,-1/8,h)]
        @test !MC.crosses_cores(X,F[1],F[2],true)
        @test !any(MC.contact_faces(X,F[1:2],128eps()))
        @test !any(MeshAnalysis(X,F[1:2]).crossed)
    end
end
