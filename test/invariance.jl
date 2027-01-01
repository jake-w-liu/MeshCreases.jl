# The labels must not depend on the position, the unit, the handedness and the numbering of the
# mesh.

@testset "same body in another form" begin
    rng = Xoshiro(6)
    bodies = (cylinder(0.5, 1.0, 24, 6, 3), lens(0.5, 0.8, 24, 6; irregular=Dice(7)), box((1, 0.6, 0.4), 3; irregular=Dice(8)),
        sheet((x, y) -> -0.4x^2 - 0.2y^2 - tan(deg2rad(4)) * abs(x), [-1, 0, 1], [6, 6], 10; irregular=Dice(9)))
    for body in bodies, wavelength in (0.05, 0.2)
        expected = labels(select_edges(body.points, body.triangles, wavelength))
        R = random_rotation(rng)
        for (f, unit) in ((x -> R * x, 1.0), (x -> x + Point(3, -2, 1), 1.0), (x -> 1e3x, 1e3), (x -> 1e-4x, 1e-4), (x -> Point(-x[1], x[2], x[3]), 1.0))
            other = moved(body, f)
            @test labels(select_edges(other.points, other.triangles, unit * wavelength)) == expected
        end
        other, new = renumbered(body, rng)
        @test labels(select_edges(other.points, other.triangles, wavelength)) == Dict(minmax(new[a], new[b]) => l for ((a, b), l) in expected)
    end
end

@testset "errors of the coordinates" begin
    rng = Xoshiro(10)
    for body in (box((1, 0.6, 0.4), 6; irregular=Dice(11)), cylinder(0.5, 1.0, 32, 8, 4), lens(0.5, 1.0, 32, 8)), size in (1e-6, 1e-4, 1e-3)
        shaken = moved(body, x -> x + size * normalize(randn(rng, Point)) * cbrt(rand(rng)))
        check(shaken, (0.1, 0.3, 1.0))
    end
end

@testset "a shallow fold with two nearly planar sides" begin
    # The central turn is fixed. On either side the triangles can be
    # exactly planar or have a small but resolved bend along the fold.
    R = (1 / 3) .* @SMatrix [1 2 2; 2 1 -2; -2 2 -1]
    for c in (0., 2e-7)
        body = sheet((x, y) -> 0., [-0.36, 0., 0.47], [1, 1], 12)
        # Vary the strip widths so the wall fit has full rank.
        points = map(body.points) do p
            x = p[1] * (1 + 0.11sin(5p[2]))
            y = p[2] + 0.03x * cos(9p[2])
            Point(x, y, 0.002min(x, 0.) + c * y^2)
        end
        ridge = sort(findall(p -> p[1] == 0., points); by=i -> points[i][2])
        edge = minmax(ridge[7], ridge[8])
        for rotated in (false, true)
            P = rotated ? [R*p for p in points] : points
            F = rotated ? reverse(body.triangles) : body.triangles
            E = Evidence(P, F)
            i = only(findall(e -> minmax(e...) == edge, E.edges))
            k = only(k for (a,k) in E.parts if a == i)
            @test E.curvatures[k] * MC.working_wave(E, 27.) < sqrt(MC.TIE)
            s = decide(E, 27.)
            @test (s.label[i], s.proven[i], s.reason[i]) == (:seam, false, :facets)
            q = decide(ProfileEvidence(E), 27.)
            @test (q.decision[i], q.ray[i], q.reason[i]) == (:undecided, false, :weak)
        end
    end

    # The relative correction is unchanged at and above the angular
    # resolution. Below it the inferred bend must vanish with the data.
    settings = Settings()
    for t in (0., eps(), MC.TIE / 2, MC.TIE, nextfloat(MC.TIE), 1e-7)
        v = MC.WallView(0.002, t, t, (t, t), 2t, t, 14, 0.)
        estimate = MC.largest_curvature((v, MC.NO_VIEW, MC.NO_VIEW), settings)
        expected = 2t + 2 * (0.002 + settings.misfits * t) * min(1, t / MC.TIE)
        @test estimate ≈ expected
    end
end

@testset "local coordinate precision under a change of frame" begin
    # Two triangular strips joined along the parabola x = y^2/8.
    P = [Point(i + j^2/8, j, abs(i)/4) for j in -1:1 for i in -1:1]
    F = [(1,2,5), (1,5,4), (2,3,6), (2,6,5), (4,5,8), (4,8,7), (5,6,9), (5,9,8)]
    function by_edge(s, rays, original)
        marks = decisions(s)
        return Dict(minmax(original[i],original[j]) => (marks[k],rays[k],s.reason[k])
                    for (k,(i,j)) in pairs(s.edges))
    end
    for dx in (0., 2.0^-22)
        X = copy(P)
        X[5] += Point(dx,0,0)
        # The nonzero displacement fits in Float32 at the origin,
        # but the translated point needs more bits. No coordinate
        # was rounded in Float64. Reverse all vertex and face numbers.
        Y = [Point(5+x,3-z,y) for (x,y,z) in reverse(X)]
        G = [map(i -> 10-i, f) for f in reverse(F)]
        @test [Point(x-5,z,3-y) for (x,y,z) in reverse(Y)] == X
        @test MC.in_single_precision(X) && MC.in_single_precision(Y) == iszero(dx)
        a, b = Evidence(X,F), Evidence(Y,G)
        @test a.resolution == b.resolution == sqrt(3)*eps(Float32)*(17/8)
        p, q = ProfileEvidence(a), ProfileEvidence(b)
        for wave in (0.5,1.5)
            s, t = decide(a,wave), decide(b,wave)
            @test by_edge(s,s.label,1:9) == by_edge(t,t.label,9:-1:1)
            u, v = decide(p,wave), decide(q,wave)
            @test by_edge(u,u.ray,1:9) == by_edge(v,v.ray,9:-1:1)
        end
    end

    # Saving at the offset really does erase the 1/8 displacement.
    # The local work frame can no longer see how coarse the input was.
    for (T,k) in ((Float32,21), (Float32,23), (Float64,52))
        shift = Point(2.0^k,0,0)
        X = [T.(p+shift) for p in P]
        loss = maximum(norm((x-shift)-p) for (x,p) in zip(X,P))
        @test loss == 1/8
        E = Evidence(X,F)
        @test ldexp(E.resolution,-E.power) >= max(loss,sqrt(3)*eps(T(2.0^k))/2)
    end
    # The whole height difference can be lost. A constant axis in
    # the file does not by itself justify marking a ridge as smooth.
    for (T,k) in ((Float32,23), (Float64,52))
        X = [T.(p+Point(0,0,2.0^k)) for p in P]
        @test all(p -> p[3] == 2.0^k,X)
        E = Evidence(X,F)
        @test ldexp(E.resolution,-E.power) >= sqrt(3)/2
        s = decide(E,1.5)
        ridge = findall(e -> minmax(e...) in ((2,5),(5,8)),s.edges)
        @test length(ridge) == 2 && all(==(:undecided),decisions(s)[ridge])
    end
    tiny = [Float32.(2.0^-147*p) for p in P]
    E = Evidence(tiny,F)
    @test ldexp(E.resolution,-E.power) >= sqrt(3)*eps(0f0)/2

    # Integer coordinates can also look like six-digit decimal output.
    # Decimal uncertainty wins even for an exactly reversible offset.
    A = Point[(-1,-1,-1), (1,1,1), (1/8,1/4,-1/2), (1/256,-1/4,-1/8)]
    B = [p + Point(5,-5,2.5) for p in A]
    @test MC.position_error(B) == MC.position_error(A)
    @test MC.position_error(65536 * B) == sqrt(3) > 65536 * MC.position_error(A)
end

@testset "decimal exports near the limits of the number format" begin
    # The first and third parsed numbers move by one binary step if
    # rounded again to six digits. Either export must retain its scale.
    a = [1.23456e-25,2.34567e-25,3.45678e-25]
    for b in (a, round.(a; sigdigits=6))
        @test MC.printed_unit((b,),maximum(b)) ≈ 1e-30
    end
    for x in (prevfloat(a[1]),nextfloat(a[1]))
        @test MC.printed_unit(([x,a[2],a[3]],),a[3]) == 0
    end

    # Three values use every digit. The fourth, exactly a power of
    # ten in the file, sets the unit even in the subnormal range.
    decimal(n,k) = parse(Float64,string(n,"e",k))
    for d in (6,7), k in (-316,-30,0,30,308)
        v = [decimal(n,k-d) for n in (10^(d-1)+1,5*10^(d-1)+1,10^d-1)]
        x = decimal(1,k)
        unit = MC.printed_unit((v,[x]),x)
        @test isapprox(unit,decimal(1,k+1-d); rtol=4eps(), atol=eps(0.))
        for y in (prevfloat(x),nextfloat(x))
            @test MC.text_digits([v; y]) == 0
        end
    end
    for x in (nextfloat(0.),floatmin(),prevfloat(floatmax()),floatmax())
        @test isfinite(MC.printed_unit(([x],),x))
    end
end

@testset "Open panels after rounding at a remote origin" begin
    function rectangular(n,m)
        F = NTuple{3,Int}[]
        for j in 0:2m-1, i in 1:2n
            a = j*(2n+1)+i
            b = a+2n+1
            append!(F,((a,a+1,b+1),(a,b+1,b)))
        end
        return F
    end
    function central(result,n,m)
        axis = collect(n+1:2n+1:(2n+1)*(2m+1))
        path = Set(zip(axis,axis[2:end]))
        return findall(e -> minmax(e...) in path,result.edges)
    end
    # Writing a fold at a large height can erase its entire jump.
    # An exact change to the first coordinate or a 3-4-5 rotation
    # after saving need not leave a visible single-precision grid.
    F = rectangular(2,2)
    for tilt in (false,true), form in (:shift,:edit,:rotation,:decimal)
        tilt && form in (:rotation,:decimal) && continue
        decimal = form === :decimal
        offset = decimal ? 2.0^20 : 2.0^23
        scale = decimal ? 1/8 : 1.
        X = Point[]
        for j in -2:2, i in -2:2
            x,y = decimal ? (45/32+i/16+j/8,57/32+j/16-i/8) : (i+j^2/16,1.0j)
            base = offset + (tilt ? j : 0)
            z = Float64(Float32(base+scale*abs(i)/8))
            @assert z==base
            if form === :rotation
                p = Point(3x-4z,5y,4x+3z)
                @assert Point((3p[1]+4p[3])/25,p[2]/5,(3p[3]-4p[1])/25)==Point(x,y,z)
            else
                dx = form === :shift || (form === :edit && i==j==0) ? 2.0^-30 : 0.
                p = Point(x+dx,y,z)
            end
            push!(X,p)
        end
        E = Evidence(X,F)
        A = MeshAnalysis(X,F)
        factor = form===:rotation ? 5. : 1.
        for method in (E,ProfileEvidence(E),A), wave in (.25,8.)
            s = decide(method,scale*factor*wave)
            ids = central(s,2,2)
            @test length(ids)==4
            @test all(==(:undecided),decisions(s)[ids])
            @test all(!=(:none),s.reason[ids])
        end
    end

    # Along the normal (1,1,1) a smooth quadratic rounds to |i|.
    # Its sampled V has a turn larger than the first-order estimate
    # from the displacement of the four vertices.
    for b in (1,2,3)
        P = Point[]
        for j in -3:3, i in -2:2
            z = 3*2.0^22 + (510+260i^2)/1024
            X = Point(z+b*i+3j,z+b*i-3j,z-2b*i)
            p = Point(Float32.(X))
            @assert p[3]+2b*i-3*2.0^22==abs(i)
            push!(P,p)
        end
        G = rectangular(2,3)
        A = MeshAnalysis(P,G)
        g = only(A.groups)
        E = g.profile.base
        s = decide(A,.25)
        ids = central(s,2,3)
        @test length(ids)==6
        @test all(==(:undecided),decisions(s)[ids])
        @test all(s.ray[ids])
        k = Dict(E.parts)[Dict(g.mapping)[ids[3]]]
        angle = 2atan(1/(sqrt(2)*b))
        @test abs(E.mesh.turns[k])≈angle
        @test MC.storage_turn(E.mesh,k,E.storage)>=angle
        @test MC.storage_turn(E.mesh,k,0.)==0.
        @test MC.storage_turn(E.mesh,k,Inf)==Inf
    end
end

@testset "clipped coordinates after widening" begin
    d = 2.0^-145
    X = [d*Point(i+j^2/16,j,abs(i)/64) for j in -2:2 for i in -2:2]
    F = NTuple{3,Int}[]
    for i in 7:25
        mod1(i,5)==1 && continue
        push!(F,(i-6,i-5,i),(i-6,i,i-1))
    end
    Y = [Float64.(Float32.(p)) for p in X]
    @test all(y->iszero(y[3]),Y) && maximum(norm.(X-Y))==d/32
    h = Point(d*2.0^-30,0,0)
    Z = [y+h for y in Y]
    @test all(z-h==y for (z,y) in zip(Z,Y))
    @test !MC.in_single_precision(Z)
    @test !MC.shifted_single_grid(X)
    @test last(MC.source_precision(X)) < d/64
    # A conventional subtraction loses the smaller coordinate here.
    # The actual interval misses an integer multiple of the grid.
    @test !MC.shifted_single_grid(Point[(nextfloat(0.),0,0),(d,0,0)])
    ridge = ((3,8),(8,13),(13,18),(18,23))
    for P in (Y,Z,[Point(-p[3],p[1],-p[2]) for p in Z])
        @test MC.shifted_single_grid(reverse(P))
        @test last(MC.source_precision(P))==Float64(eps(0f0))
        E = Evidence(P,F)
        @test ldexp(E.resolution,-E.power) >= sqrt(3)*eps(0f0)/2
        for a in (E, ProfileEvidence(E), MeshAnalysis(P,F))
            s = decide(a,d/4)
            ids = findall(e -> minmax(e...) in ridge,s.edges)
            @test length(ids)==4
            @test all(==(:undecided),decisions(s)[ids])
        end
    end

    # The integer linear map below is a rotation and a threefold
    # change of units. At this wavelength an axis-aligned error box
    # would erase the uncertainty on only one of the two panels.
    for k in (11,12,13)
        B = [Point(i,j,2.0^k) for j in -2:2 for i in -2:2]
        C = [Point(2x-2y+z,2x+y-2z,x+2y+2z) for (x,y,z) in B]
        @test MC.in_single_precision(B) && MC.in_single_precision(C)
        @test last(MC.source_precision(C)) ≈ 3 * last(MC.source_precision(B))
        b = decide(MeshAnalysis(B,F),0.075)
        c = decide(MeshAnalysis(C,F),0.225)
        @test b.edges==c.edges
        @test decisions(b)==decisions(c)
        @test b.reason==c.reason
        @test b.ray==c.ray
        @test count(==(:seam),decisions(c))==(k==11 ? 40 : 0)
    end
    @test isfinite(MC.relative_single_step([Point(floatmax(),floatmax(),floatmax())]))
end
