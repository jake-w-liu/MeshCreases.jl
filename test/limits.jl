# Bodies just inside and just outside a limit. These tests fail if an allowance is dropped.

@testset "distance between the wall and the facets" begin
    R, n = 1.0, 32
    body = tube(R, 1.6, n, 8)
    distance = R * (1 - cospi(1 / n))
    # Within 10% of lambda/32, the facets may be plane walls. Farther below, both bodies are the same for the wave.
    @test all(==((:seam, false, :facets)), chosen(body, 32distance / 0.95, along_axis))
    @test all(==((:seam, true, :none)), chosen(body, 32distance / 0.85, along_axis))
    # The facets are flat rectangles. Their diagonals are seams of both bodies at any wavelength.
    diagonal(p, q) = !along_axis(p, q) && abs(p[3] - q[3]) > 1e-9
    @test all(==((:seam, true, :none)), chosen(body, distance, diagonal))
end

@testset "radius of the wall" begin
    R = 1.0
    body = tube(R, 1.0, 64, 10)
    @test all(==((:seam, false, :wave)), chosen(body, R / 1.05, along_axis))
    @test all(==((:seam, true, :none)), chosen(body, R / 1.2, along_axis))
end

@testset "sharpest bend of a smooth wall" begin
    # Between two flat walls, all curvature lies within one cell of the line x = 0, and it falls from the line
    # to a fifth at the next row. The first row then shows much less than the line itself. A smooth wall can
    # still explain the turn, so there is no proof of a crease.
    cell = 0.2
    for degrees in (5, 20, 40)
        k = deg2rad(degrees) / (2cell * 0.6)                          # the wall turns by this angle in total
        slope = 0.6k * cell                                           # beyond the bend
        inside(x) = k * (x^2 / 2 - 0.8 * x^3 / 6cell)
        f(x, y) = abs(x) <= cell ? -inside(abs(x)) : -inside(cell) - slope * (abs(x) - cell)
        found = chosen(sheet(f, [-1, 1], [10], 8), 0.05, on_line)
        @test length(found) == 8
        @test all(((label, proven, reason),) -> !(proven && label === :crease) && reason !== :hidden, found)
    end
end

@testset "place of a crease" begin
    # A crease of 40 degrees between flat walls that runs beside the mesh line x = 0, by a part of the width of a cell.
    cell = 0.2
    roof(shift) = sheet((x, y) -> -tan(deg2rad(20)) * abs(x - shift * cell), [-1, 0, 1], [5, 5], 8)
    @test all(==((:crease, true, :none)), chosen(roof(0.0), 0.5, on_line))
    @test all(==((:crease, true, :none)), chosen(roof(0.01), 0.5, on_line))
    @test all(==((:crease, false, :hidden)), chosen(roof(0.08), 0.5, on_line))
    # For a long wave, the distance between the two lines does not matter, but the place in the cell still does.
    @test all(==((:crease, false, :hidden)), chosen(roof(0.08), 5.0, on_line))
    @test all(==((:crease, true, :none)), chosen(roof(0.01), 5.0, on_line))
    @test !any(l -> l[2] && l[1] === :crease, chosen(roof(0.5), 0.5, on_line))
    # On an irregular mesh, the first row shows less than the part of the turn that is missing at the line.
    uneven = sheet((x, y) -> -tand(10) * abs(x - 0.055 / 7), [-1, 0, 1], [7, 7], 4; irregular=Dice(85))
    @test !any(l -> l[2] && l[1] === :crease, chosen(uneven, 1.0, on_line))
    # A round edge that ends within 1% of a cell on both sides of the line. For long waves it is the same
    # as a crease. For short ones, the small turn of the next row must be seen.
    a = 0.01cell
    radius = a / sin(deg2rad(20))
    f(x, y) = abs(x) >= a ? -tan(deg2rad(20)) * (abs(x) - a) - (radius - sqrt(radius^2 - a^2)) : sqrt(radius^2 - x^2) - radius
    bend = sheet(f, [-1, 0, 1], [5, 5], 8)
    distance = maximum(x -> abs(f(x, 0) - (f(0, 0) + x / cell * (f(cell, 0) - f(0, 0)))), range(0, cell; length=2001))
    @test all(==((:crease, true, :none)), chosen(bend, 8 * 32distance, on_line))
    @test all(==((:crease, false, :hidden)), chosen(bend, 0.95 * 32distance, on_line))
    @test all(==((:crease, false, :hidden)), chosen(bend, 0.1 * 32distance, on_line))
end

@testset "round edges" begin
    # Two flat walls and a round edge between them, meshed with a few cells. The lines at its feet turn by half
    # as much as those on it. With one cell, the mesh is also that of a chamfer with two creases. No line may be
    # a proven crease, even if a single cell turns by 128 degrees.
    for (degrees, cells) in ((90, 1), (90, 2), (90, 3), (90, 4), (128, 1), (128, 2), (128, 3))
        r, a = 0.2, deg2rad(degrees)
        body = Body(((1, 2), (2, 3)))
        seen = Dict{Point,Int}()
        wall!(body, seen, 1, (t, y) -> Point(0.8t - 0.8, y, 0), steps(0, 1, 5), steps(-1, 1, 8))
        wall!(body, seen, 2, (t, y) -> Point(r * sin(a * t), y, r * cos(a * t) - r), steps(0, 1, cells), steps(-1, 1, 8))
        wall!(body, seen, 3, (t, y) -> Point(r * sin(a) + 0.8t * cos(a), y, r * cos(a) - r - 0.8t * sin(a)), steps(0, 1, 5), steps(-1, 1, 8))
        check(body, (0.02, 0.1, 0.5, 2.0); labels=false)
    end
end

@testset "weakest crease" begin
    # A crease of the angle d that is a proven seam must be harmless. On an accurate mesh it is below
    # lambda/(8 D) for the size D of the body. Errors of the points can hide more. The wall that spreads the
    # turn evenly over the strips of the width 1 on both sides must then still be within lambda/32.
    D = sqrt(8.0)
    limit(wavelength, errors) = errors == 0 ? wavelength / 8D : wavelength / 4
    found = 0
    for degrees in (0.1, 0.4, 1.6), irregular in (nothing, Dice(12)), errors in (0.0, 5e-4)
        d = deg2rad(degrees)
        rng = Xoshiro(13)
        body = sheet((x, y) -> -0.15x^2 - 0.1y^2 - tan(d / 2) * abs(x), [-1, 0, 1], [12, 12], 24; irregular)
        body = moved(body, x -> x + errors * (2rand(rng, Point) .- 1))
        evidence = Evidence(body.points, body.triangles)
        truth = true_creases(body)
        # Keep the original bound and the nonempty control on the
        # earlier marks. Check the actual public result separately.
        prior = MC.SheetModels.prepare(evidence)
        for wavelength in (0.1, 0.2, 0.4, 0.8, 1.6, 3.2)
            result = decide(evidence, wavelength)
            missed = count(((e, l, p),) -> p && l === :seam && truth[minmax(e...)], collect(zip(result.edges, result.label, result.proven)))
            @test missed == 0
            old = MC.local_decision(evidence,wavelength,0.)
            if !isnothing(prior)
                MC.SheetModels.dispute!(old,evidence,MC.working_wave(evidence,wavelength),prior)
            end
            hidden = count(evidence.parts) do (i,k)
                old.proven[i] && old.label[i]===:seam &&
                    truth[minmax(old.edges[i]...)] && !MC.fitted_fold(evidence,k)
            end
            @test hidden == 0 || d <= limit(wavelength,errors)
            found += hidden
            @test !any(((e, l, p),) -> p && l === :crease && !truth[minmax(e...)], zip(result.edges, result.label, result.proven))
        end
    end
    @test found > 0                                     # some creases are hidden in this test
end

@testset "waves with few cells" begin
    # A smooth wave that is meshed with four cells for each period has the same mesh as a zigzag. The edges on its
    # crests turn by 77 degrees, and the edges between them do not turn. There is no proof of a crease.
    period, height = 1.0, 0.2
    wave = sheet((x, y) -> height * cospi(2x / period), [-1, 1], [8], 8)
    crest(p, q) = p[1] == q[1] && abs(p[3]) > 0.9height && abs(p[1]) < 0.9
    found = chosen(wave, 0.05, crest)
    @test length(found) == 3 * 8 && !any(l -> l[2] && l[1] === :crease, found)
end

@testset "creases that are too weak for the wave" begin
    # Keep the local wavelength test separate from the question
    # whether another surface fits all the vertices.
    ridge = sheet((x, y) -> -tan(deg2rad(0.5)) * abs(x), [-1, 0, 1], [5, 5], 8)
    limit = deg2rad(1) * 2pi * sqrt(8.0)
    p = ProfileEvidence(ridge.points, ridge.triangles)
    ids = findall(p.base.edges) do (i, j)
        on_line(ridge.points[i], ridge.points[j])
    end
    @test length(ids) == 8
    function before_sheet(w)
        s = MC.local_decision(p.base,w,0.)
        return [(s.label[i],s.proven[i],s.reason[i]) for i in ids]
    end
    @test all(==((:crease, true, :none)), before_sheet(limit / 1.05))
    @test all_open(before_sheet(limit * 1.05), :seam, :weak)
    @test all(==((:seam, true, :none)), before_sheet(limit * 1.15))
    base = MC.profile_decision(p,limit / 1.05,nothing)
    @test all(==(:crease),base.decision[ids])
    @test all(base.ray[ids])

    # A smooth graph with the same samples passes on both sides
    # of this cutoff. Its height bound fails at a shorter wavelength.
    for factor in (1/1.05,1.05,1.15)
        @test sheet_alternative(p.base,limit * factor; model=:tangents).automatic
    end
    @test !sheet_alternative(p.base,limit / 10; model=:tangents).automatic
    # At R the fitted gradients no longer prove ambiguity. An
    # independent C² alternative still goes through all the vertices.
    # On |x|<R replace |x| by R*(15t²-10t⁴+3t⁶)/8, t=x/R.
    # Value and the first two derivatives match |x| at both ends.
    # The polynomial increases from 0 to 1 on [0,1]. Its second
    # derivative is 15/4*(1-t²)*(1-3t²) with magnitude at most 15/4.
    R = limit / 10
    slope = tan(deg2rad(.5))
    rounded(x) = abs(x)>=R ? abs(x) : R*evalpoly((x/R)^2,(0.,15/8,-10/8,3/8))
    @test all(q -> q[3]==-slope*rounded(q[1]),ridge.points)
    @test slope*MC.ALLOWANCE < p.base.settings.tolerance
    @test 15slope*MC.ALLOWANCE/4 < 1
    @test sheet_alternative(p.base,R;model=:convolution).automatic
    @test all(==((:crease,true,:none)),before_sheet(R))
    @test all(==(:crease),MC.profile_decision(p,R,nothing).decision[ids])
    @test all_open(chosen(ridge,R,on_line),:crease,:facets)
    fine = decide(p,R)
    @test all(==(:undecided),fine.decision[ids])
    @test all(==(:facets),fine.reason[ids])
    @test all(fine.ray[ids])
    # When the new sufficient bound exceeds the user's allowance,
    # keep the two original public checks at this same wavelength.
    tight = Settings(tolerance=1/64)
    narrowed = ProfileEvidence(ridge.points,ridge.triangles;settings=tight)
    @test !sheet_alternative(narrowed.base,R;model=:convolution).automatic
    @test all(==((:crease,true,:none)),chosen(ridge,R,on_line;settings=tight))
    @test all(==(:crease),decide(narrowed,R).decision[ids])
    @test all_open(chosen(ridge,limit / 1.05,on_line),:crease,:facets)
    @test all_open(chosen(ridge,limit * 1.05,on_line),:seam,:weak)
    @test all_open(chosen(ridge,limit * 1.15,on_line),:seam,:facets)
    short = decide(p,limit / 1.05)
    @test all(==(:undecided),short.decision[ids])
    @test all(==(:facets),short.reason[ids])
    @test all(short.ray[ids])
    for factor in (1.05, 1.15, 4.0)
        long = decide(p, limit * factor)
        @test all(==(:undecided), long.decision[ids])
        @test all(==(:weak), long.reason[ids])
        @test !any(long.ray[ids])
    end
end

@testset "A weak fold along a cubic path" begin
    # The fitted mesh follows u = 0 where x = u + c*y^3. The jump
    # in dz/dx is sign*(1-y/4)/16 and cannot vanish for |y| <= 1
    # unless sign is zero. Omitting a ray does not remove this jump.
    F = NTuple{3,Int}[]
    for j in 0:7, i in 0:7
        a = 1+i+9j
        b,d,e = a+1,a+9,a+10
        append!(F,isodd(j+i) ? ((a,b,d),(b,e,d)) : ((a,b,e),(a,e,d)))
    end
    line = [minmax(i,i+9) for i in 5:9:68]
    for c in (-1/8,1/8), sign in (-1,0,1), scale in (1.,0x1p-100,0x1p100)
        P = [scale*SVector(u+c*y^3,y,(u^2-2u*y-y^2+sign*(1-y/4)*abs(u))/32)
             for y in -1:.25:1 for u in -1:.25:1]
        E = Evidence(P,F)
        ids = findall(e -> minmax(e...) in line,E.edges)
        @test length(ids)==8
        if iszero(sign)
            # Check the smooth fit first, before looking for other
            # surfaces through the samples.
            smooth = MC.local_decision(E,4scale,0.)
            @test all(==(:seam),decisions(smooth)[ids])
            @test all(==(:none),smooth.reason[ids])
            result = decide(E,4scale)
            @test result.label == smooth.label
            @test isequal(result.angle,smooth.angle)
            @test all(==(:seam),result.label[ids])
            # The four central chords form a span between two bends.
            # Add a ridge on each chord. Its height is zero at every
            # station, but the transverse slope jumps by 1/1024 at
            # the midpoint. Work in the unscaled coordinates.
            for i in ids
                a,b = minmax(E.edges[i]...)
                x,y = (P[a]/scale)[1:2]
                u,v = (P[b]/scale)[1:2]
                central = max(abs(y),abs(v)) <= .5
                @test decisions(result)[i] === (central ? :undecided : :seam)
                @test result.reason[i] === (central ? :facets : :none)
                central || continue
                function ridge(xp,yp)
                    t = (yp-y)/(v-y)
                    d = xp-(x+t*(u-x))
                    return abs(d)*max(0,1-64d^2)^3*max(0,4t*(1-t))^3/2048
                end
                @test all(p -> iszero(ridge(p[1]/scale,p[2]/scale)),P)
                xm,ym,h = (x+u)/2,(y+v)/2,2.0^-20
                jump = (ridge(xm+h,ym)+ridge(xm-h,ym)-2ridge(xm,ym))/h
                @test jump ≈ 1/1024 rtol=1e-9
            end
            continue
        end
        short = decide(E,scale/8)
        long = decide(E,2scale)
        @test all(==(:crease),short.label[ids])
        @test all(==(:seam),long.label[ids])
        @test all(==(:undecided),decisions(long)[ids])
        @test all(==(:weak),long.reason[ids])
        for w in (.5,1.,1.5,2.,4.)
            reference = MC.local_decision(E,w*scale,0.)
            public_result = decide(E,w*scale)
            @test public_result.label==reference.label
            @test isequal(public_result.angle,reference.angle)
            @test !any(==(:seam),decisions(public_result)[ids])
        end
    end
end

@testset "rounding of the numbers" begin
    # One corner of a flat plate is off by less than the rounding of single precision. Its edges turn a little, and all others
    # not at all. This is no crease, however short the wave is.
    plate = sheet((x, y) -> 0.0, [-1, 1], [8], 8)
    k = findfirst(x -> x[1] == 0.25 && x[2] == 0.25, plate.points)
    plate.points[k] = Point(0.25, 0.25, Float64(2f-7))
    check(plate, (1e-6, 1e-3, 0.1))
    turned = maximum(abs, Evidence(plate.points, plate.triangles).mesh.turns)
    @test 1e-7 < turned < 1e-5
end

@testset "a crease that cancels the bend" begin
    # A flat wall meets a round one. The crease between them turns the other way than the round wall bends, so its edges hardly
    # turn, and one smooth wall over both sides fits nearly as well. The first rows still show the crease.
    cells, R = 5, 1.2
    cell = 0.8 / cells
    slope = 1.1 * cell / 2R
    f(x, y) = x <= 0 ? 0.0 : sqrt(R^2 - x^2) - R + tan(slope) * x
    for seed in (3, 21, 36, 43)
        body = sheet(f, [-0.8, 0, 0.8], [cells, cells], round(Int, 2 / cell); irregular=Dice(seed))
        limit = 4slope * Evidence(body.points, body.triangles).size             # for a longer wave, the crease does not matter
        check(body, (0.95limit, 0.7limit, 0.5limit); labels=false)
    end
end

@testset "a long line on narrow walls" begin
    # The walls are only a few cells wide, so the nearest triangles reach far along the line of a crease. All edges of this line show
    # the crease, and none of them may count as a part of the smooth wall.
    w, d = 0.043, deg2rad(1.5)
    f(x, y) = x < -w ? tan(d) * (x + w) - 0.02(x + w)^2 : x > w ? tand(12) * (x - w) : 0.0
    body = sheet(f, [-1, -w, w, 1], [2, 1, 6], 9)
    evidence = Evidence(body.points, body.triangles)
    line = [e for (i, e) in evidence.parts if all(v -> abs(body.points[v][1] + w) < 1e-9, evidence.edges[i])]
    @test length(line) == 9
    @test all(e -> evidence.hidden[e] > 0.9d, line)
end

@testset "two facets in one plane" begin
    # The diagonals of a round tube divide plane rectangles, so they are no edges of its surface. They are proven seams, however coarse
    # the mesh is, unless the rounding of the numbers could hide a crease that matters.
    coarse = tube(1.0, 2.0, 7, 2)
    slanted(p, q) = abs(p[3] - q[3]) > 1e-9 && norm(p[SOneTo(2)] - q[SOneTo(2)]) > 1e-9
    for wavelength in (0.01, 1.0, 100.0)
        @test all(==((:seam, true, :none)), chosen(coarse, wavelength, slanted))
    end
    far = moved(coarse, x -> Point(Float32.(x .+ 1e4)))
    @test !any(l -> l[2], chosen(far, 0.01, slanted))
end

@testset "a crease that the rounding hides" begin
    # A flat wall meets a round one at a crease that cancels the bend of the round wall. The edges turn by a millionth, which is less
    # than the rounding of single precision. The facets seem to lie in one plane, but this proves nothing.
    cells, R = 5, 1.2
    cell = 0.8 / cells
    drop = R - sqrt(R^2 - cell^2)
    slope = drop / cell + 1e-6
    f(x, y) = x <= 0 ? 0.0 : sqrt(R^2 - x^2) - R + slope * x
    body = sheet(f, [-0.8, 0, 0.8], [cells, cells], 8)
    for copy in (body, moved(body, x -> Point(Float32.(x)))), wavelength in (0.05, 0.2)
        evidence = Evidence(copy.points, copy.triangles)
        line = [e for (i, e) in evidence.parts if all(v -> abs(copy.points[v][1]) < 1e-9, evidence.edges[i])]
        @test length(line) == 8 && all(e -> abs(evidence.mesh.turns[e]) < 1e-5, line)
        @test !any(l -> l[2] && l[1] === :seam, chosen(copy, wavelength, on_line))
    end
end

@testset "A taper into a smooth gap" begin
    # A quintic transition joins a sharp ridge to a rounded wall.
    # The four central segments are smooth. Every other interval
    # has a jump in transverse slope, however small near the join.
    function taper_panel(n,m,scale,curve,width,bend)
        V = SVector{3,Float64}[]
        F = NTuple{3,Int}[]
        for j in -n:n, i in -m:m
            v = j/n
            u = i/(2m)
            t = min(1.,max(0,abs(j)-2)/width)
            a = t^3*(10-15t+6t^2)
            h = 3/16
            p = min(1.,abs(u)/h)
            smooth = abs(u)<h ? h*(3+6p^2-p^4)/8 : abs(u)
            wall = (3u^2+4v^2-7u*v-u^3)/256
            z = wall + bend*(1-3v/8)*(a*abs(u)+(1-a)*smooth)
            push!(V,scale*SVector(u+curve*v^2,v,z))
            if i>-m && j>-n
                e = length(V)
                b,c,d = e-2m-1,e-1,e-2m-2
                append!(F,isodd(i+j) ? ((d,b,e),(d,e,c)) : ((d,b,c),(b,e,c)))
            end
        end
        return V,F,collect(m+1:2m+1:length(V))
    end
    for curve in (-1/4,0.,1/8), scale in (1/256,1.,512.)
        X,F,axis = taper_panel(9,4,scale,curve,5,1/64)
        E = Evidence(X,F)
        s = decide(E,1.5scale)
        t = decide(ProfileEvidence(E),1.5scale)
        cells = [minmax(a,b) for (a,b) in zip(axis,axis[2:end])]
        ids = Dict(minmax(e...)=>i for (i,e) in pairs(E.edges))
        sharp = [ids[cells[i]] for i in eachindex(cells) if !(8<=i<=11)]
        @test length(sharp)==14
        for selection in (s,t)
            @test all(!=(:seam),decisions(selection)[sharp])
            @test all(!=(:crease),decisions(selection)[[ids[e] for e in cells[8:11]]])
        end
        raw = MC.local_decision(E,1.5scale,0.)
        @test any(==(:seam),decisions(raw)[sharp])
        @test raw.label==s.label
    end
end
