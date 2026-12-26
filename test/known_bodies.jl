# Bodies whose creases are known from their surfaces. No label may be wrong, and most edges must have a
# proof.

@testset "flat walls" begin
    # With one cell for each wall, the mesh alone does not prove a crease. The labels are right all the same.
    for w in (0.1, 1.0, 10.0)
        result = select_edges(box((3, 2, 1), 1).points, box((3, 2, 1), 1).triangles, w)
        @test all(((l, p),) -> (l === :crease) == !p, zip(result.label, result.proven))
    end
    check(box((3, 2, 1), 1), (0.1, 1.0, 10.0))
    check(box((3, 2, 1), 6), (0.1, 1.0, 10.0); proven=0.9)
    check(box((3, 2, 1), 6; irregular=Dice(1)), (0.1, 1.0, 10.0); proven=0.9)
    # The six edges of a tetrahedron are creases.
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    result = select_edges(points, [(1, 3, 2), (1, 2, 4), (2, 3, 4), (1, 4, 3)], 0.1)
    @test all(==(:crease), result.label) && !any(result.proven)
    # A roof of 2 degrees is a crease, as long as it is not too weak for the wave.
    roof = sheet((x, y) -> -tan(deg2rad(1)) * abs(x), [-1, 0, 1], [5, 5], 8; irregular=Dice(2))
    check(roof, (0.05, 0.3); proven=0.95)
end

@testset "curved walls" begin
    for irregular in (nothing, Dice(3))
        # At these wavelengths, the triangles are small enough and the radius of 0.5 is large enough.
        enough = irregular === nothing ? 0.9 : 0.7
        check(cylinder(0.5, 1.0, 48, 12, 6; irregular), (0.15, 0.3); proven=enough)
        check(sphere(0.5, 48, 24; irregular), (0.15, 0.3); proven=enough)
        check(lens(0.5, deg2rad(60), 48, 12; irregular), (0.15, 0.3); proven=enough)
        # Shorter waves see the triangles, longer ones the radius. No label may be wrong.
        check(cylinder(0.5, 1.0, 48, 12, 6; irregular), (0.02, 1.0))
        check(lens(0.5, deg2rad(60), 48, 12; irregular), (0.02, 1.0))
        # Two curved walls that meet at 8 degrees. The crease is weaker than the turn of many seams.
        ridge = sheet((x, y) -> -0.4x^2 - 0.2y^2 - tan(deg2rad(4)) * abs(x), [-1, 0, 1], [10, 10], 20; irregular)
        check(ridge, (0.05, 0.2, 0.6))
    end
    # The curvature of this wall changes from cell to cell. Nearly every edge has a proof, because the wall that is
    # fitted to the neighbors follows this change.
    check(sheet((x, y) -> -0.3x^2 - 0.15x^3 - 0.2y^2, [-1, 1], [24], 24), (0.1, 0.4); proven=0.99)
    # The crease of a lens is found although the seams of its walls turn by up to 8 degrees.
    thin = lens(0.5, deg2rad(25), 48, 12)
    @test count(==(:crease), select_edges(thin.points, thin.triangles, 0.1).label) == 48
end

@testset "one mesh with two bodies" begin
    # A prism with 16 sides has the vertices of a cylinder. The distance between the two is
    # lambda/32 at this wavelength.
    R, n = 0.5, 16
    distance = R * (1 - cospi(1 / n))
    body = cylinder(R, 1.0, n, 4, 3)
    side(body, result) = [(l, p, r) for (e, l, p, r) in zip(result.edges, result.label, result.proven, result.reason) if is_vertical(body, e, R)]
    # Far apart for the wave: both bodies are possible. The simplest one is the cylinder.
    @test all(==((:seam, false, :facets)), side(body, select_edges(body.points, body.triangles, 32 * distance / 2)))
    # One body for the wave. The wavelength must also be shorter than the radius.
    fine = cylinder(R, 1.0, 40, 8, 6)
    @test all(==((:seam, true, :none)), side(fine, select_edges(fine.points, fine.triangles, 0.2)))
    # A corner of 90 degrees that is cut off, a chamfer, and a round edge with one cell have the same mesh. There is no
    # proof for its two lines.
    c = 0.1
    chamfer = Body()
    seen = Dict{Point,Int}()
    corners = [(-1.0, 0.0), (-c, 0.0), (0.0, -c), (0.0, -1.0)]
    for (wall, (a, b)) in enumerate(zip(corners[1:end-1], corners[2:end]))
        wall!(chamfer, seen, wall, (t, y) -> Point((1 - t) * a[1] + t * b[1], y, (1 - t) * a[2] + t * b[2]), steps(0, 1, wall == 2 ? 1 : 6), steps(-1, 1, 6))
    end
    result = select_edges(chamfer.points, chamfer.triangles, 0.05)
    at(x) = [p for (e, p) in zip(result.edges, result.proven) if all(v -> chamfer.points[v] ≈ Point(x[1], chamfer.points[v][2], x[2]), e)]
    feet = [at((-c, 0)); at((0, -c))]
    @test length(feet) == 12 && !any(feet)
end
