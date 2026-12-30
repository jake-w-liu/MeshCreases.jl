# One small body for each reason why an edge can have no proof.

"Labels, marks and reasons of the edges for which `choose(p, q)` holds, where `p` and `q` are their ends."
function chosen(body, wavelength, choose; settings=Settings())
    result = select_edges(body.points, body.triangles, wavelength; settings)
    ends(e) = (body.points[e[1]], body.points[e[2]])
    return [(l, p, r) for (e, l, p, r) in zip(result.edges, result.label, result.proven, result.reason) if choose(ends(e)...)]
end
all_open(list, label, reason) = !isempty(list) && all(==((label, false, reason)), list)
"An open tube with the radius `R` whose axis is the z axis."
tube(R, H, around, along; kw...) = revolved([(line((R, 0.0), (R, H)), along)], around; kw...)
along_axis(p, q) = norm(p[SOneTo(2)] - q[SOneTo(2)]) < 1e-9
"Ends on the mesh line `x = 0`."
on_line(p, q) = abs(p[1]) < 1e-9 && abs(q[1]) < 1e-9

@testset "facets: the triangles are too large for the wave" begin
    # A tube with 16 sides can also be a prism. The two bodies are lambda/16 apart.
    R, n = 1.0, 16
    distance = R * (1 - cospi(1 / n))
    @test all_open(chosen(tube(R, 1.0, n, 4), 16distance, along_axis), :seam, :facets)
end

@testset "wave: the wall bends too sharply for the wave" begin
    # The triangles are small, but the radius is half a wavelength.
    @test all_open(chosen(tube(0.5, 1.0, 64, 20), 1.0, along_axis), :seam, :wave)
end

@testset "hidden: a crease lies beside the mesh line" begin
    # The walls meet at 40 degrees, a fifth of a cell beside the line.
    cell = 0.2
    roof = sheet((x, y) -> -tan(deg2rad(20)) * abs(x - 0.2cell), [-1, 0, 1], [5, 5], 8)
    @test all_open(chosen(roof, 0.5, on_line), :crease, :hidden)
    # Equality with the largest neighboring seam is a tie. The
    # reported reason should survive a one-ULP change of that turn.
    E = Evidence(roof.points,roof.triangles)
    w = MC.working_wave(E,.5)
    targets = [e for (i,e) in E.parts if on_line(roof.points[E.edges[i][1]],roof.points[E.edges[i][2]])]
    @test !isempty(targets)
    for i in targets
        value = abs(E.excess[i])
        reason(t) = MC.missing_proof(E,i,true,t,E.settings.tolerance*w/MC.ALLOWANCE,w)
        @test reason(prevfloat(value))===reason(value)===reason(nextfloat(value))===:hidden
        @test reason(value+2MC.TIE)===:weak
    end
end

@testset "weak: a small crease could hide" begin
    # Errors of 0.05% of a cell are small, but for short waves a crease of a tenth of a degree counts.
    rng = Xoshiro(4)
    flat = sheet((x, y) -> 0.0, [-1, 1], [10], 10)
    rough = moved(flat, x -> x + 1e-4 * (2rand(rng, Point) .- 1))
    result = select_edges(rough.points, rough.triangles, 0.02)
    @test 40 <= count(==(:crease), result.label) <= 44              # the free border, and hardly any false crease
    weak = count(==(:weak), result.reason)
    @test weak > 0.2length(result.reason)
    # For long waves, such a crease does not count.
    @test count(==(:weak), select_edges(rough.points, rough.triangles, 1.0).reason) < 0.1weak
end

@testset "joint: the mesh does not say how the walls continue" begin
    # Two flat sheets with a gap of a tenth of a triangle: a slot, or an error of the mesh.
    a = sheet((x, y) -> 0.0, [-1, 1], [6], 6)
    points, triangles = together(a, moved(a, x -> x + Point(2 + 0.1 / 3, 0, 0)))
    result = select_edges(points, triangles, 0.1)
    @test result.gaps == 12
    @test count(==(:joint), result.reason) == 12
    @test count(==(:crease), result.label) == 2 * 24 - 12           # the free borders. The simplest body has no slot
end
