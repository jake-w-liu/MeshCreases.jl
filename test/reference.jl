# The package against another program of the same method, on many random meshes: labels, proofs, reasons,
# angles and all other results must be identical. The test runs if the environment variable
# MESHCREASES_REFERENCE holds the path of a file that defines the module `Creases`, and MESHCREASES_MESHES can
# hold the number of meshes.

module Reference
include(ENV["MESHCREASES_REFERENCE"])
end
const Other = Reference.Creases

"A random body: its kind, its mesh, and whether its vertices are shared or displaced."
function random_mesh(rng)
    between(a, b) = a + (b - a) * rand(rng)
    irregular = rand(rng, Bool) ? Dice(rand(rng, 1:10^6)) : nothing
    around, along = rand(rng, 6:40), rand(rng, 1:12)
    kind = rand(rng, 1:8)
    body = if kind == 1
        box(ntuple(_ -> between(0.3, 2), 3), rand(rng, 1:6); irregular)
    elseif kind == 2
        cylinder(between(0.2, 1), between(0.3, 2), around, along, rand(rng, 1:5); irregular)
    elseif kind == 3
        sphere(between(0.3, 1), around, rand(rng, 4:16); irregular)
    elseif kind == 4
        lens(between(0.3, 1), between(0.05, 2.5), around, along; irregular)
    elseif kind == 5                                    # two curved walls that meet at a crease
        a, b, c, d = between(-0.5, 0.5), between(-0.5, 0.5), between(-0.4, 0.4), between(0, 0.8)
        sheet((x, y) -> a * x * abs(x) + b * x^2 + c * y^2 - d * abs(x), [-1, 0, 1], [rand(rng, 2:9), rand(rng, 2:9)], rand(rng, 3:14); irregular)
    elseif kind == 6                                    # a crease or a narrow bend between two mesh lines
        d, x0, w = between(0.02, 1), between(0, 0.1), between(0.001, 0.05)
        sheet((x, y) -> -d * sqrt((x - x0)^2 + w^2), [-1, 0, 1], [rand(rng, 3:9), rand(rng, 3:9)], rand(rng, 3:14); irregular)
    elseif kind == 7                                    # curvature that changes from cell to cell
        a, b = between(1.01, 1.3), between(0.05, 0.4)
        sheet((x, y) -> b * sqrt(x + a) - 0.1y^2, [-1, 1], [rand(rng, 4:12)], rand(rng, 4:12); irregular)
    else                                                # two tubes with different divisions
        r, h = between(0.3, 0.8), between(0.3, 1)
        wall(n, z0, z1) = revolved([(line((r, z0), (r, z1)), rand(rng, 1:5))], n; irregular)
        points, triangles = together(wall(around, 0.0, h), wall(rand(rng, 6:40), h, 2h))
        Body(points, triangles, zeros(Int, length(triangles)), Set{NTuple{2,Int}}())
    end
    points, triangles = body.points, body.triangles
    if rand(rng) < 0.3                                  # errors of the coordinates
        noise = 10.0^between(-9, -2.5)
        points = [x + noise * randn(rng, Point) for x in points]
    end
    if rand(rng) < 0.3                                  # no shared vertices
        points, triangles, _ = facet_soup(Body(points, triangles, body.walls, body.smooth), rng; change=rand(rng, Bool) ? identity : x -> Point(Float32.(x)))
    end
    return points, triangles
end

@testset "the same results as another program" begin
    rng = Xoshiro(2026)
    for _ in 1:parse(Int, get(ENV, "MESHCREASES_MESHES", "200"))
        points, triangles = random_mesh(rng)
        ours = Evidence(points, triangles)
        theirs = Other.Evidence(points, triangles)
        for wavelength in (0.02, 0.1, 0.5, 2.0)
            a, b = decide(ours, wavelength), Other.decide(theirs, wavelength)
            @test a.edges == b.edges
            @test a.label == b.label
            @test a.proven == b.proven
            @test a.reason == b.reason
            @test isequal(a.angle, b.angle)
            @test a.sides == b.sides && a.vertex == b.vertex
            @test (a.joined, a.refused, a.gaps) == (b.joined, b.refused, b.gaps)
        end
    end
end
