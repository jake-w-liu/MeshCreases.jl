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
