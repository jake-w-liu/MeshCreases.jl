# The relation between turns and curvature, and the distances that follow from it, against direct
# calculations.

@testset "turn of an edge on a curved wall" begin
    rng = Xoshiro(1)
    for _ in 1:200
        # A quadratic wall z = -(a x^2 + 2 b x y + c y^2)/2 with slopes of about 1e-4, and two
        # facets with a common edge at any place.
        a, b, c = 1e-4 .* randn(rng, 3)
        z(p) = -(a * p[1]^2 + 2b * p[1] * p[2] + c * p[2]^2) / 2
        p, q = SVector(0.0, -rand(rng) - 0.3), SVector(0.0, rand(rng) + 0.3)
        left, right = SVector(-rand(rng) - 0.3, 2rand(rng) - 1), SVector(rand(rng) + 0.3, 2rand(rng) - 1)
        shift = SVector(randn(rng), randn(rng))
        up(v) = Point(v[1] + shift[1], v[2] + shift[2], z(v + shift))
        points = [up(p), up(q), up(left), up(right)]
        surface, _ = MC.connect(points, [(1, 2, 3), (2, 1, 4)], 1e-15, 1.0)
        turn = surface.turns[findfirst(e -> MC.is_inner(surface, e), 1:length(surface.edges))]
        s = SVector(a, b, c)
        expected = dot(MC.relation(p, q, left, 1.0), s) + dot(MC.relation(q, p, right, 1.0), s)
        @test abs(turn) ≈ abs(expected) rtol = 1e-5 atol = 1e-11
        scale = 1.7                                                   # other units along the edge change the components, not the turn
        @test dot(MC.relation(p, q, left, scale), SVector(a, b * scale, c * scale^2)) ≈ dot(MC.relation(p, q, left, 1.0), s) rtol = 1e-12
    end
end

@testset "distance between a wall and a facet" begin
    rng = Xoshiro(2)
    for _ in 1:200
        t = (randn(rng, SVector{2,Float64}), randn(rng, SVector{2,Float64}), randn(rng, SVector{2,Float64}))
        a, b, c = randn(rng, 3)
        curvature(v) = a * v[1]^2 + 2b * v[1] * v[2] + c * v[2]^2
        height(v) = -curvature(v) / 2
        exact = maximum((i, j) for i in 0:120 for j in 0:120-i) do (i, j)
            weights = (i, j, 120 - i - j) ./ 120
            abs(height(sum(weights .* t)) - sum(weights .* map(height, t)))
        end
        @test MC.distance_from_wall(SVector(a, b, c), t, 1.0) ≈ exact rtol = 3e-2
        @test MC.distance_from_wall(SVector(a, b * 2, c * 4), t, 2.0) ≈ exact rtol = 3e-2
    end
    # A wall with S11 = x: height -x^3/6. The facet has the corners x = 0 and x = 1, and the largest
    # distance is at x = 1/sqrt(3).
    t = (SVector(0.0, 0.0), SVector(1.0, 0.0), SVector(0.0, 1.0))
    @test MC.distance_from_wall(SVector(0.0, 0, 0, 1, 0, 0, 0), t, 1.0) ≈ 1 / (9sqrt(3)) rtol = 2e-2
end

@testset "size of the body" begin
    for body in (box((3, 2, 1), 2), sphere(1.0, 24, 12), lens(1.0, 1.0, 20, 5), cylinder(0.5, 2.0, 24, 4, 2))
        true_ = maximum(norm(p - q) for p in body.points for q in body.points)
        @test 1 - 1e-12 <= MC.enclosing_diameter(body.points) / true_ <= 1.23
    end
end
