# The distance between the facets and the smooth wall, on small irregular meshes whose curvature changes
# strongly from cell to cell. The wall is known here. The estimate must not be smaller than the true distance by
# more than the allowance of 10%, because an edge could then become a proven seam that is none.

"Largest height of the wall `z = f(x, y)` above each triangle."
function heights(body, f)
    return map(body.triangles) do t
        p = map(v -> body.points[v], t)
        n = normalize(cross(p[2] - p[1], p[3] - p[1]))
        maximum((i, j) for i in 0:12 for j in 0:12-i) do (i, j)
            q = (i * p[1] + j * p[2] + (12 - i - j) * p[3]) / 12
            abs((f(q[1], q[2]) - q[3]) * n[3])
        end
    end
end

"The estimated distance over the true one at every edge between two facets of a wall."
function estimate_over_truth(body, f; settings=MC.Settings())
    evidence = Evidence(body.points, body.triangles; settings)
    farthest = zeros(length(body.points))
    for (t, d) in zip(body.triangles, heights(body, f)), v in t
        farthest[v] = max(farthest[v], d)
    end
    part = Dict(evidence.parts)
    truth = true_creases(body)
    return [evidence.distances[part[i]] / max(farthest[a], farthest[b]) for (i, (a, b)) in enumerate(evidence.edges) if !truth[minmax(a, b)]]
end

@testset "distance where the curvature changes strongly" begin
    nose(a, b) = (x, y) -> a * sqrt(x + b)
    hump(a, b) = (x, y) -> a * exp(-b * x^2)
    dome(a, b) = (x, y) -> a * exp(-b * (x^2 + y^2))
    for (f, n, seed) in ((hump(0.15, 12), 8, 7), (hump(0.15, 12), 10, 9), (nose(0.15, 1.02), 10, 19), (nose(0.15, 1.02), 10, 2), (dome(0.2, 6), 8, 1))
        body = sheet(f, [-1, 1], [n], n; irregular=Dice(seed))
        @test minimum(estimate_over_truth(body, f)) > 1 / 1.1
        @test minimum(estimate_over_truth(body, f; settings=MC.Settings(spreads=0.0))) < 1 / 1.1        # the spread of the views is needed here
    end
    # On a wall that the mesh resolves, the estimate is close.
    arc(x, y) = sqrt(4 - x^2)
    ratios = estimate_over_truth(sheet(arc, [-1, 1], [16], 16; irregular=Dice(5)), arc)
    @test minimum(ratios) > 1 / 1.1
    @test sort(ratios)[end÷2] < 1.5
end
