# Several bodies in one mesh. Where two of them touch, they are one body for the wave.

"Labels of the edges whose two ends fulfil `at`, with the number of the body that they belong to."
function labels_at(result, points, first_body, at)
    return [(e[1] <= first_body ? 1 : 2, l, p) for (e, l, p) in zip(result.edges, result.label, result.proven) if all(v -> at(points[v]), e)]
end

"Does the edge lie on an edge of the box with the corners (0, 0, 0) and (2, 1, 1)?"
on_crease(p, q) = count(i -> p[i] == q[i] && p[i] in (0, i == 1 ? 2 : 1), 1:3) >= 2

@testset "bodies in contact" begin
    a = box((1, 1, 1), 4)
    n = length(a.points)
    alone = select_edges(a.points, a.triangles, 0.3)
    @test count(==(:crease), alone.label) == 48
    # Two boxes with a common wall are one box of twice the length. The rim of the common wall is no crease.
    for other in (box((1, 1, 1), 4), box((1, 1, 1), 3), box((1, 1, 1), 5; irregular=Dice(20)))         # the same vertices there, and others
        points, triangles = together(a, moved(other, x -> x + Point(1, 0, 0)))
        result = select_edges(points, triangles, 0.3)
        on_rim(e) = all(v -> points[v][1] == 1, e) && any(i -> points[e[1]][i] == points[e[2]][i] && points[e[1]][i] in (0, 1), 2:3)
        rim = [(l, p) for (e, l, p) in zip(result.edges, result.label, result.proven) if on_rim(e)]
        @test !isempty(rim) && all(==((:seam, false)), rim)
        outside(e) = any(v -> points[v][1] != 1, e)
        creases = count(((e, l),) -> l === :crease && outside(e), zip(result.edges, result.label))
        @test creases == count(e -> outside(e) && on_crease(points[e[1]], points[e[2]]), result.edges)
    end
    # Bodies that touch along an edge or in a corner keep all their creases.
    for shift in ((1, 1, 0), (1, 1, 1))
        points, triangles = together(a, moved(a, x -> x + Point(shift)))
        @test count(==(:crease), select_edges(points, triangles, 0.3).label) == 96
    end
    # A small box on a large one: its foot is a crease, on both bodies.
    small = moved(box((0.5, 0.5, 0.5), 2), x -> x + Point(0.25, 0.25, 1))
    points, triangles = together(a, small)
    result = select_edges(points, triangles, 0.3)
    foot(p) = p[3] == 1 && (p[1] in (0.25, 0.75) && 0.25 <= p[2] <= 0.75 || p[2] in (0.25, 0.75) && 0.25 <= p[1] <= 0.75)
    straight(e) = any(i -> points[e[1]][i] == points[e[2]][i] && points[e[1]][i] in (0.25, 0.75), 1:2)
    at_foot = [l for (e, l) in zip(result.edges, result.label) if all(v -> foot(points[v]), e) && straight(e)]
    @test length(at_foot) == 16 && all(==(:crease), at_foot)
    # A narrow slit between the boxes is no contact: each keeps its rim.
    points, triangles = together(a, moved(a, x -> x + Point(1.001, 0, 0)))
    @test count(==(:crease), select_edges(points, triangles, 0.3).label) == 96
end

@testset "sheets and repeated facets" begin
    a = box((1, 1, 1), 4)
    alone = select_edges(a.points, a.triangles, 0.3)
    result = select_edges(a.points, [a.triangles; a.triangles], 0.3)          # every triangle twice
    @test result.label == alone.label && result.proven == alone.proven
    # A sheet with two sides: its border is a crease, not a free edge. A fold is a crease on both sides.
    s = sheet((x, y) -> 0.0, [-1, 1], [6], 6)
    back(t) = (t[1], t[3], t[2])
    result = select_edges(s.points, [s.triangles; back.(s.triangles)], 0.3)
    @test count(==(:crease), result.label) == 24
    fold = sheet((x, y) -> -abs(x), [-1, 0, 1], [3, 3], 6)
    points, triangles = together(fold, Body(fold.points, back.(fold.triangles), fold.walls, fold.smooth))
    result = select_edges(points, triangles, 0.3)
    on_fold = [l for (e, l) in zip(result.edges, result.label) if all(v -> abs(points[v][1]) < 1e-12, e)]
    @test !isempty(on_fold) && all(==(:crease), on_fold)
    # A fin on a sheet: three walls meet at its foot.
    fin = moved(sheet((x, y) -> 0.0, [0, 1], [3], 6), x -> Point(0, x[2], x[1]))
    points, triangles = together(s, fin)
    result = select_edges(points, triangles, 0.3)
    foot = [(l, p, r) for (e, l, p, r) in zip(result.edges, result.label, result.proven, result.reason) if all(v -> abs(points[v][1]) < 1e-12 && abs(points[v][3]) < 1e-12, e)]
    @test length(foot) == 12 && all(==((:crease, false, :joint)), foot)          # six edges of the sheet and six of the fin
    # Facets without area and wrong orientations do not matter.
    result = select_edges(a.points, [a.triangles; (1, 2, 2)], 0.3)
    @test count(==(:crease), result.label) == 48 && result.sides[end][2] == 0
    flipped = [isodd(i) ? t : back(t) for (i, t) in enumerate(a.triangles)]
    @test labels(select_edges(a.points, flipped, 0.3)) == labels(alone)
end
