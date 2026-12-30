# The unoptimized Creases program supplies the local decisions. Check
# every field against it, then also check the public result against a
# direct calculation of the sheet ambiguity rule. MESHCREASES_REFERENCE
# names that program. MESHCREASES_MESHES sets the sample count.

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

# The comparison program ends at the local classifier. Check the public
# decision separately. Use the same chart and path definitions, but visit
# every pair and every triangle directly, without spatial pruning.
function reference_graph(m, data, steepest)
    X = data.X
    xy = [SVector(p[1],p[2]) for p in X]
    z = last.(X)
    n = length(X)
    slope = tan(min(pi/4,steepest/2))
    tie = 1e-9
    distance(i,j) = norm(xy[i]-xy[j])

    function bumps()
        delta = (maximum(z)-minimum(z))/2+tie
        h = minimum(distance(i,j) for (i,j) in m.edges)
        r = h/2-tie
        2delta < r*slope || return nothing
        minimum(distance(i,j) for j in 2:n for i in 1:j-1)>2r+tie || return nothing
        height = delta
        for face in m.facets
            center = sum(xy[i] for i in face)/3
            reach = maximum(norm(xy[i]-center) for i in face)+r+tie
            if reach>=7h
                height = 2delta
                break
            end
            for i in 1:n
                norm(xy[i]-center)<=reach || continue
                height = max(height,maximum(abs(z[i]-z[j]) for j in face))
            end
        end
        return ((height+tie)*data.radius,6delta/(r^2*data.radius))
    end

    function tangents()
        # Solve for the affine slope in each face and average those
        # slopes with projected area weights at incident vertices.
        weight = zeros(n)
        G = fill(zero(first(xy)),n)
        for face in m.facets
            i,j,k = face
            A = hcat(xy[j]-xy[i],xy[k]-xy[i])
            q = abs(det(A))
            g = A' \ SVector(z[j]-z[i],z[k]-z[i])
            for v in face
                G[v] += q*g
                weight[v] += q
            end
        end
        minimum(weight)>tie || return nothing
        G ./= weight
        K = 0.
        for j in 2:n, i in 1:j-1
            d = xy[i]-xy[j]
            r = norm(d)
            r^2>tie || return nothing
            a = abs(2(z[i]-z[j])-dot(G[i]+G[j],d))
            K = max(K,(a+hypot(a,r*norm(G[i]-G[j]))+tie)/(r^2-tie))
        end
        bound = height = 0.
        for (i,j) in m.edges
            d = xy[i]-xy[j]
            dg = G[i]-G[j]
            q = K^2*dot(d,d)-dot(dg,dg)
            bound = max(bound,q/3)
            height = max(height,(q/K+2abs(dot(dg,d)))/12)
        end
        maximum(norm,G)+sqrt(bound)+tie<slope || return nothing
        return ((height+tie)*data.radius,K/data.radius)
    end
    return (bumps(),tangents())
end

function reference_sheet(E)
    S = MC.SheetModels
    data = S.sheet_data(E)
    isnothing(data) && return nothing
    m = E.mesh
    topology = S.connectivity(m)
    isnothing(topology) && return nothing
    bounds = reference_graph(m,data,E.settings.steepest_turn)
    all(isnothing,bounds) && return nothing
    # The determinant of a sum of unit direction projectors equals
    # the sum of squared cross products over unordered pairs.
    xy = [SVector(p[1],p[2]) for p in data.X]
    inner = [MC.is_inner(m,k) for k in eachindex(m.edges)]
    eligible = inner .& (.!E.flat .| (abs.(m.turns).>1e-9))
    directions = [SVector{2,Float64}[] for p in xy]
    for k in findall(eligible)
        i,j = m.edges[k]
        u = normalize(xy[i]-xy[j])
        push!(directions[i],u)
        push!(directions[j],u)
    end
    crossing = map(directions) do v
        area2 = sum((det(hcat(v[i],v[j]))^2 for j in 2:length(v) for i in 1:j-1);init=0.)
        area2 > 1e-9*length(v)^2
    end
    for (k,(i,j)) in enumerate(m.edges)
        eligible[k] |= crossing[i] || crossing[j]
    end
    for path in S.path_charts(data.X,topology)
        for (i,j) in zip(path.line,Iterators.drop(path.line,1))
            eligible[topology.index[minmax(i,j)]] = true
        end
    end
    return (;bounds,input=data.input,inner,eligible)
end

function reference_public(b, E, wavelength, sheet)
    isnothing(sheet) && return b
    wave = MC.working_wave(E,wavelength)
    possible = any(sheet.bounds) do lens
        !isnothing(lens) && lens[1] < wave*E.settings.tolerance/1.1 &&
            sqrt(2.)*lens[2]*wave < 1/1.1
    end
    possible || return b
    result = deepcopy(b)
    for (k,i) in enumerate(sheet.input)
        sheet.inner[k] && b.proven[i] || continue
        if b.label[i]===:crease || sheet.eligible[k]
            result.proven[i] = false
            result.reason[i] = :facets
        end
    end
    return result
end

function same_selection(a,b)
    @test a.edges == b.edges
    @test a.label == b.label
    @test a.proven == b.proven
    @test a.reason == b.reason
    @test isequal(a.angle, b.angle)
    @test a.sides == b.sides && a.vertex == b.vertex
    @test (a.joined, a.refused, a.gaps) == (b.joined, b.refused, b.gaps)
end

@testset "the same results as another program" begin
    rng = Xoshiro(2026)
    for _ in 1:parse(Int, get(ENV, "MESHCREASES_MESHES", "200"))
        points, triangles = random_mesh(rng)
        ours = Evidence(points, triangles)
        theirs = Other.Evidence(points, triangles)
        sheet = reference_sheet(ours)
        for wavelength in (0.02, 0.1, 0.5, 2.0)
            baseline = Other.decide(theirs, wavelength)
            same_selection(MC.local_decision(ours,wavelength,0.), baseline)
            expected = reference_public(baseline,ours,wavelength,sheet)
            same_selection(decide(ours,wavelength), expected)
        end
    end
end
