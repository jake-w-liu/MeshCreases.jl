module ProfileTests
using MeshCreases, LinearAlgebra, StaticArrays, Test, Random
const MC = MeshCreases
const SR = MersenneTwister(19546)
function grid(points, layers; caps = true, alternate = false)
    n = length(points)
    m = length(layers)-1
    X = MC.Vec3[MC.Vec3((points[i+1] .* r(i))..., z(i)) for (z, r) in layers for i in 0:(n-1)]
    id(i, j) = 1+mod(i, n)+n*j
    F = NTuple{3,Int}[]
    for j in 1:m, i in 0:(n-1)
        a, b, c, d = id(i, j-1), id(i+1, j-1), id(i+1, j), id(i, j)
        forward = alternate ? isodd(i+j) : rand(SR, Bool)
        append!(F, forward ? [(a, b, c), (c, d, a)] : [(b, c, d), (d, a, b)])
    end
    if caps
        for j in (0, m)
            push!(X, sum(X[id(i, j)] for i in 0:(n-1))/n)
            for i in 0:(n-1)
                a, b = id(i, j), id(i+1, j)
                push!(F, j == 0 ? (b, a, length(X)) : (a, b, length(X)))
            end
        end
    end
    return X, F
end

function transform(X, F, scale, loose)
    R = Matrix(qr(randn(SR, 3, 3)).Q)
    rand(SR, Bool) && (R[:, 1].*=-1)
    shift = 5*MC.Vec3(randn(SR, 3))
    Y = [scale*(MC.Vec3(R*x)+shift) for x in X]
    order = randperm(SR, length(X))
    old = invperm(order)
    Y = Y[order]
    G = [Tuple(old[k] for k in (rand(SR, Bool) ? f : reverse(f))) for f in shuffle(SR, F)]
    if loose
        order = [order[v] for f in G for v in f]
        Y = [Y[v] for f in G for v in f]
        G = [(k, k+1, k+2) for k in 1:3:length(Y)]
    end
    return Y, G, order
end
points(n) = [SVector(cospi(2i/n), sinpi(2i/n)) for i in 0:(n-1)]
function irregular(f)
    layers = []
    for j in -4:4
        z = i -> (j+(j%4 == 0 ? 0.0 : 0.25cospi(0.31i)))/4
        r = i -> f(z(i))
        push!(layers, (z, r))
    end
    return layers
end

function shared()
    @testset "Circular and elliptic rims, arbitrary frames and separate facet vertices" begin
        for n in (6, 10, 20, 40),
            m in (1, 3, 8),
            loose in (false, true),
            a in (1.0, 1.5),
            closed in (true, false)

            P = [SVector(p[1]*a, p[2]) for p in points(n)]
            layers = [(i -> j/m, i -> 1.0) for j in 0:m]
            X, F = grid(P, layers; caps = closed)
            X, F, _ = transform(X, F, 0.4, loose)
            ev = ProfileEvidence(X, F)
            @test count(ev.axes.spanning) == n*m
            @test count(ev.axes.elliptic) == n*m
            @test all(ev.axes.unsampled[ev.axes.spanning])
            for λ in (0.04, 0.1, 0.8)
                h = decide(ev, λ)
                @test count(h.ruling) == n*m
                @test all(==(:undecided), h.decision[h.ruling])
                @test !any(h.ray[h.ruling])
                @test (ev.base.connection.joined > 0) == loose
            end
        end
    end
end

function unaligned()
    @testset "Independent axial gradients, degree and support" begin
        for scale in (1e-4, 1.0, 1e3), loose in (false, true), n in (7, 12, 23)
            for (r, k, a) in
                ((z -> 1-0.2abs(z), 1, 0.2), (z -> 1-0.05abs(z)-0.21z^2, 2, 0.05), (z -> sqrt(1-0.28z^2), 3, 0.0))
                X, F = grid(points(n), irregular(r))
                Y, G, _ = transform(X, F, scale, loose)
                E = MC.Evidence(Y, G)
                data = ProfileEvidence(E)
                β = data.axes.radial
                @test any(isfinite, β)
                @test count(>(1e-6), β) == (iszero(a) ? 2n : 3n)
                @test count(z -> abs(z-2atan(a)) < 1e-9, β) >= n
                guess = decide(data, 0.015scale)
                @test count(guess.ray) == (iszero(a) ? 2n : 3n)
            end
            X, F = grid(points(n), irregular(z -> 1-0.11z^2+0.03z^4))
            Y, G, _ = transform(X, F, scale, loose)
            E = MC.Evidence(Y, G)
            @test all(isnan, ProfileEvidence(E).axes.radial)
        end
    end
end

function panels()
    @testset "Planar panels with interior transverse samples" begin
        for span in (10.0, 25.0, 50.0, 85.0), loose in (false, true), m in (1, 4), scale in (0.01, 2.1)
            n = 12
            arc = [SVector(sind(t), cosd(t)) for t in range(-span, span, length = n+1)]
            nodes = MC.Vec2[SVector(-sind(span), -0.2), arc..., SVector(sind(span), -0.2)]
            P = MC.Vec2[]
            for (a, b) in zip(nodes, circshift(nodes, -1))
                append!(P, [a, 0.42a+0.58b])
            end
            layers = [(i -> j/m, i -> 1.0) for j in 0:m]
            X, F = grid(P, layers)
            Y, G, order = transform(X, F, scale, loose)
            data = ProfileEvidence(Y, G)
            s = decide(data, 0.02scale)
            # The ordering map gives the true generating coordinates,
            # independently of the support planes found in the mesh.
            axial = rims = 0
            for (i, (v, w)) in enumerate(s.edges)
                a, b = order[v], order[w]
                p, q = X[a], X[b]
                vertical = p[1:2] == q[1:2] && mod1(a, length(P))%2 == 1
                cap = p[3] == q[3] && p[3] in (0.0, 1.0) && a <= length(P)*(m+1) && b <= length(P)*(m+1)
                axial += vertical
                rims += cap
                @test s.ray[i] == (vertical || cap)
                @test s.decision[i]===:undecided || (s.decision[i]===:crease) == s.ray[i]
            end
            @test axial == length(nodes)*m
            @test rims == 2length(P)
        end
    end
end

@testset "Public profile methods and boundaries" begin
    P = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
    T = [(1, 2, 3)]
    ev = ProfileEvidence(P, T)
    s = profile_edges(P, T, 0.2)
    @test s isa ProfileSelection
    @test all(s.ray)
    @test all(==(:crease), decisions(s))
    @test all(==(:none), s.reason)
    @test !any(s.ruling)
    t = decide(ev, 0.2)
    @test all(getfield(s, k) == getfield(t, k) for k in fieldnames(ProfileSelection))
    @test occursin("3 edges", sprint(show, s))
    @test_throws ArgumentError decide(ev, 0.0)
    @test_throws ArgumentError profile_edges(P, T, Inf)
    @test_throws ArgumentError profile_edges(P, T, -0.1)
end
function paired_sheets()
    ring = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]
    X = MC.Vec3[MC.Vec3(x, y, z) for z in (0., 0.5, 1.) for (x, y) in ring]
    push!(X, MC.Vec3(0.5, 0.5, 0.5), MC.Vec3(0.5, 0.5, 1.))
    F = [(1, 3, 2), (1, 4, 3)]
    W = NTuple{3,Int}[]
    for i in 1:4
        k = mod1(i+1, 4)
        for z in (0, 4)
            a, b = i+z, k+z
            push!(F, (a, b, b+4), (a, b+4, a+4))
        end
        push!(F, (i+8, k+8, 14))
        push!(W, (i+4, k+4, 13))
    end
    return X, [F; W; reverse.(W)]
end

function contacts()
    @testset "Closed convex exterior with an internal shared wall" begin
        X, F = paired_sheets()
        for scale in (1e-4, 1., 1e4), mode in (:forward, :reverse, :mixed, :same)
            Y, G, order = if mode == :mixed
                transform(X, F, scale, false)
            else
                T = mode == :reverse ? reverse.(F) : copy(F)
                if mode == :same
                    T[end-3:end] = T[end-7:end-4]
                end
                (scale .* X, T, collect(eachindex(X)))
            end
            E = ProfileEvidence(Y, G)
            s = decide(E, 0.1scale)
            internal = findall(s.edges) do (a, b)
                X[order[a]][3] == X[order[b]][3] == 0.5
            end
            @test length(internal) == 8
            @test E.internal == internal
            @test !any(s.ray[internal])
            @test all(==(:undecided), s.decision[internal])
            @test all(==(:joint), s.reason[internal])
        end
        # Reject an exterior duplicate, an exposed fold, a wall nearly on
        # the outside, a concave shell, a missing wall face and disjoint solids.
        reject(Y, G) = isempty(MC.SurfaceModels.internal_wall(MC.Evidence(Y, G)))
        @test reject(X, [F; [reverse(first(F))]])
        @test reject(X, [F; [first(F)]])
        taper = copy(X)
        taper[9] += MC.Vec3(0.1, 0.1, 0.)
        @test reject(taper, F)
        for u in (MC.Vec3(-0.1, 0.5, 0.5), MC.Vec3(eps(), 0.5, 0.5))
            moved = copy(X)
            moved[13] = u
            @test reject(moved, F)
        end
        dent = copy(X)
        dent[14] -= MC.Vec3(0., 0., 0.1)
        @test reject(dent, F)
        @test reject(X, F[1:end-1])
        apart = [p+MC.Vec3(2., 0., 0.) for p in X]
        @test reject([X; apart], [F; [t .+ length(X) for t in F]])
    end
end
@testset "An elliptic cylinder and a prism share both cap rims" begin
    # The ellipse is smooth along the generators. The polygon has
    # creases there. Both meet the two plane end caps at right angles.
    n = 11
    P = [SVector(2.25cospi((2i + 0.27)/n), sinpi((2i + 0.27)/n)) for i in 0:n-1]
    X, F = grid(P, [(i -> z, i -> 1.0) for z in (0.0, 4.0)]; alternate=true)
    ev = ProfileEvidence(X, F)
    rims = findall(ev.base.edges) do (i, j)
        max(i, j) <= 2n && X[i][3] == X[j][3]
    end
    @test length(rims) == 2n
    for ratio in (0.125, 12.0, 16.0)
        w = ratio * ev.base.size
        legacy, profile = decide(ev.base, w), decide(ev, w)
        @test !any(==(:seam), profile.decision[rims])
        @test profile.ray[rims] == (legacy.label[rims] .=== :crease)
        @test all(i -> profile.decision[i] !== :undecided || profile.reason[i] !== :none, rims)
    end
end

contacts()
shared()
unaligned()
panels()
end
