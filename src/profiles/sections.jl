struct Ruling
    first::Int
    last::Int
    edges::Vector{Int}
end

function rulings(E, A, B, tol)
    m = E.mesh
    X = m.points
    high = Set(B.cycle)
    t = A.axis
    span = dot(t, B.center-A.center)
    out = [Tuple{Int,Int}[] for _ in X]
    for (e, (i, j)) in enumerate(m.edges)
        delta = X[j]-X[i]
        h = dot(t, delta)
        abs(h) > 2tol && norm(project(delta, t)) < tol || continue
        a, b = h > 0 ? (i, j) : (j, i)
        push!(out[a], (b, e))
    end
    R = Ruling[]
    for i in A.cycle
        j = i
        edges = Int[]
        while length(out[j]) == 1
            j, e = only(out[j])
            push!(edges, e)
            norm(project(X[j]-X[i], t)) < tol || break
        end
        j in high && norm(X[j]-X[i]-span*t) < 2tol || continue
        push!(R, Ruling(i, j, edges))
    end
    return R
end

struct SectionFit
    kind::Int
    center::V
    normal::V
end
const NONE = SectionFit(0, zero(V), zero(V))

function distinct(P, tol, k)
    q = V[]
    for x in P
        all(a -> norm(a-x) > 8tol, q) || continue
        push!(q, x)
        length(q) == k && return true
    end
    return false
end

# A line or a circle is accepted only with more samples than parameters.
function primitive(P, t, tol)
    distinct(P, tol, 3) || return NONE
    p = P[1]
    a = argmax(q -> norm(q-p), P)
    b = argmax(q -> norm(q-a), P)
    v = b-a
    u = normalize(v)
    w = cross(t, u)
    c = argmax(q -> abs(dot(q-a, w)), P)
    C = dot(c-a, w)
    if abs(C) < tol
        return SectionFit(1, a, u)
    end
    abs(C) > 100tol && distinct(P, tol, 4) || return NONE
    s = (a+b)/2
    h = (dot(c-s, c-s)-dot(v, v)/4)/(2C)
    o = s+w*h
    r = norm(a-o)
    r > tol && all(x -> abs(norm(x-o)-r) < tol, P) || return NONE
    return SectionFit(2, o, t)
end

function tangent(fit, p, q)
    fit.kind > 0 || return zero(V)
    T = fit.kind == 1 ? fit.normal : normalize(cross(fit.normal, p-fit.center))
    s = dot(T, q-p)
    abs(s) > 1e-6*norm(q-p) || return zero(V)
    return sign(s)*T
end

# A full elliptical section is a simpler alternative when all side
# vertices lie on a single ellipse. Unlike a general conic this excludes
# pairs of intersecting lines and open or unbounded curves.
function ellipse_model(P, t, tol)
    distinct(P, tol, 6) || return nothing
    o = sum(P)/length(P)
    v = argmax(q -> norm(q-o), P)-o
    u = normalize(v)
    w = cross(t, u)
    r = norm(v)
    v0 = tol/r
    A = Matrix{Float64}(undef, length(P), 6)
    rt = sqrt(2.0)
    for (i, x) in enumerate(P)
        a, b = dot(x-o, u)/r, dot(x-o, w)/r
        A[i, :] .= (a*a, rt*a*b, b*b, rt*a, rt*b, 1.0)
    end
    F = svd!(A)
    F.S[6] <= 2v0*F.S[1] && F.S[5] > 100v0*F.S[1] || return nothing
    a, b, c, d, e, f = F.Vt[6, :]
    B = @SMatrix [a b/rt; b/rt c]
    det(B) > max(1e-6, 100v0)*norm(B)^2 || return nothing
    l = XY(d/rt, e/rt)
    for x in P
        y = XY(dot(x-o, u)/r, dot(x-o, w)/r)
        v = B*y+l
        norm(v) > sqrt(v0) && abs(dot(y, v+l)+f) <= 2v0*norm(v) || return nothing
    end
    return (;o,u,w,r,B,l,sigma=F.S[5])
end

ellipse(P,t,tol) = !isnothing(ellipse_model(P,t,tol))

# The walls are the connected components after cutting the mesh along
# all cap-to-cap generators. Every component must span two generators.
function sides(E, pl, A, B, R)
    m = E.mesh
    cut = zeros(Int, length(m.edges))
    for (j, g) in enumerate(R)

        cut[g.edges] .= j
    end
    s = zeros(Int, length(m.facets))
    for f in eachindex(m.facets)
        pl.byface[f] in (A.face, B.face) && (s[f] = -1)
    end
    boundary = Vector{Int}[]
    vertices = Vector{Int}[]
    todo = Int[]
    for f in eachindex(s)
        s[f] == 0 || continue
        k = length(boundary)+1
        push!(todo, f)
        s[f] = k
        verts = Int[]
        bound = Int[]
        while !isempty(todo)
            i = pop!(todo)
            append!(verts, m.facets[i])
            for e in m.facet_edges[i]
                j = MC.other_facet(m, e, i)
                j > 0 && s[j] != -1 || continue
                if cut[e] > 0
                    push!(bound, cut[e])
                elseif s[j] == 0
                    s[j] = k
                    push!(todo, j)
                end
            end
        end
        sort!(unique!(bound))
        length(bound) == 2 || return nothing
        push!(boundary, bound)
        push!(vertices, unique!(verts))
    end
    length(vertices) == length(R) || return nothing
    return (; vertices, boundary, s, cut)
end

# Signed directions on successive arcs must be consistent over the whole
# support. Use this only for a ray choice, never to establish certainty.
function arc(P, t, tol, limit)
    h = primitive(P, t, tol)
    h.kind == 2 || return false
    d = 0
    for i in 1:(length(P)-1)
        a, b = P[i]-h.center, P[i+1]-h.center
        θ = atan(dot(t, cross(a, b)), dot(a, b))
        1e-5 < abs(θ) < limit || return false
        d == 0 || sign(θ) == d || return false
        d = sign(θ)
    end
    return true
end

# A single line interval may be the tangent of the next arc.
# Infer that direction only if continuation at its far endpoint
# agrees with a supported line or circle to coordinate accuracy.
function enddirection(P, t, tol, limit)
    p, q = P[1:2]
    fit = primitive(P[1:3], t, tol)
    if fit.kind == 1
        return tangent(fit, p, q), 2
    elseif arc(P[1:4], t, tol, limit)
        return tangent(primitive(P[1:4], t, tol), p, q), 2
    elseif arc(P[2:5], t, tol, limit)
        fit = primitive(P[2:5], t, tol)
        d = tangent(fit, q, P[3])
        norm(d-normalize(q-p)) < max(1e-7, 10tol/norm(q-p)) && return d, 1
    end
    return zero(V), 0
end

# Any proposed arch omits two vertices, hence just four turns between
# chord lines. Each omitted turn is at most pi/2. Along the arch the
# n-3 steps between consecutive normals are smaller than limit. The
# sum of each pair of normals lies between them, so the total turn
# of these sums cannot exceed that of the normals.
#
# For a quadratic, the sum of the two endpoint gradients is normal
# to their chord. The residual in ellipse_model allows a component
# along a chord of length h of at most 2tol/h times the sum of the
# gradient lengths. For limit < pi/2 the sine of the angular error
# is thus at most 2sqrt(2)*tol/h. Allow 8err/h radians at each end
# for this and projection error. Use the full fit if poorly resolved.
function excessive_arc_turn(U,t,limit,err)
    limit < pi/2 || return false
    previous=last(U)-U[end-1]
    a=last(U)
    total=0.
    for b in U
        abs(dot(b,t))<=err/16 || return false
        d=b-a
        h=norm(d)
        h>16err || return false
        total+=atan(norm(cross(previous,d)),abs(dot(previous,d)))-16err/h
        previous,a=d,b
    end
    return total>2pi+(length(U)-3)*limit
end

# A single chord can represent a straight panel. Two steep corners at
# the back and an opposite parallel panel support that interpretation.
function backed_arc!(mask,E,U,R,t,tol)
    n=length(U)
    n>=9 || return
    pt(i)=U[mod1(i,n)]
    limit=E.settings.steepest_turn
    err=max(4E.resolution,sqrt(eps())*E.size,tol)
    steep(u,v)=atan(norm(cross(u,v)),dot(u,v))>limit+8err/min(norm(u),norm(v))
    checked=false
    for i in 1:n
        a,b,c,d=pt(i),pt(i+1),pt(i+2),pt(i+3)
        u,v,w=b-a,c-b,d-c
        min(norm(u),norm(v),norm(w))>16err || continue
        steep(u,v) && steep(v,w) || continue
        dot(u,w)<0 && norm(cross(u,w))<=2tol*(norm(u)+norm(w)) || continue
        # One pass can rule out all bases of a corrugated section.
        if !checked
            excessive_arc_turn(U,t,limit,err) && return
            checked=true
        end
        P=[pt(j) for j in i+3:i+n]
        fit=ellipse_model(P,t,tol)
        isnothing(fit) && continue
        o,x,y,r,B,l,sigma=fit
        function gradient(p)
            z=(p-o)/r
            g=B*XY(dot(x,z),dot(y,z))+l
            return g[1]*x+g[2]*y
        end
        G=gradient.(P)
        orientation=sign(dot(t,cross(G[1],G[2])))
        iszero(orientation) && continue
        all(1:length(P)-1) do j
            dot(G[j],G[j+1])>cos(limit)*norm(G[j])*norm(G[j+1]) &&
                orientation*dot(t,cross(G[j],G[j+1]))>0
        end || continue
        # Rows encode zz' with |z| <= sqrt(2). A shift of at most h
        # changes one row by at most h*(2sqrt(2)+h). Divide the
        # Frobenius bound by the fifth singular value to bound the
        # sine of the angle to a compatible unit conic. Resolve its
        # sign. Its normal at the perturbed point then changes by
        # at most twice this sine plus the shift itself.
        h=err/r
        slope=sqrt(length(P))*h*(2sqrt(2.)+h)/sigma
        # At the measured points the compatible normal has magnitude
        # at most |g|+2*slope. Taylor expansion of that same quadratic
        # gives a second residual bound for each row.
        residual=h*sqrt(sum(g->(2norm(g)+4slope+h)^2,G))
        bound=h+2min(slope,residual/sigma)
        for (k,g,line) in ((i,last(G),u),(i+3,first(G),w))
            abs(dot(g,line)) > norm(line)*bound+2err*(norm(g)+bound) || continue
            mask[R[mod1(k,n)].edges].=true
        end
    end
end


function sectionjumps!(turn, uncertainty, backed, E, X, A, B, S, R, tol)
    # All noncap samples must lie on the matched panel generators.
    n = length(R)
    n == length(A.cycle) == length(B.cycle) && n >= 6 || return
    U = [X[g.first] for g in R]
    for (k, V) in enumerate(S.vertices)
        a, b = S.boundary[k]
        all(i -> min(norm(X[i]-U[a]), norm(X[i]-U[b])) < tol, V) || return
    end
    backed_arc!(backed,E,U,R,A.axis,tol)
    for (i, r) in enumerate(R)
        L = [U[mod1(i-j, n)] for j in 0:4]
        H = [U[mod1(i+j, n)] for j in 0:4]
        a, k = enddirection(L, A.axis, tol, E.settings.steepest_turn)
        b, l = enddirection(H, A.axis, tol, E.settings.steepest_turn)
        k > 0 && l > 0 || continue
        θ = atan(norm(cross(a, b)), -dot(a, b))
        turn[r.edges] .= θ
        # Moving either endpoint within the geometric fit tolerance
        # rotates each sample chord by at most asin(2 tol / length).
        # This is a screen on resolvability, not a confidence bound on
        # a fitted tangent. Ill-conditioned curvature remains uncertain.
        err(P) = asin(min(1.0, 2tol/min(norm(P[1]-P[2]), norm(P[2]-P[3]))))
        uncertainty[r.edges] .= err(L)+err(H)
    end
end

function axis_models(E, pl)
    m = E.mesh
    n = length(m.edges)
    tol = max(64eps(E.size), 32pl.rounding, 1e-9*E.size)
    elliptic = falses(n)
    arcs = falses(n)
    jump = fill(NaN, n)
    profile = fill(NaN, n)
    uncertainty = fill(Inf, n)
    backed = falses(n)
    simple = falses(n)
    spanning = falses(n)
    radial = fill(NaN, n)
    radius = 0.0
    count = 0
    for (A, B) in cap_pairs(E, pl, tol)
        profile_fit = revolving(E, pl, A, B, tol)
        if !isnothing(profile_fit)
            count += 1
            radial = profile_fit.β
            radius = profile_fit.radius
        end
        R = rulings(E, A, B, tol)
        for r in R
            spanning[r.edges] .= true
        end
        length(R) >= 2 || continue
        Y = [project(x-A.center, A.axis) for x in m.points]
        S = sides(E, pl, A, B, R)
        S === nothing && continue
        sectionjumps!(profile, uncertainty, backed, E, Y, A, B, S, R, tol)
        t = A.axis
        H = [primitive(Y[V], t, tol) for V in S.vertices]
        if length(R) == length(A.cycle) == length(B.cycle) && length(R) >= 6
            U = [Y[g.first] for g in R]
            full = ellipse(Y[unique(vcat(S.vertices...))], t, tol)
            for (i, g) in enumerate(R)
                data = [U[mod1(j, length(R))] for j in (i-3):(i+3)]
                elliptic[g.edges] .= full
                if arc(data[2:5], t, tol, E.settings.steepest_turn) ||
                   arc(data[3:6], t, tol, E.settings.steepest_turn)
                    arcs[g.edges] .= true
                end
            end
        end
        function direction(k, j)
            a, b = S.boundary[k]
            j in (a, b) || return zero(V)
            h = j == a ? b : a
            return tangent(H[k], Y[R[j].first], Y[R[h].first])
        end
        for e in eachindex(m.edges)
            f, g = m.neighbors[e]
            g > 0 && S.s[f] > 0 && S.s[g] > 0 || continue
            a, b = S.s[f], S.s[g]
            if a == b && H[a].kind > 0
                simple[e] = true
            elseif a != b && S.cut[e] > 0
                j = S.cut[e]
                u = direction(a, j)
                v = direction(b, j)
                !iszero(u) && !iszero(v) || continue
                jump[e] = atan(norm(cross(u, v)), -dot(u, v))
            end
        end
    end
    if count > 1
        fill!(radial, NaN)
        radius = 0.0
    end
    unsampled = BitVector([spanning[e] && two_strips(E, pl, e) for e in eachindex(spanning)])
    return (; radial, radius, spanning, unsampled, elliptic, arcs, simple, jump, profile, uncertainty, backed)
end
