# Work in a common dyadic unit within each hinge. L = 2rs clears
# denominators for the two tangent-ball radii r and s. For a face
# with radius r, |n ⋅ v| ≤ b(v)/L. If the measurement uncertainty
# reaches the radius, use the whole range of a unit vector instead.
function normal_limit(v, r, s, error)
    2error >= r && return 2r*s*sum(abs, v)
    return s * (dot(v,v) + 4error*(r-error))
end

# Chord distance on the unit sphere. All reported endpoints are
# multiples of 2^-52. Work at twice that precision for the cosine.
# A bound arbitrarily close to zero is rounded out, never down.
function chord_ceiling(cosine)
    d = 2*((big(1)<<104)-cosine)
    iszero(d) && return BigInt(0)
    return isqrt(d-1)+1
end

# Both displacement errors include the same unknown corner. Apply
# opposite tangent-ball signs to the two neighbors and add. This
# cancels the component of the corner error along the unknown normal.
function projection_limits(u,v,a,b,r,s,error)
    uu,vv,uv = dot(u,u),dot(v,v),dot(u,v)
    c = if error==0 || 2error>=r
        nothing
    else
        # Round ||u+v||/r up on a fixed relative grid. Using an absolute
        # integer unit here would make the result depend on translation.
        scale = Int64(1)<<52
        z = (uu+vv+2uv)<<104
        h = iszero(z) ? BigInt(0) : 1+isqrt((z-1) ÷ r^2)
        s*((uu+vv+4error*r)*scale + 2error*r*h)
    end
    return projection_box(uu,vv,uv,a,b,c)
end

function projection_box(uu,vv,uv,a,b,c)
    e = a^2*vv + b^2*uu + 2a*b*abs(uv)
    # The in-panel component perpendicular to the common side has
    # numerator |uu*Y - uv*X| on this same feasible polygon.
    ybound = uu*b + abs(uv)*a
    isnothing(c) && return (e,0,ybound,nothing)
    scale = Int64(1)<<52
    x,y = a*scale,b*scale
    c >= x+y && return (e,0,ybound,c)
    # Intersect the rectangle with |X-Y| ≤ c. Opposite vertices
    # give the same quadratic. Retain the common power of two.
    best = ybound = BigInt(0)
    for (X,Y) in ((x,y),(x,x+c),(x,x-c),(y+c,y),(y-c,y))
        if abs(X)<=x && abs(Y)<=y && abs(X-Y)<=c
            best = max(best,vv*X^2 + uu*Y^2 - 2uv*X*Y)
            ybound = max(ybound,abs(uu*Y-uv*X))
        end
    end
    return best,104,ybound,c
end

function clipped_projection(u,v,a,b,r,s,error)
    e,shift,_ = projection_limits(u,v,a,b,r,s,error)
    return e,shift
end

# Ceiling of sqrt(n/d) without rounding either integer.
root_ceiling(n,d) = iszero(n) ? BigInt(0) : 1+isqrt((n-1) ÷ d)

function corner_components(u,v,a,b,area2,L,r,s,error)
    e,shift,y,pair = projection_limits(u,v,a,b,r,s,error)
    d = (area2*L^2)<<shift
    coslo = isqrt((max(d-e,0)<<208) ÷ d)
    yhi = root_ceiling(y^2<<104,d*dot(u,u))
    return chord_ceiling(coslo),coslo>>52,yhi,pair
end

chord_allowance(u,v,a,b,area2,L,r,s,error) =
    first(corner_components(u,v,a,b,area2,L,r,s,error))

# Both faces use the same true edge q, with norm(u-q) <= 2*error.
# Let D be the length of the difference w of the two unit normals,
# and rho = (r+s)/L. The two tangent bounds imply
# |w.q| <= rho*norm(q)^2. Thus q is outside the two open balls
# centered at +/-w/(2rho) with radius D/(2rho).
# If D > 4*error*rho, shrink the radius by 2*error for u:
# |w.u| <= rho*(uu-4*error^2)+2*error*D. With K an upper bound
# on the component of w perpendicular to u, square and rearrange:
# D <= 2*error*rho + sqrt(uu*(rho^2 + K^2/(uu-4*error^2))).
# For smaller D the right side is already large enough.
function shared_upper(uu,r,s,L,error,K2)
    rest = uu-4error^2
    rest <= 0 && return big(1)<<53
    a = r+s
    term = uu * (((rest*a^2)<<104) + K2*L^2)
    return cld((2error*a)<<52,L) + root_ceiling(term,rest*L^2)
end

# All three chords start at the same uncertain corner. For chord v
# the true chord is v + q - p, where |p|, |q| <= e. A unit normal n
# of a patch of radius r must satisfy |v + q - p - r*n| >= r.
# Removing q and squaring gives
#   n⋅(v - p) <= e + (|v|² - 2v⋅p)/(2r).
# Add the opposite inequality for w on a patch of radius s. The
# unknown n⋅p cancels. The same argument for -n bounds
#   2rs |n⋅(v - w)| <= 4ers + s|v|² + r|w|² + 2e |sv + rw|.
# Use this only for e below both radii. Round the last length up.
function paired_limit(v,w,r,s,e)
    d = s*v + r*w
    # Round |v/r + w/s| on a dimensionless grid so that changing
    # the common integer unit cannot change a comparison.
    step = root_ceiling(dot(d,d)<<104,(r*s)^2)
    return ((4*e*r*s + s*dot(v,v) + r*dot(w,w)) << 52) + 2*e*r*s*step
end

# Orientation cuts introduce new vertices on the planes m⋅n=0.
# On either plane a sign choice orients n for the other panel.
# Thus the entire section matters, even at a right angle. The
# chords span space, so the section is bounded. In that plane,
# solve each pair of active slab equations and test every slab.
function section_inside(m,slabs,scale)
    for h in 2:length(slabs)
        v,y = slabs[h]
        a = cross(v,m)
        for k in 1:h-1
            u,x = slabs[k]
            d = dot(a,u)
            iszero(d) && continue
            b = cross(m,u)
            # One sign of x suffices by central symmetry. For a
            # feasible vertex n=t/(scale*d), contact is allowed.
            for t in (x*a+y*b,x*a-y*b)
                dot(t,t) < (scale*d)^2 && continue
                all(s->abs(dot(s[1],t))<=s[2]*abs(d),slabs) && return false
            end
        end
    end
    return true
end

# A vector in this plane equals its own in-panel projection.
# The original two slabs often bound that projection below one.
function plane_inside(m,u,v,a,b,L,slabs,scale)
    e = a^2*dot(v,v) + b^2*dot(u,u) + 2a*b*abs(dot(u,v))
    return e < dot(m,m)*L^2 || section_inside(m,slabs,scale)
end

# One of the two vector signs satisfies both orientation constraints
# exactly when the projections have the same sign or one is zero.
opposite_signs(t,left,right) = dot(t,left)*dot(t,right)<0

# X,Y,Z are scaled dot products with the three independent chords.
# At X=a the remaining constraints cut a rectangle by |Y-Z|<=d.
# Every vertex of this cut lies on at least one rectangle side.
# A convex squared norm takes its maximum at one of these vertices.
function blocked_face(i,j,k,a,b,c,p,q,d,limit,left,right)
    y0,y1 = max(-b,a-p),min(b,a+p)
    z0,z1 = max(-c,a-q),min(c,a+q)
    (y0>y1 || z0>z1) && return true
    x = a*i
    function inside(y,z)
        t = x + y*j + z*k
        return dot(t,t)<limit || opposite_signs(t,left,right)
    end
    for y in (y0,y1)
        lo,hi = max(z0,y-d),min(z1,y+d)
        lo<=hi && !(inside(y,lo) && inside(y,hi)) && return false
    end
    for z in (z0,z1)
        lo,hi = max(y0,z-d),min(y1,z+d)
        lo<=hi && !(inside(lo,z) && inside(hi,z)) && return false
    end
    return true
end

# X,Y,Z are the dot products with u,v,w, multiplied by L=2rs.
# If the chords span space, the inverse map uses the three cross
# products below, divided by L times the determinant.
function excludes_normal(u,v,w,left,right,r,s,a,b,c,L,p,q,error)
    det = dot(left,w)
    iszero(det) && return false
    limit = (L*det)^2
    # Along X=0, Y=Z the differences also fit: the u-v bound
    # is at least b, the u-w bound at least c, even for mixed radii.
    # A point on or beyond the unit sphere precludes exclusion.
    t = left+right
    min(b,c)^2*dot(t,t) >= limit && !opposite_signs(t,left,right) && return false

    i,j,k = cross(v,w),right,left
    x,y,z = a*i,b*j,c*k
    box = (x+y+z,x+y-z,x-y+z,x-y-z)
    all(h -> dot(h,h)<limit,box) && return true
    if isnothing(p) || isnothing(q)
        X,Y,Z = a,b,c
        scale = L
        p,q,d = X+Y,X+Z,Y+Z
    else
        # Both radii apply to the shared chord u.
        if r != s
            p = min(p,paired_limit(u,v,s,r,error))
            q = min(q,paired_limit(u,w,r,s,error))
        end
        d = paired_limit(v,w,r,s,error)
        X,Y,Z = a<<52,b<<52,c<<52
        scale = L<<52
    end
    slabs = [(u,X),(v,Y),(w,Z)]
    p<X+Y && push!(slabs,(u-v,p))
    q<X+Z && push!(slabs,(u-w,q))
    d<Y+Z && push!(slabs,(v-w,d))
    if length(slabs)==3
        all(h -> dot(h,h)<limit || opposite_signs(h,left,right),box) || return false
    else
        # A common translation of X,Y,Z leaves all differences
        # unchanged. Every vertex before the orientation cuts is
        # therefore on a box face. Use the positive half by symmetry.
        bound = limit<<104
        blocked_face(i,j,k,X,Y,Z,p,q,d,bound,left,right) || return false
        blocked_face(j,i,k,Y,X,Z,p,d,q,bound,left,right) || return false
        blocked_face(k,i,j,Z,X,Y,q,d,p,bound,left,right) || return false
    end
    return plane_inside(left,u,v,a,b,L,slabs,scale) &&
           plane_inside(right,u,w,a,c,L,slabs,scale)
end

function panel_chords(left,right)
    f,g = dot(left,left),dot(right,right)
    # Round the signed panel cosine down, also for reflex folds.
    h = dot(left,right)
    top, bottom = h^2 << 208, f*g
    lo = h >= 0 ? isqrt(top ÷ bottom) : -1-isqrt((top-1) ÷ bottom)
    hi = h > 0 ? 1+isqrt((top-1) ÷ bottom) : -isqrt(top ÷ bottom)
    near = isqrt(2*((big(1)<<104)-hi))
    far = chord_ceiling(lo)
    return near,far
end

# Chords in units of 2^-52. For the sum or difference of the
# half-angles, the new chord is (sqrt(A) ± sqrt(B))/M, M=2^53.
# Saturate the sum at a semicircle. A comparison with an integer
# square is exact after rounding 2sqrt(AB) up in both formulas.
function half_angle_terms(a,b)
    x,y = a^2,b^2
    m2 = big(1)<<106
    A,B = x*(m2-y),y*(m2-x)
    return A+B,root_ceiling(4*A*B,1)
end

function arc_add(a,b)
    iszero(a) && return b
    iszero(b) && return a
    a^2+b^2 >= big(1)<<106 && return big(1)<<53
    u,v = half_angle_terms(a,b)
    return root_ceiling(u+v,big(1)<<106)
end

function arc_sub(a,b)
    a<=b && return BigInt(0)
    iszero(b) && return a
    u,v = half_angle_terms(a,b)
    return isqrt(u-v)>>53
end

# Project onto the plane perpendicular to the measured edge.
# With coordinates z along the panel normal and y across it,
# tan(angle) = |y|/z. The direction is immaterial at zero length.
# A bound on the axial coordinate gives a lower bound on length.
function projected_cap(z,y,a,d)
    c = iszero(z) ? BigInt(0) : isqrt((z^2<<208) ÷ (z^2+y^2))
    t = isqrt((max(d-a^2,0)<<104) ÷ d)
    return chord_ceiling(c),max(z,t)
end

function normal_bounds(u, v, w, r, s, error)
    L = 2r*s
    a = normal_limit(u, r, s, error)
    b = normal_limit(u, s, r, error)
    c = normal_limit(v, r, s, error)
    d = normal_limit(w, s, r, error)
    left, right = cross(u,v), cross(w,u)
    f, g = dot(left,left), dot(right,right)
    c1,z1,y1,p = corner_components(u,v,a,c,f,L,r,s,error)
    c2,z2,y2,q = corner_components(u,w,b,d,g,L,s,r,error)
    blocked = excludes_normal(u,v,w,left,right,r,s,min(a,b),c,d,L,p,q,error)
    blocked = blocked || opposing_caps(v,w,r,s,error,left,right)
    cost = arc_add(c1,c2)
    near,far = panel_chords(left,right)
    lower = arc_sub(near,cost)
    upper = arc_add(far,cost)

    # Project along the difference of the two panel normals.
    # The transverse terms enter with the cosine of half the turn.
    transverse = y1+y2
    bisector = root_ceiling((big(1)<<106)-near^2,1)
    lower = max(lower,(near*(z1+z2)-bisector*transverse)>>53)

    uu = dot(u,u)
    h,t = projected_cap(z1,y1,a,uu*L^2)
    k,l = projected_cap(z2,y2,b,uu*L^2)
    turn = arc_add(h,k)
    # For projected lengths x,y and direction chord C, the squared
    # distance is (x-y)^2+xy*C^2 >= (x+y)^2*C^2/4. It is separately
    # convex, so for the upper bound test the corners of [T,1]^2.
    lower = max(lower,((t+l)*arc_sub(near,turn))>>53)
    T = min(t,l)
    one = big(1)<<52
    D2 = arc_add(far,turn)^2
    K2 = max(D2,(one-T)^2+cld(T*D2,one))
    # Keep the Cartesian estimate when the projected cap is wide.
    K2 = min(K2,(one-min(z1,z2))^2 + (far+transverse)^2)
    upper = min(upper,shared_upper(uu,r,s,L,error,K2))
    return blocked, ldexp(Float64(lower),-52), ldexp(Float64(upper),-52)
end

function exact_limit(x, name)
    x isa Real && !(x isa Bool) ||
        throw(ArgumentError("$name must be a real number"))
    y = input_float(x)
    isfinite(y) && (x isa Rational ? Rational{BigInt}(y) == x : y == x) ||
        throw(ArgumentError("$name must be finite and exactly representable in Float64"))
    return y
end

include("normal_groups.jl")

# Around a closed vertex the sequence of physical unit normals
# returns to the first normal. Each chord is at most the sum of
# the others, and at least any other chord minus the sum of the
# remaining ones. A proven seam fixes both endpoint gaps to zero.
function close_normal_fans!(decision, lower, upper, excluded, panels, minimum, pairs, X, radii, tol)
    links = [Tuple{Int,Int}[] for _ in panels.vertex]
    closed = trues(length(links))
    joined = falses(length(links))
    for (e,(i,j)) in enumerate(panels.edges)
        if panels.kind[e] in (:crease,:seam)
            push!(links[i],(e,1))
            push!(links[j],(e,2))
            if decision[e]===:seam
                joined[i] = joined[j] = true
            end
        else
            closed[i] = closed[j] = false
        end
    end
    # Distances from normal_bounds are multiples of 2^-52.
    # Even the largest indexable fan fits in an Int128 sum.
    units(x) = Int128(ldexp(x,52))
    gap(u) = ldexp(Float64(u),-52)
    waiting = closed .| joined
    pending = findall(waiting)
    function revisit(i)
        if (closed[i] || joined[i]) && !waiting[i]
            push!(pending,i)
            waiting[i] = true
        end
    end
    # A crease must meet the supplied minimum at one or both ends.
    # If one end cannot reach it, transfer that condition to the
    # other. Round downward on the common grid used by the fans.
    floor_gap = ldexp(floor(ldexp(minimum,52)),-52)
    function apply_minimum(e)
        for k in 1:2
            if upper[e][3-k] < minimum && lower[e][k] < floor_gap
                lower[e] = Base.setindex(lower[e],floor_gap,k)
                revisit(panels.edges[e][k])
            end
        end
    end
    for e in eachindex(decision)
        decision[e] === :crease && apply_minimum(e)
    end
    while !isempty(pending)
        i = pop!(pending)
        waiting[i] = false
        fan = links[i]
        isempty(fan) && continue
        if joined[i]
            joined_normals!(decision,lower,upper,excluded,panels,i,fan,pairs,X,radii,tol)
            joined[i] = false
        end
        if closed[i]
            total = sum(t->units(upper[t[1]][t[2]]),fan)
            for (e,k) in fan
                bound = total - units(upper[e][k])
                if bound < units(upper[e][k])
                    upper[e] = Base.setindex(upper[e],gap(bound),k)
                    total = 2bound
                    break
                end
            end
            strongest = maximum(t->units(lower[t[1]][t[2]]) + units(upper[t[1]][t[2]]),fan)
        end
        for (e,k) in fan
            high = units(upper[e][k])
            low = units(lower[e][k])
            closed[i] && (low = max(low,strongest - (total - high)))
            if high < low || (iszero(high) && excluded[e][k])
                throw(ArgumentError("incompatible normal bounds in the fan at vertex $i"))
            end
            lower[e] = Base.setindex(lower[e],gap(low),k)
        end
        for (e,k) in fan
            decision[e] === :seam && continue
            must = decision[e]===:crease || any(excluded[e]) || max(lower[e]...)>0
            if max(upper[e]...) < minimum
                must && throw(ArgumentError("incompatible minimum jump on side $(panels.edges[e])"))
                decision[e] = :seam
                upper[e] = (0.,0.)
                for j in panels.edges[e]
                    joined[j] = true
                    revisit(j)
                end
            elseif must
                decision[e] = :crease
                apply_minimum(e)
            end
        end
    end
end


"""
    bounded_edges(points, triangles; radius, position_error=0, minimum_jump=0, design=())
    bounded_edges(analysis::MeshAnalysis; radius, position_error=0, minimum_jump=0, design=())

Bound physical changes of normal on regular two-face sides. Supply a
positive tangent-ball radius, either common or one per triangle. All
bounds must be finite and exactly representable in Float64.

Use only when these assumptions hold.

* Incidence after exact coordinate merging matches the design. Each
  measured vertex is within Euclidean distance `position_error` of its
  true position, including the error from conversion to Float64.
* At each true triangle corner, the two open tangent balls of the given
  radius on that patch exclude the other two true corners. Orient the
  physical normal to agree with the corresponding measured triangle
  (nonnegative dot product) in a consistent local orientation.
* A seam has matching normals at both endpoints. Each physical crease
  has a normal jump of at least `minimum_jump` at one or both endpoints.
  A jump is the Euclidean distance of two unit normals, between 0 and 2.
  With zero as the lower limit the method never infers a new seam.

In addition to the maps, kinds and turns of [`facet_edges`](@ref), the
result contains `decision` and pairs of bounds `lower` and `upper`, in
endpoint order. `excluded` flags endpoints where the local sample
constraints exclude any common oriented normal. Other tests may detect
a crease too. A failed test leaves possibilities open. It does not
construct a surface. At a boundary, junction, degenerate or overlapping
side the bounds are NaN and both flags are false. The decision there
stays `:undecided` unless the caller supplies a design label.

Optional `design` entries of the form `(i,j) => :seam` or
`(i,j) => :crease` are independent facts about the same physical
sides. Declarations must agree on any exactly collinear overlap of
positive length in the measured coordinates, including a proper
subdivision. They constrain the endpoint jumps and can resolve more sides
around a vertex. Detected contradictions throw `ArgumentError`. The caller
must establish the assumptions even if no contradiction is found.

These conditional statements do not depend on wavelength. Use
[`analyze_edges`](@ref) for automatic estimates and ray choices.
"""
function bounded_edges(points, triangles; radius, position_error=0, minimum_jump=0, design=())
    X,F = check_mesh(points,triangles)
    return bounded_sides(X,panel_incidence(X,F),radius,position_error,minimum_jump,design)
end

function bounded_edges(a::MeshAnalysis; radius, position_error=0, minimum_jump=0, design=())
    standard_subnormals()
    t = a.panels
    p = FacetEdges(copy(t.edges),copy(t.kind),copy(t.turn),copy(t.sides),copy(t.vertex))
    return bounded_sides(a.points,p,radius,position_error,minimum_jump,design)
end

function bounded_sides(X,p,radius,position_error,minimum_jump,design)
    decisions = fill(:undecided,length(p.edges))
    if design !== ()
        add_labels!(decisions,p,design,false)
        # A long segment and its subdivisions may have different
        # indices. Compare only declared side labels in the original
        # coordinates, just as for a completed drawing.
        if :crease in decisions && :seam in decisions
            known=findall(!=(:undecided),decisions)
            check_source_labels(X,p.edges[known],decisions[known])
        end
    end
    return bound_labels!(decisions,X,p,radius,position_error,minimum_jump)
end

function bound_labels!(decision,X,p,radius,position_error,minimum_jump)
    standard_subnormals()
    tol = exact_limit(position_error, "position_error")
    minimum = exact_limit(minimum_jump, "minimum_jump")
    tol >= 0 || throw(ArgumentError("position_error must be nonnegative"))
    0 <= minimum <= 2 || throw(ArgumentError("minimum_jump must be between zero and two"))
    radii = if radius isa AbstractVector
        length(radius)==length(p.sides) || throw(ArgumentError("supply one radius per triangle"))
        Float64[exact_limit(r, "radius") for r in radius]
    else
        fill(exact_limit(radius, "radius"),length(p.sides))
    end
    all(>(0),radii) || throw(ArgumentError("radius must be positive"))
    n = length(p.edges)
    excluded = fill((false,false),n)
    lower = fill((NaN,NaN),n)
    upper = copy(lower)
    pairs = fill((0,0),n)
    for (f,t) in enumerate(p.sides), k in 1:3
        e = t[k]
        iszero(e) && continue
        p.kind[e] in (:crease,:seam) || continue
        # The next side shares exactly one endpoint on each regular
        # triangle. Use the original side map, even on loose meshes.
        i,j = p.edges[e]
        a,b = p.edges[t[next_side(k)]]
        v = a==i || a==j ? b : a
        g,w = pairs[e]
        if g == 0
            pairs[e] = (f,v)
            continue
        end
        pairs[e] = (g,f)
        a,b,c,d,scale = integer_frame(X[i],X[j],X[w],X[v],Vec3(radii[g],radii[f],tol))
        ex,lo,hi = normal_bounds(b-a,c-a,d-a,scale...)
        ey,ly,hy = normal_bounds(a-b,c-b,d-b,scale...)
        excluded[e] = (ex,ey)
        lower[e] = (lo,ly)
        upper[e] = (hi,hy)
        crease = decision[e]===:crease || ex || ey || max(lo,ly)>0
        seam = decision[e]===:seam || max(hi,hy) < minimum
        crease && seam && throw(ArgumentError("the bounds contradict each other at side ($i,$j)"))
        decision[e] = crease ? :crease : seam ? :seam : :undecided
        seam && (upper[e] = (0.,0.))
    end
    close_normal_fans!(decision,lower,upper,excluded,p,minimum,pairs,X,radii,tol)
    return (; p.edges,p.kind,p.turn,p.sides,p.vertex,decision,excluded,lower,upper)
end
