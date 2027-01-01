# A necessary condition for a crease sampled along a sequence of interior
# sides. All dot products use exact directions in the stored coordinates.
module ChainModels
using LinearAlgebra, StaticArrays
using ..MeshCreases: integer_frame, FacetEdges, unite!, find_root, input_float,
                     panel_incidence, has_span

const Dir = SVector{3,BigInt}
const GRID = big(1)<<56

# On [0,π/2] the Taylor polynomial through the negative x^22 term
# lies below the cosine. Round down once more to a dyadic grid.
function lower_cosine(x,description)
    x isa Real && !(x isa Bool) && isfinite(x) && x>=0 ||
        throw(ArgumentError("$description must be a finite angle in [0, π/2]"))
    t = input_float(x)
    t<=pi/2 ||
        throw(ArgumentError("$description must be a finite angle in [0, π/2]"))
    # Treat the input as a rounded angular limit. One step outward
    # includes a right angle entered as pi/2. Preserve exact zero.
    !iszero(x) && (t=nextfloat(t))
    u = -Rational{BigInt}(t)^2
    term = value = one(u)
    for k in 1:11
        term *= u/((2k-1)*(2k))
        value += term
    end
    return max(0,fld(GRID*numerator(value),denominator(value)))
end

function limits(max_tilt,max_turn)
    b = lower_cosine(max_tilt,"maximum panel tilt")
    c = lower_cosine(max_turn,"maximum projected turn")
    scale = GRID^2
    # Outward chords p,q at the vertex. Their normalized dot product
    # is at most (1-b²) - c b², in units with b,c between zero and one.
    return (;tilt=b^2,sine=scale-b^2,turn=scale-c^2,
             threshold=scale*GRID-b^2*(GRID+c))
end

function direction(p,q)
    a,b=integer_frame(p,q)
    v=b-a
    return v .÷ gcd(v...)
end

function separated(m,w,area,d,box)
    # Some axis in this normal cap must project w=p×q to a scalar
    # no greater in magnitude than sin(max_turn)*|p|*|q|.
    z = dot(m,w)^2
    n = dot(m,m)
    X = box.tilt*z
    Y = box.sine*(n*area-z)
    Z = box.turn*n*d
    delta = X-Y-Z
    return delta>0 && delta^2>4*Y*Z
end

function meets(p,q,left,right,box)
    d = dot(p,p)*dot(q,q)
    a = dot(p,q)*GRID^3
    t = box.threshold
    if t<0
        (a>=0 || a^2<t^2*d) && return false
    elseif a>0 && a^2>t^2*d
        return false
    end
    w = cross(p,q)
    area = dot(w,w)
    iszero(area) && return true
    for normals in (left,right), m in normals
        separated(m,w,area,d,box) && return false
    end
    return true
end

# A duplicate or collapsed triangle can hide a continuation.
# Use unique nondegenerate faces for the walk. Still withhold the
# test on a side whose original incidence is irregular.
function lengths(X,panels::FacetEdges,box)
    special = (:overlap,:degenerate,:junction)
    any(in(special),panels.kind) || return walks(X,panels,box)
    faces = NTuple{3,Int}[]
    used = Set{NTuple{3,Int}}()
    for sides in panels.sides
        any(iszero,sides) && continue
        key = Tuple(sort(SVector(sides)))
        key in used && continue
        push!(used,key)
        a,b = panels.edges[sides[1]]
        u,v = panels.edges[sides[2]]
        c = u==a || u==b ? v : u
        has_span(X[a],X[b],X[c]) && push!(faces,(a,b,c))
    end
    clean = panel_incidence(X,faces)
    upper = Dict(zip(clean.edges,walks(X,clean,box)))
    return [k in (:crease,:seam) ? upper[e] : 0 for (e,k) in zip(panels.edges,panels.kind)]
end

# A very large fan can have quadratically many candidate turns.
# Admit every continuation except immediate backtracking there.
# Each incoming state then has every outgoing state except one
# as a successor. Only the last two removals can free any state.
const FAN_LIMIT = 128

function finish_fan!(queue,degree,span,slot,fan,popped,remaining)
    if remaining==1
        j = only(k for k in fan if !popped[slot(k)])
        span[slot(-j)] = 1+maximum(span[slot(k)] for k in fan if k!=j)
        degree[slot(-j)] = 0
        push!(queue,-j)
    elseif remaining==0
        best = argmax(k->span[slot(k)],fan)
        other = maximum(span[slot(k)] for k in fan if k!=best)
        for j in fan
            s = slot(-j)
            degree[s]==0 && continue
            span[s] = 1+(j==best ? other : span[slot(best)])
            degree[s] = 0
            push!(queue,-j)
        end
    end
end

# A directed side is encoded by its positive or negative index. At
# a vertex both incident directions point away from that vertex.
# Build only the incident list. Visiting it again as terminal sides
# are removed avoids storing a quadratic number of transitions.
function walks(X,panels::FacetEdges,box)
    edges = panels.edges
    n = length(edges)
    regular = map(k->k===:crease || k===:seam,panels.kind)
    result = zeros(Int,n)
    !any(regular) && return result
    at = [Int[] for _ in X]
    dirs = Vector{Dir}(undef,n)
    left = Vector{Dir}(undef,n)
    right = similar(left)
    for (i,(a,b)) in enumerate(edges)
        regular[i] || continue
        push!(at[a],i)
        push!(at[b],-i)
        dirs[i] = direction(X[a],X[b])
    end
    seen = falses(n)
    for tri in panels.sides
        any(j->j>0 && regular[j],tri) || continue
        i,j,k = tri
        # Each regular side belongs to exactly two nondegenerate
        # triangles, whose other sides need not be regular.
        a,b = edges[i]
        u,v = edges[j]
        c = u==a || u==b ? v : u
        normal = cross(direction(X[a],X[b]),direction(X[a],X[c]))
        normal = normal .÷ gcd(normal...)
        for e in tri
            regular[e] || continue
            if seen[e]
                right[e] = normal
            else
                left[e] = normal
                seen[e] = true
            end
        end
    end
    slot(i) = i>0 ? i : n-i
    outward(i) = i>0 ? dirs[i] : -dirs[-i]
    normals(i) = (left[abs(i)],right[abs(i)])
    compatible(i,j) = meets(outward(i),outward(j),normals(i),normals(j),box)

    # Count continuations after traversing i. Backtracking along i
    # is forbidden. A zero count makes this side a terminal state.
    degree = zeros(Int,2n)
    span = ones(Int,2n)
    queue = Int[]
    parent = collect(1:n)
    pending = zeros(Int,length(at))
    popped = falses(2n)
    for (v,fan) in enumerate(at)
        if length(fan)>FAN_LIMIT
            pending[v] = length(fan)
            for i in fan
                unite!(parent,abs(first(fan)),abs(i))
                degree[slot(-i)] = 1
            end
            continue
        end
        for k in eachindex(fan)
            i = fan[k]
            for l in 1:k-1
                j = fan[l]
                compatible(i,j) || continue
                unite!(parent,abs(i),abs(j))
                degree[slot(-i)] += 1
                degree[slot(-j)] += 1
            end
        end
        for i in fan
            degree[slot(-i)]==0 && push!(queue,-i)
        end
    end
    while !isempty(queue)
        i = pop!(queue)
        v = edges[abs(i)][i>0 ? 1 : 2]
        if length(at[v])>FAN_LIMIT
            popped[slot(i)] = true
            pending[v] -= 1
            finish_fan!(queue,degree,span,slot,at[v],popped,pending[v])
            continue
        end
        for j in at[v]
            i==j && continue
            s = slot(-j)
            degree[s]>0 && compatible(i,j) || continue
            span[s] = max(span[s],1+span[slot(i)])
            degree[s] -= 1
            degree[s]==0 && push!(queue,-j)
        end
    end
    # The remaining states lead to cycles. An actual chain uses
    # each side at most once in its own transition component.
    sizes = zeros(Int,n)
    for i in eachindex(edges)
        sizes[find_root(parent,i)] += 1
    end
    for i in eachindex(edges)
        regular[i] || continue
        cap = sizes[find_root(parent,i)]
        result[i] = degree[i]+degree[i+n]>0 ? cap : min(cap,span[i]+span[i+n]-1)
    end
    return result
end
end


"""
    chain_rays(analysis::MeshAnalysis, wavelength; minimum_sides, max_turn, max_tilt)

Filter uncertain rays when a design specifies how its interior folds are
sampled. Every fold under consideration must follow at least
`minimum_sides` distinct whole interior mesh sides. After projection
onto a plane its turn at each vertex is at most `max_turn`. The normal
of each incident panel makes an unsigned angle at most `max_tilt` with
the plane normal. Give both angles in radians between zero and π/2.

The result contains `edges` in the order of [`decide`](@ref), an upper
bound `upper` on the number of sides in a compatible chain, a Boolean
`removed` mask, the retained `ray` mask and its stitched `segments`.
Zero in `upper` means the side is outside the test. A large value gives
no assurance that a chain exists. The bound allows different projection
planes at different turns and walks that revisit a side. At vertices
with over 128 regular interior sides, it allows every turn except
immediate backtracking. Duplicate and degenerate faces can mask
continuations, so the walk omits those faces. Sides with irregular
original incidence stay outside the filter.

Only guesses on undecided regular interior sides can be removed. The
method never adds rays or assigns physical labels. Use [`ray_segments`](@ref)
for the default choices. A real short crease or a tightly turning fold
can lose a ray if the design assumptions fail.
"""
function chain_rays(analysis::MeshAnalysis,wavelength::Real;minimum_sides,max_turn,max_tilt)
    standard_subnormals()
    minimum_sides isa Integer && !(minimum_sides isa Bool) && minimum_sides>0 ||
        throw(ArgumentError("minimum_sides must be a positive integer"))
    box = ChainModels.limits(max_tilt,max_turn)
    result = assembly_estimates(analysis,wavelength)
    upper = ChainModels.lengths(analysis.points,analysis.panels,box)
    removed = falses(length(upper))
    for i in eachindex(upper)
        0<upper[i]<minimum_sides && result.ray[i] || continue
        result.decision[i]===:undecided || continue
        result.reason[i] in (:weak,:facets,:errors,:hidden) || continue
        analysis.support[i] in (:crease,:seam) || continue
        haskey(analysis.rims,i) && continue
        removed[i] = true
        result.ray[i] = false
    end
    # Automatic segmentation needs the fold choice before exposed
    # pieces are added. It consumes that choice on each split rim.
    segments = selected_segments(analysis,copy(result.ray);automatic=true)
    expose_rims!(analysis,result)
    return (;edges=result.edges,upper,removed,ray=result.ray,segments)
end
