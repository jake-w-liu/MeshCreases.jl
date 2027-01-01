# A smooth graph through short-wave samples, including isolated pairs.
# In a unit-radius chart, require a common Lipschitz bound of 1/16
# over the disk, including chords crossing a concavity of its border.
const GRAPH_SLOPE = 1/16

# For a border vertex and a nonincident segment, the projected
# distance squared minus (height difference / slope)^2 is
# A(1-t)^2 + 2Bt(1-t) + Ct^2. Near a short side, use a margin
# proportional to the chord length. The mixed term interpolates
# these margins linearly over the entire segment.
function segment_slope(u,v,slope=GRAPH_SLOPE)
    q(a,b) = dot(project(a),project(b))-(a[3]/slope)*(b[3]/slope)
    margin(p) = TIE*clamp(norm(p),TIE,1.)
    h,k = margin(u),margin(v)
    a,c = q(u,u)-h,q(v,v)-k
    return a>0 && c>0 && q(u,v)-(h+k)/2 > -sqrt(a*c)
end

function graph_slope(m,X,slope=GRAPH_SLOPE)
    for tri in m.facets
        w = area_vector(X,tri)
        norm(project(w))/slope+TIE < abs(w[3]) || return false
    end
    # It suffices to test a vertex against a segment. For two
    # segments move in parameter space with projected difference
    # on a fixed ray. Its length and the signed height difference
    # are affine, so the two ends of the interval suffice. Parallel
    # segments admit a direction with constant projected difference.
    rim = m.edges[findall(p -> iszero(p[2]),m.neighbors)]
    border = BitSet()
    for (i,j) in rim
        push!(border,i,j)
    end
    for (i,j) in rim, k in border
        (k==i || k==j) && continue
        segment_slope(X[i]-X[k],X[j]-X[k],slope) || return false
    end
    return true
end

# The ordinary search stops at the smallest pair separation.
# For paired corrections use the smallest second-neighbor distance.
# An upper bound is the longest projected edge of any one triangle.
# The nine adjacent cells contain all pairs closer than the starting
# width. At each end the larger of a new distance and the nearest
# prior distance gives a triple. The half-width guard bounds cell
# occupancy in either search, including a crowded reentrant border.
function projected_spacing(m,X; paired=false)
    distance(p,q) = norm(project(p-q))
    edge(e) = distance(X[e[1]],X[e[2]])
    longest(f) = max(edge((f[1],f[2])),edge((f[2],f[3])),edge((f[3],f[1])))
    h = paired ? minimum(longest,m.facets) : minimum(edge,m.edges)
    h>4TIE || return 0.
    bound = h
    closest = paired ? fill(Inf,length(X)) : Float64[]
    boxes = Dict{NTuple{2,Int},Vector{Int}}()
    for (i,p) in enumerate(X)
        a,b = floor(Int,p[1]/h),floor(Int,p[2]/h)
        for u in a-1:a+1, v in b-1:b+1
            ids = get(boxes,(u,v),nothing)
            isnothing(ids) && continue
            for j in ids
                d = distance(p,X[j])
                if paired
                    bound = min(bound,max(d,min(closest[i],closest[j])))
                    closest[i] = min(closest[i],d)
                    closest[j] = min(closest[j],d)
                else
                    bound = min(bound,d)
                end
                bound>h/2 || return 0.
            end
        end
        push!(get!(() -> Int[],boxes,(a,b)),i)
    end
    return bound-2TIE
end

# A barycentric subdivision can put two samples arbitrarily close
# on one plane. On such a patch the convolution can preserve both
# heights directly. Group equal planes in the working mesh before
# rotation. A small nonzero determinant still splits the group.
function plane_labels(m)
    q = integer_coordinates(m.points)
    planes = Dict{SVector{4,BigInt},Int}()
    ids = Int[]
    for (i,j,k) in m.facets
        n = cross(q[j]-q[i],q[k]-q[i])
        g = gcd(n...)
        iszero(g) && return nothing
        n = n .÷ (n[findfirst(!iszero,n)]<0 ? -g : g)
        plane = SVector(n[1],n[2],n[3],dot(n,q[i]))
        push!(ids,get!(planes,plane,length(planes)+1))
    end
    return ids
end

# All points belong to the triangulated disk. For a nonincident
# triangle the closest point lies on an edge, even on a concave rim.
function projected_distance(p,X,tri)
    function side(i,j)
        v,w = project(X[i])-p,project(X[j]-X[i])
        t = clamp(-dot(v,w)/dot(w,w),0.,1.)
        return norm(v+t*w)
    end
    a,b,c = tri
    return min(side(a,b),side(b,c),side(c,a))
end

# Use one tree for two searches. A zero label asks for the nearest
# other sample. A positive label skips every triangle on that plane.
function patch_distance(tree,order,groups,j,X,F,ids,i,p,label,best)
    label>0 && groups[j]==label && return best
    node = tree[j]
    lo,hi = project(node.box.lo),project(node.box.hi)
    norm(p-clamp.(p,lo,hi))>best+TIE && return best
    if iszero(node.left)
        for w in node.lo:node.hi
            f = order[w]
            if iszero(label)
                for k in F[f]
                    k==i || (best = min(best,norm(project(X[k])-p)))
                end
            elseif ids[f]!=label
                i in F[f] && return 0.
                best = min(best,projected_distance(p,X,F[f]))
            end
        end
    else
        for child in (node.left,node.right)
            best = patch_distance(tree,order,groups,child,X,F,ids,i,p,label,best)
            best==0 && break
        end
    end
    return best
end

# Let d be the distance to the nearest other sample and g the
# distance to a triangle on another plane. If d <= wavelength,
# require g > 3 wavelengths and extend that plane on the disk of
# radius R = wavelength/2. For centers at distance s >= 3(r+t),
# (s+r+t)/2 <= s-r-t. Hence a half-slope sheet and these disks
# of radii r,t in {0,R} together obey the full slope bound.
# At smaller s the planes agree. The even kernel preserves any
# affine height at the center, so only isolated samples need bumps.
function patch_spacing(m,X,prior)
    ids = plane_labels(m)
    isnothing(ids) && return prior
    maximum(ids)==1 && return Inf
    F = m.facets
    owner = zeros(Int,length(X))
    for (f,tri) in enumerate(F), i in tri
        owner[i] = ids[f]
    end
    any(iszero,owner) && return prior
    order = collect(eachindex(F))
    boxes = [panel_box(X,t,0.) for t in F]
    tree = BoxNode[]
    root = split_boxes!(tree,boxes,order,1,length(F))
    groups = zeros(Int,length(tree))
    for (j,v) in enumerate(tree)
        if iszero(v.left)
            key = ids[order[v.lo]]
            all(w -> ids[order[w]]==key,v.lo:v.hi) && (groups[j] = key)
        elseif groups[v.left]==groups[v.right]
            groups[j] = groups[v.left]
        end
    end
    distance(i,id) = patch_distance(tree,order,groups,root,X,F,ids,i,project(X[i]),id,Inf)
    d = [distance(i,0) for i in eachindex(X)]
    width = Inf
    for i in sortperm(d)
        d[i]>=width && break
        width = min(width,max(d[i],distance(i,owner[i])/3))
        width<=prior+2TIE && return prior
    end
    return max(prior,width-2TIE)
end

function graph_spacing(m,X,radius,jets=tangent_data(m,X))
    graph_slope(m,X) || return 0.
    prior = projected_spacing(m,X)
    graph_slope(m,X,GRAPH_SLOPE/2) || return radius*prior
    # When each vertex has at most one neighbor inside three
    # wavelengths, an isolated close pair may share one correction.
    # A linear polynomial times the radial bump restores both
    # heights without dividing the absolute error by the spacing.
    # At slope 1/48 the same public bounds apply (see the manual).
    if graph_slope(m,X,GRAPH_SLOPE/3)
        prior = max(prior,projected_spacing(m,X;paired=true)/3)
    end
    # Tangent data can resolve a whole cluster. The convex
    # envelope construction in the manual bounds the distance
    # from the sheet everywhere, including long triangles.
    # K = 1/(2w) in chart coordinates, with J = 1/32.
    if !isnothing(jets) && jets.largest+TIE < GRAPH_SLOPE/2
        prior = max(prior,0.5/jets.k-2TIE)
    end
    return radius*patch_spacing(m,X,prior)
end

# Extend the height by the infimum of cones with slope L. Convolve
# with 4/π (1-r²)₊³ at radius R = wavelength / 2. The unit kernel
# has mean radius 128/315 and directional derivative L¹ norm
# 256/(35π). Restore each vertex height with a disjoint radial
# bump (1-r²)₊³. Its slope and Hessian bounds are 2 and 6.
function convolution(E,wave,spacing)
    wave<spacing || return nothing
    mean_radius = 128/315
    slope = GRAPH_SLOPE*(1+2mean_radius)
    slope+TIE < tan(min(pi/4,E.settings.steepest_turn/2)) || return nothing
    height = GRAPH_SLOPE*mean_radius
    principal = 2GRAPH_SLOPE*(256/(35pi)+6mean_radius)
    combined = sqrt(2.)*principal
    near = height+TIE < E.settings.tolerance/ALLOWANCE
    return (;height,principal,combined,
            directional = near && principal+TIE < 1/ALLOWANCE,
            automatic = near && combined+TIE < 1/ALLOWANCE)
end

# Fit a quadratic plus an absolute distance on both sides of a row.
# Leave the row out. A resolved jump and a compatible mean height on
# that row dispute a seam. These are sensitivity checks, not confidence
# statements. The surface coordinates can carry correlated errors.
function held_jump(X,line)
    center = sum(i -> project(X[i]),line)/length(line)
    m = sum(line) do i
        u = project(X[i])-center
        u*u'
    end
    eig = eigen(Symmetric(Matrix(m)))
    eig.values[2]>TIE && eig.values[1]<sin(.05)^2*eig.values[2] || return false
    n = SVector{2,Float64}(eig.vectors[:,1])
    t = [dot(n,project(p)-center) for p in X]
    keep = trues(length(X))
    keep[line] .= false
    # Count samples on each side. Test rank on the pooled design.
    band = maximum(i -> abs(t[i]),line)+TIE
    min(count(>(band),t),count(<(-band),t))>=6 || return false
    x,y,z = ntuple(k -> [p[k] for p in X],3)
    A = hcat(ones(length(X)),x,y,x.*x,x.*y,y.*y,abs.(t))
    f = regression(A[keep,:],z[keep],2)
    isnothing(f) && return false
    sigma = f.resid/sqrt(count(keep)-7)
    # With A = Q R diag(d), the norm of the last row of the
    # pseudoinverse is 1/abs(R[end,end]*d[end]).
    gain = inv(abs(f.R[end,end]*f.d[end]))
    abs(f.coef[end])>4sigma*gain+TIE || return false
    mean = vec(sum(A[line,:];dims=1))/length(line)
    w = LowerTriangular(f.R')\(mean./f.d)
    # Include the held samples as well as the fitted prediction.
    shift = dot(mean,f.coef)-sum(i -> z[i],line)/length(line)
    return abs(shift)<2hypot(norm(w),inv(sqrt(length(line))))*sigma+TIE
end

# The local and profile methods have no assembly fit to disambiguate
# a bend on a long row. Look for a coherent residual on a sheet
# with at least one supported row (possibly the tested row itself)
# or a jump in the fit to samples off the row.
function track_evidence!(disputed,E,X,topology,rows,local_fit)
    links(line) = [topology.index[minmax(a,b)] for (a,b) in zip(line,Iterators.drop(line,1))]
    turned(k) = !E.flat[k] || abs(E.mesh.turns[k])>TIE
    # A single diagonal may be the only sample of a crease.
    # It need not continue in a row. On a sheet with a smooth
    # alternative the measured turn still admits a faceted fold.
    disturbed = BitSet(k for k in eachindex(E.mesh.edges) if is_inner(E.mesh,k) && turned(k))
    active = Vector{Int}[]
    for line in rows
        ids = links(line)
        any(turned,ids) || continue
        union!(disturbed,ids)
        local_fit && any(k -> turned(k) && residual_jump(E,k),ids) && push!(active,line)
    end
    supported = any(active) do line
        ids = links(line)
        2count(k -> fitted_fold(E,k),ids)>=length(ids)
    end
    # When the fits exceed the work budget, withhold marks on
    # all active rows without choosing a new ray.
    budget = length(active)<=div(1<<20,length(X))
    for line in active
        ids = links(line)
        # A second fold can dominate a fit over the full sheet.
        # Compare the net jump with the sum of the magnitudes instead.
        jump = sum(k -> E.excess[k],ids)
        mass = sum(k -> abs(E.excess[k]),ids)
        consistent = supported && abs(jump)>2mass/3+length(ids)*TIE &&
            2count(k -> turned(k) && residual_jump(E,k),ids)>=length(ids)
        (consistent || !budget || held_jump(X,line)) && union!(disputed,ids)
    end
    return disturbed
end

function review_tracks!(s,E,wave,data)
    fit = convolution(E,wave,data.spacing)
    smooth = !isnothing(fit) && fit.automatic
    withdraw!(s,E,data,smooth;tracks=true)
    return nothing
end
