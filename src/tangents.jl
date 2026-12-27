# In the frame of the edge the two endpoints are (0, ±1/2, 0).
# A quadratic graph containing both has exactly four coefficients:
# z = a x + b x² + c x y + d (y²-1/4). The normal at the middle of
# the section depends on a, not on the spacing of the first two rows.
const SectionRow = SVector{4,Float64}
const SectionGram = SMatrix{4,4,Float64,16}
struct SectionBuffer
    faces::Vector{Int}
    vertices::Vector{Int}
    rows::Vector{SectionRow}
    heights::Vector{Float64}
end
SectionBuffer() = SectionBuffer(Int[], Int[], SectionRow[], Float64[])

function section_fit(buffer, m, normals, e, seed, u, v, n, center, width, noise)
    faces, ids = empty!(buffer.faces), empty!(buffer.vertices)
    rows, heights = empty!(buffer.rows), empty!(buffer.heights)
    a,b = m.edges[e]
    side = side_of(m,seed,e)
    opposite = m.facets[seed][next_side(next_side(side))]
    direction = sign(dot(m.points[opposite]-center,v))
    iszero(direction) && return nothing
    push!(faces, seed)
    weight = zero(SectionGram)
    rhs = zero(SectionRow)
    head = last = 1
    while head <= length(faces)
        f = faces[head]
        head += 1
        for i in m.facets[f]
            (i == a || i == b || i in ids) && continue
            p = (m.points[i]-center)/width
            x, y = dot(p,v),dot(p,u)
            (x*direction < -noise || abs(y)>4 || abs(x)>4) && continue
            push!(ids, i)
            r = SectionRow(x,x*x,x*y,y*y-0.25)
            h = dot(p,n)
            push!(rows,r)
            push!(heights,h)
            weight += r*r'
            rhs += h*r
        end
        for edge in m.facet_edges[f]
            edge == e && continue
            j = other_facet(m,edge,f)
            j > 0 && !(j in faces) && dot(normals[j],n)>0.5 || continue
            all(k -> dot(m.points[k]-center,v)*direction >= -noise*width, m.facets[j]) || continue
            push!(faces,j)
        end
        # Keep whole rings around the seed. Taking the first few
        # facets of a ring can make the fit depend on a rotation.
        if head > last
            length(faces) > 24 && break
            last = length(faces)
        end
    end
    length(rows) >= 7 || return nothing
    # A thin strip can constrain a slope plus a curvature without
    # constraining either separately. Reject these near-singular fits.
    min_diag = minimum(diag(weight))
    min_diag > 0 && det(weight) > 1e-7*prod(diag(weight)) || return nothing
    M = inv(weight)
    maximum(abs,M)*maximum(abs,weight) <= 1e6 || return nothing
    coeff = M*rhs
    worst = noise
    gain = zero(SectionRow)
    for i in eachindex(rows)
        worst = max(worst, abs(heights[i]-dot(coeff,rows[i])))
        gain += abs.(M*rows[i])
    end
    # A bounded height perturbation changes each fitted coefficient
    # by at most that perturbation times the row sum of the left inverse.
    # The observed residual only estimates that perturbation.
    return coeff, worst*gain, endpoint_check(buffer,noise)
end

# Independently fit both endpoint heights *without* prescribing either.
# Project the samples on the edge out of this fit. On a hidden fold the
# two continuations can meet beside a very convincing sampled jump.
function endpoint_check(buffer, noise)
    z = buffer.heights
    rows = buffer.rows
    gram = zero(SMatrix{6,6,Float64,36})
    rhs = zero(SVector{6,Float64})
    count = 0
    function row6(r)
        # The sign of y is needed even at x=0. Samples on the whole
        # line are excluded, so recover y from xy / x.
        return SVector(r[1],r[2],r[3],r[4],1.0,r[3]/r[1])
    end
    for i in eachindex(rows)
        r = rows[i]
        abs(r[1]) > max(1e-7,8noise) || continue
        q = row6(r)
        gram += q*q'
        rhs += z[i]*q
        count += 1
    end
    count >= 9 || return Inf
    all(>(0),diag(gram)) && det(gram) > 1e-9*prod(diag(gram)) || return Inf
    invG = inv(gram)
    maximum(abs,invG)*maximum(abs,gram) <= 1e7 || return Inf
    x = invG*rhs
    error = noise
    gain = 0.0
    for i in eachindex(rows)
        r = rows[i]
        abs(r[1]) > max(1e-7,8noise) || continue
        q = row6(r)
        error = max(error,abs(z[i]-dot(x,q)))
        a = invG*q
        gain += abs(a[5])+0.5abs(a[6])
    end
    return abs(x[5])+0.5abs(x[6])+gain*error
end

function section_jump(buf,m,normals,e,noise)
    f,g = m.neighbors[e]
    g>0 && dot(normals[f],normals[g])>0 || return nothing
    a,b = m.edges[e]
    p,q = m.points[a],m.points[b]
    width = norm(p-q)
    u = (q-p)/width
    n = normalize(normals[f]+normals[g])
    v = cross(n,u)
    center = (p+q)/2
    left = section_fit(buf,m,normals,e,f,u,v,n,center,width,noise/width)
    isnothing(left) && return nothing
    right = section_fit(buf,m,normals,e,g,u,v,n,center,width,noise/width)
    isnothing(right) && return nothing
    A,da,ha = left
    B,db,hb = right
    # Independent sections must predict the same axial arc before
    # their cross-edge derivatives can be compared.
    err = da+db
    abs(A[4]-B[4]) <= 2err[4] || return nothing
    uncertainty = err[1]+0.5err[3]
    jump = atan(abs(A[1]-B[1]),1+A[1]*B[1])
    variation = 0.5abs(A[3]-B[3])
    return (;jump, uncertainty, variation, offset=max(ha,hb))
end

# Both estimates use the same coordinate chart. The transverse length
# is the mean height of the two triangles, bounded by the chord length
# within a factor of two. Stop if the normals cannot define one graph.
function ridge_frame(E,e,rings)
    m = E.mesh
    is_inner(m,e) || return nothing
    f,g = m.neighbors[e]
    a,b = m.edges[e]
    p,q = m.points[a],m.points[b]
    center = (p+q)/2
    width = norm(p-q)
    depth = (height_over(m,f,e)+height_over(m,g,e))/2
    h = clamp(depth,width/2,2width)
    u = (q-p)/width
    normal(j) = normalize(area_vector(m.points,m.facets[j]))
    dot(normal(f),normal(g)) > TIE || return nothing
    n = normalize(normal(f)+normal(g))
    v = cross(n,u)
    ids = Int[]
    faces = [f,g]
    first = 1
    # Collect complete rings. A partial ring can depend on vertex order.
    for _ in 1:rings
        last = length(faces)
        for i in first:last
            j = faces[i]
            for k in m.facets[j]
                k in ids || push!(ids,k)
            end
            for l in m.facet_edges[j]
                other = other_facet(m,l,j)
                other>0 && !(other in faces) && dot(normal(other),n)>0.5+TIE && push!(faces,other)
            end
        end
        first = last+1
        last>512 && return nothing
    end
    return (;ids,center,u,v,n,width,h)
end

# Include points on the sampling boundary consistently after rotation.
in_stencil(x,y) = 0.5-TIE <= abs(x) <= 4+TIE && abs(y) <= 3+TIE

# Fit the samples on both sides of the edge, holding out the edge and
# its near continuations. In a frame along the edge a cubic describes
# the common background. A term in |x| represents a slope jump. Its
# magnitude may change along the edge and the ridge may curve through
# the two endpoints. Neither endpoint height enters the fit.
function ridge_check(E,e)
    frame = ridge_frame(E,e,7)
    isnothing(frame) && return :unresolved
    ids,center,u,v,n,width,h = frame
    m = E.mesh
    # x runs across the ridge and y along the edge. The two endpoints
    # would lie at x=0 and y=±1/2. Exclude the entire central strip.
    A = Matrix{Float64}(undef,length(ids),13)
    z = Vector{Float64}(undef,length(ids))
    count = left = 0
    for k in ids
        d = m.points[k]-center
        x,y = dot(d,v)/h,dot(d,u)/width
        in_stencil(x,y) || continue
        left += x<0
        count += 1
        A[count,:] .= (1.,x,y,x*x,x*y,y*y-.25,x^3,x*x*y,x*y*y,y^3-.25y,abs(x),abs(x)*y,sign(x)*(y*y-.25))
        z[count] = dot(d,n)/h
    end
    count >= 18 && min(left,count-left) >= 7 || return :unresolved
    B = A[1:count,:]
    w = z[1:count]
    all(isfinite,w) || return :unresolved
    S = try
        svd(B)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return :unresolved
    end
    S.S[end] >= 1e-6*S.S[1] || return :unresolved
    G = S.V*Diagonal(inv.(S.S))*S.U'
    c = G*w
    residual = B*c-w
    unc = maximum(abs,residual)
    noise = E.resolution/h
    # In the chosen basis only the constant and the y coefficient affect
    # the two endpoint heights. The absolute row sums bound the effect
    # of the coordinate noise in the fitted normal direction.
    offset = abs(c[1])+0.5abs(c[3])
    gain = sum(abs,G[1,:])+0.5sum(abs,G[3,:])
    # Compare the signed angle between the cross-edge slopes at both
    # ends. Only the |x| terms give different slopes on the two sides.
    function jump(y)
        mean = c[2]+y*c[5]+0.25c[9]
        half = c[11]+y*c[12]
        return atan(mean-half)-atan(mean+half)
    end
    angle = abs(E.excess[e])
    skew = maximum(y -> abs(jump(y)-E.excess[e]), (-0.5,0.5))
    allowance = E.settings.straight * angle
    if max(offset+gain*noise,unc) <= allowance && skew <= angle/4
        return :aligned
    end
    # An extrapolation beyond the candidate line is evidence against
    # the trace only when both the position and the jump disagree.
    if offset > allowance+gain*max(noise,unc) && skew > angle/4
        return :offset
    end
    return :unresolved
end
