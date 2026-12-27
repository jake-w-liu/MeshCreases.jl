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
