# The slab |v ⋅ n| ≤ b gives two points ±v/b in the polar hull.
# Use a separate exact denominator for each point. This lets even
# widely different panel sizes share one calculation.
const NormalSlab = SVector{4,BigInt}

slab_direction(a) = SVector(a[1],a[2],a[3])
chord_side(f, a::NormalSlab) = dot(f.normal,slab_direction(a))-f.offset*a[4]

function chord_face(X::Vector{NormalSlab}, indices)
    a,b,c = (X[i] for i in indices)
    u,v,w = slab_direction(a),slab_direction(b),slab_direction(c)
    # Multiply the plane equation through by all three denominators.
    vw = cross(v,w)
    normal = a[4]*vw + b[4]*cross(w,u) + c[4]*cross(u,v)
    return ChordFace(indices,normal,dot(u,vw),Int[])
end

function excludes_joint!(sites,trial)
    m = length(sites)
    m >= 3 || return false
    # A directly checked witness avoids a hull on many smooth fans.
    # The sign chosen for each panel in the sum is immaterial to the
    # proof. Test the candidate against every slab with exact integers.
    length2 = dot(trial,trial)
    if length2>0 && all(a -> dot(trial,slab_direction(a))^2 <= length2*a[4]^2,sites)
        return false
    end
    u = slab_direction(sites[1])
    j = findfirst(a->!iszero(cross(u,slab_direction(a))),sites)
    isnothing(j) && return false
    # A face normal is often already a witness. This check also
    # handles every rank-deficient set without adding artificial sites.
    v = cross(u,slab_direction(sites[j]))
    d = dot(v,v)
    k = findfirst(a->dot(v,slab_direction(a))^2 > d*a[4]^2,sites)
    isnothing(k) && return false
    for i in 1:m
        a = sites[i]
        push!(sites,NormalSlab(-a[1],-a[2],-a[3],a[4]))
    end
    faces = chord_hull!(sites,(1,m+1,j,k))
    # A unit normal is impossible exactly when the polar hull contains
    # the closed unit ball strictly inside. Equality permits contact.
    return all(f->f.offset>0 && f.offset^2>dot(f.normal,f.normal),faces)
end

function joint_blocked(X,i,p,faces,radii,tol)
    samples = Vec3[X[i]]
    for f in faces
        2tol >= radii[f] && continue
        # The side opposite i gives the neighbors even on a boundary.
        e = only(e for e in p.sides[f] if !(i in p.edges[e]))
        j,k = p.edges[e]
        push!(samples,X[j],X[k],Vec3(radii[f],tol,0.))
    end
    length(samples)>4 || return false
    points = integer_coordinates(samples)
    sites = NormalSlab[]
    function add(v,b)
        dot(v,v)>b^2 && push!(sites,NormalSlab(v[1],v[2],v[3],b))
    end
    trial = zero(first(points))
    for j in 2:3:length(points)
        u,v = points[j]-points[1],points[j+1]-points[1]
        R,D = points[j+2][1],points[j+2][2]
        normal = cross(u,v)
        trial += dot(normal,trial)<0 ? -normal : normal
        x,y = normal_limit(u,R,1,D),normal_limit(v,R,1,D)
        add(2R*u,x)
        add(2R*v,y)
        iszero(D) && continue
        # The same opposite-sign corner constraint as projection_limits.
        # Its right side is rounded upward, not to the nearest integer.
        scale = Int64(1)<<52
        z = root_ceiling(dot(u+v,u+v)<<104,R^2)
        w = (dot(u,u)+dot(v,v)+4D*R)*scale + 2D*R*z
        w < (x+y)*scale && add((2R*scale)*(u-v),w)
    end
    return excludes_joint!(sites,trial)
end

# Follow one regular seam beyond each face of the hinge. Orient
# consecutive panels by traversing their common spoke in opposite
# directions, even when the triangles arrive with different windings.
function next_spoke(p,f,i,e)
    other = only(h for h in p.sides[f] if h!=e && i in p.edges[h])
    a,b = p.edges[other]
    return other,a==i ? b : a
end

# A cap stores an oriented axis and an outward bound on chord
# distance, in units of 2^-52. Both chords have the same origin.
function face_cap(u,v,r,error)
    axis = cross(u,v)
    a = normal_limit(u,r,1,error)
    b = normal_limit(v,r,1,error)
    cost = chord_allowance(u,v,a,b,dot(axis,axis),2r,r,1,error)
    return (;axis,cost)
end

# Across a seam, the two outer spokes constrain one normal.
# They can belong to patches of different radii. Their cross
# product specifies an axis but does not specify its orientation.
function outer_cap(u,v,r,s,error,left,right,axis=cross(u,v))
    f = dot(axis,axis)
    iszero(f) && return false,nothing
    a = normal_limit(u,r,s,error)
    b = normal_limit(v,s,r,error)
    c = 0<2error<min(r,s) ? paired_limit(u,v,r,s,error) : nothing
    e,shift,_,_ = projection_box(dot(u,u),dot(v,v),dot(u,v),a,b,c)
    d = (f*(2r*s)^2)<<shift
    e<d || return false,nothing
    # The sine squared of the cap half-angle is at most e/d.
    # A real panel normal strictly above this sine in absolute
    # projection separates the two caps. Equality leaves both open.
    direction = 0
    for m in (left,right)
        h = dot(m,axis)
        h^2*d>e*f*dot(m,m) || continue
        side = h>0 ? 1 : -1
        direction == -side && return true,nothing
        direction = side
    end
    iszero(direction) && return false,nothing
    cost = chord_ceiling(isqrt(((d-e)<<208) ÷ d))
    return false,(;axis=direction>0 ? axis : -axis,cost)
end

# An isolated hinge has no neighboring target to check its seam.
# Test both measured face orientations under the common-normal
# hypothesis even when the unoriented projection slabs intersect.
function opposing_caps(v,w,r,s,error,left,right)
    axis = cross(v,w)
    dot(left,axis)*dot(right,axis)<0 || return false
    return first(outer_cap(v,w,r,s,error,left,right,axis))
end

function hinge_caps(X,p,i,e,face,decision,pairs,radii,tol)
    j = first(p.edges[e])==i ? last(p.edges[e]) : first(p.edges[e])
    h,k = next_spoke(p,face,i,e)
    if decision[h]!==:seam || !(p.kind[h] in (:seam,:crease))
        a,b,c,t = integer_frame(X[i],X[j],X[k],Vec3(radii[face],tol,0.))
        return (face_cap(b-a,c-a,t[1],t[2]),)
    end
    a,b = pairs[h]
    g = a==face ? b : a
    _,l = next_spoke(p,g,i,h)
    A,B,C,D,scale = integer_frame(X[i],X[j],X[k],X[l],Vec3(radii[face],radii[g],tol))
    u,v,w = B-A,C-A,D-A
    r,s,error = scale
    left = face_cap(u,v,r,error)
    right = face_cap(v,w,s,error)
    conflict,outer = outer_cap(u,w,r,s,error,left.axis,right.axis)
    conflict && throw(ArgumentError("inconsistent seam orientations at vertex $i"))
    return (left,right,outer)
end

# A real edge can be flanked by two skinny triangles that tell
# little about the normal on either patch. Across verified seams
# intersect the bounds from all pairs of adjacent caps. Each
# group starts with the target spoke, so reverse the second axis.
function bound_across_seams!(lower,upper,decision,p,i,e,k,pairs,X,radii,tol)
    f,g = pairs[e]
    a = hinge_caps(X,p,i,e,f,decision,pairs,radii,tol)
    b = hinge_caps(X,p,i,e,g,decision,pairs,radii,tol)
    lo,hi = lower[e][k],upper[e][k]
    for x in a, y in b
        (isnothing(x) || isnothing(y)) && continue
        cost = arc_add(x.cost,y.cost)
        cost>=(Int64(1)<<53) && continue
        near,far = panel_chords(x.axis,-y.axis)
        lo = max(lo,ldexp(Float64(arc_sub(near,cost)),-52))
        hi = min(hi,ldexp(Float64(arc_add(far,cost)),-52))
    end
    lower[e] = Base.setindex(lower[e],lo,k)
    upper[e] = Base.setindex(upper[e],hi,k)
end

# Join faces only through regular seam sides incident on this vertex.
# A shared vertex alone says nothing about the equality of normals.
function joined_normals!(decision,lower,upper,excluded,p,i,fan,pairs,X,radii,tol)
    parent = Dict{Int,Int}()
    function root(f)
        while f != parent[f]
            parent[f] = parent[parent[f]]
            f = parent[f]
        end
        return f
    end
    for (e,_) in fan
        a,b = pairs[e]
        get!(parent,a,a)
        get!(parent,b,b)
        decision[e] === :seam && (parent[root(a)] = root(b))
    end
    groups = Dict{Int,Vector{Int}}()
    for f in keys(parent)
        push!(get!(groups,root(f),Int[]),f)
    end
    for group in values(groups)
        length(group)>1 || continue
        length(group)==2 && iszero(tol) && continue
        joint_blocked(X,i,p,group,radii,tol) &&
            throw(ArgumentError("no common normal for the seams at vertex $i"))
    end
    for (e,k) in fan
        a,b = root.(pairs[e])
        if a==b
            # The two normals must agree, even if the only path
            # joins them the other way around a ring. Keep any
            # incompatible lower bound for the fan check.
            length(groups[a])>2 &&
                bound_across_seams!(lower,upper,decision,p,i,e,k,pairs,X,radii,tol)
            upper[e] = Base.setindex(upper[e],0.,k)
        elseif length(groups[a])+length(groups[b])>2
            bound_across_seams!(lower,upper,decision,p,i,e,k,pairs,X,radii,tol)
            excluded[e][k] && continue
            union_faces = Iterators.flatten((groups[a],groups[b]))
            if joint_blocked(X,i,p,union_faces,radii,tol)
                excluded[e] = Base.setindex(excluded[e],true,k)
            end
        end
    end
end
