# Recover planar cycles between two supporting rims. All vertices have
# to belong to a cap or a cycle. Each band must consist of a single
# strip of quadrilaterals, with either diagonal in each cell.
function loft_rows(E,planes,tol)
    m=E.mesh
    pairs=SurfaceModels.cap_pairs(E,planes,tol)
    length(pairs)==1 || return nothing
    A,B=only(pairs)
    n=length(A.cycle)
    n==length(B.cycle) && n>=6 || return nothing
    X=m.points
    h=dot(B.center-A.center,A.axis)
    h>400tol || return nothing
    labels=zeros(Int,length(X))
    between=Int[]
    for (f,ids) in enumerate(m.facets)
        planes.byface[f] in (A.face,B.face) && continue
        for k in ids
            if labels[k]==0
                labels[k]=-1
                push!(between,k)
            end
        end
    end
    r,left=divrem(length(between),n)
    r>=5 && left==0 || return nothing
    height(i)=dot(X[i]-A.center,A.axis)
    sort!(between;by=height)
    z=zeros(r)
    for l in 1:r
        ids=view(between,(l-1)*n+1:l*n)
        z[l]=sum(height,ids)/n
        l>1 && z[l]-z[l-1]<=100tol && return nothing
        all(i->abs(height(i)-z[l])<=tol,ids) || return nothing
        labels[ids].=l
    end
    all(i->labels[i]==1,A.cycle) && all(i->labels[i]==r,B.cycle) || return nothing
    cycles=[NTuple{2,Int}[] for j in 1:r]
    bridges=[Int[] for _ in X]
    for (e,(i,j)) in enumerate(m.edges)
        # A cap can be triangulated directly between rim samples.
        # Its interior chords do not belong to the ring.
        f,g=m.neighbors[e]
        g>0 && planes.byface[f]==planes.byface[g] &&
            planes.byface[f] in (A.face,B.face) && continue
        a,b=labels[i],labels[j]
        min(a,b)==0 && continue
        if a==b
            push!(cycles[a],(i,j))
        elseif abs(a-b)==1
            push!(bridges[a<b ? i : j],a<b ? j : i)
        else
            return nothing
        end
    end
    rings=SurfaceModels.simplecycle.(cycles)
    all(row->length(row)==n,rings) || return nothing
    for row in rings
        c=sum(i->X[i],row)/n
        area=sum(k->cross(X[row[k]]-c,X[row[mod1(k+1,n)]]-c),1:n)
        # Moving each sample by tol changes twice the signed area by
        # at most 2tol times the local perimeter plus n*tol^2.
        perimeter=sum(k->norm(X[row[k]]-X[row[mod1(k+1,n)]]),1:n)
        abs(dot(A.axis,area))>tol*(2perimeter+n*tol) || return nothing
        dot(A.axis,area)<0 && reverse!(row)
    end
    for l in 2:r
        p,q=rings[l-1],rings[l]
        all(i->1<=length(bridges[i])<=3,p) || return nothing
        sum(i->length(bridges[i]),p)==2n || return nothing
        # Two registrations can exist when all diagonals lean the same
        # way. Require a unique choice from the distances between rows.
        best,second,offset=Inf,Inf,0
        for j in bridges[p[1]]
            d=findfirst(==(j),q)
            isnothing(d) && return nothing
            at(k)=q[mod1(k+d-1,n)]
            all(k->at(k) in bridges[p[k]],1:n) || continue
            all(k->all(j->j in (at(k-1),at(k),at(k+1)),bridges[p[k]]),1:n) || continue
            all(k->xor(at(k+1) in bridges[p[k]], at(k) in bridges[p[mod1(k+1,n)]]),1:n) || continue
            dist=sqrt(sum(k->sum(abs2,X[p[k]]-X[at(k)]),1:n)/n)
            if dist<best
                best,second,offset=dist,best,d-1
            else
                second=min(dist,second)
            end
        end
        isfinite(best) && second>best+8tol || return nothing
        rings[l]=circshift(q,-offset)
    end
    return (;rings,labels,z,axis=A.axis,caps=(A.face,B.face))
end

# A quadratic trajectory plus a hinge has a constant second divided
# difference except at one station. Identify that station from the
# whole matrix of trajectories, then verify *all* the samples.
function loft_hinge(s,Y,tol)
    r=length(s)
    A=hcat(ones(r),s,s.^2)
    sv=svdvals(A)
    sv[end]>1e-4sv[1] || return nothing
    C=A\Y
    fits(B)=size(Y,2)==1 ? maximum(abs,B)<=tol : loft_residual(B)<=tol
    fits(A*C-Y) && return (;k=0,C)
    D=diff(Y;dims=1)./diff(s)
    B=diff(D;dims=1)./(s[3:end]-s[1:end-2])
    B .-= sum(B;dims=1)/(r-2)
    score=[norm(b) for b in eachrow(B)]
    i=argmax(score)
    k=i+1
    4<=k<=r-3 && all(j->j==i || score[j]<score[i]/2,eachindex(score)) || return nothing
    L=hcat(A,max.(0.0,s.-s[k]))
    sv=svdvals(L)
    sv[end]>1e-4sv[1] || return nothing
    C=L\Y
    fits(L*C-Y) || return nothing
    return (;k,C)
end

# Check every vertex, including in the smooth model. One displaced
# sample cannot be averaged away by making the section denser.
function loft_residual(B)
    return maximum(norm(Vec3(B[i,j],B[i,j+1],B[i,j+2]))
                   for i in axes(B,1), j in 1:3:size(B,2))
end

# A fixed linear distortion of a rotation has the form cos(t)I+sin(t)J
# with J^2=-I. Estimate J from the sum of the traceless increments.
# Reject a registration unless every centered section follows this
# one motion and the square root of its area has a single fitted law.
function loft_twist(E,rows,s,Y,tol)
    length(s)>=7 || return nothing
    X=E.mesh.points
    origin(row)=sum(i->X[i],row)/length(row)
    row=first(rows.rings)
    c=origin(row)
    x=X[argmax(i->norm(X[i]-c),row)]-c
    u=normalize(SurfaceModels.project(x,rows.axis))
    v=cross(rows.axis,u)
    xy(x)=Vec2(dot(x,u),dot(x,v))
    P=map(rows.rings) do ring
        center=origin(ring)
        [xy(X[i]-center) for i in ring]
    end
    U=P[1]
    radius=maximum(norm,U)
    G=sum(x->x*x',U)
    det(G)>1e-6*tr(G)^2 || return nothing
    H=[sum(p*q' for (p,q) in zip(V,U))*inv(G) for V in P]
    all(A->det(A)>0,H) || return nothing
    q=sqrt.(det.(H))
    minimum(q)>1e-3maximum(q) || return nothing
    M=H./q
    steps=[M[i+1]*inv(M[i]) for i in 1:length(s)-1]
    J=sum(A->A-(tr(A)/2)*I,steps)
    det(J)>1e-6*max(1.,norm(J)^2) || return nothing
    J/=sqrt(det(J))
    angles=[atan(-tr(J*A),tr(A)) for A in steps]
    maximum(abs,angles)<E.settings.steepest_turn || return nothing
    ω=sum(angles)
    fit=loft_hinge(s,reshape(q,:,1),tol/radius)
    isnothing(fit) && return nothing
    k,C=fit
    # A sampled positive scale could still cross zero between rows.
    hinge=k>0 ? s[k] : 1.0
    jump=k>0 ? C[4] : 0.0
    scale(t)=C[1]+C[2]*t+C[3]*t^2+jump*max(0.,t-hinge)
    # At any angle, a rotated chord d is [d Jd] times a unit vector.
    # Bound its length above by the Frobenius norm and below by the
    # determinant divided by that norm. This keeps the direction of
    # each chord even in a very eccentric section.
    wedge(a,b)=a[1]*b[2]-a[2]*b[1]
    floor,perimeter,area=0.,0.,0.
    for i in eachindex(U)
        j=mod1(i+1,length(U))
        d=U[j]-U[i]
        e=J*d
        upper=hypot(norm(d),norm(e))
        lower=abs(wedge(d,e))/upper
        lower>0 || return nothing
        floor=max(floor,2tol/lower)
        perimeter+=upper
        area+=wedge(U[i],U[j])
    end
    # The rotation has determinant one. For scale r the signed area
    # scales by r^2 and the perimeter is bounded by r*perimeter.
    area=abs(area)
    area>0 || return nothing
    floor=max(floor,tol*(perimeter+hypot(perimeter,sqrt(length(U)*area)))/area)
    if C[3]>0
        for (lo,hi,d) in ((0.,hinge,C[2]),(hinge,1.,C[2]+jump))
            scale(clamp(-d/(2C[3]),lo,hi))>floor || return nothing
        end
    end
    r=scale.(s)
    minimum(r)>floor || return nothing
    a,b=r.*cos.(ω.*s),r.*sin.(ω.*s)
    for j in eachindex(P)
        T=a[j]*I+b[j]*J
        all(i->norm(P[j][i]-T*U[i])<=2tol,eachindex(U)) || return nothing
    end
    # Translation need not coincide with the centroid of the sampled
    # polygon. Fit the quadratic shift and oscillation together.
    B=hcat(ones(length(s)),s,s.^2,a,b)
    sv=svdvals(B)
    sv[end]>1e-6sv[1] || return nothing
    # Fit only the common motion to the centers. Allowing each
    # vertex an independent drift can make the computed slopes
    # inconsistent with the chord and area bounds above.
    center_columns=reduce(hcat,origin.(rows.rings))
    D=repeat(B\center_columns',1,length(U))
    for (i,p) in enumerate(U)
        q=J*p
        D[4,3i-2:3i].+=p[1]*u+p[2]*v
        D[5,3i-2:3i].+=q[1]*u+q[2]*v
    end
    loft_residual(B*D-Y)<=tol || return nothing
    k==0 && return (;k,left=Float64[],jump=Float64[])
    co,si=cos(ω*s[k]),sin(ω*s[k])
    w=co*D[4,:]+si*D[5,:]
    left=D[2,:]+2s[k]*D[3,:]+(C[2]+2s[k]*C[3])*w+ω*(a[k]*D[5,:]-b[k]*D[4,:])
    return (;k,left,jump=C[4]*w)
end

# Distinct samples on every ring do not exclude a collapse between
# rings. Bound the projection of each fitted chord on its mid-interval
# direction. Its exact minimum occurs at an end or a quadratic vertex.
function separated_chords(s,C,k,tol)
    n=size(C,2)÷3
    for i in 1:n
        a,b=3i,3*mod1(i+1,n)
        diff(j)=Vec3(ntuple(h->C[j,a-3+h]-C[j,b-3+h],3))
        x,y,z=diff(1),diff(2),diff(3)
        for l in 1:length(s)-1
            if l==k
                jump=diff(4)
                x-=s[k]*jump
                y+=jump
            end
            lo,hi=s[l],s[l+1]
            mid=(lo+hi)/2
            u=x+mid*(y+mid*z)
            w=norm(u)
            w>2tol || return false
            u/=w
            p,q,r=dot(x,u),dot(y,u),dot(z,u)
            val(t)=p+t*(q+t*r)
            min(val(lo),val(hi))>2tol || return false
            r>0 && val(clamp(-q/(2r),lo,hi))<=2tol && return false
        end
    end
    return true
end

# A quartic lies in the convex hull of its Bernstein coefficients.
# Bisect with de Casteljau if the hull straddles zero. At sqrt(eps)
# interval width the second-order interpolation gap is at roundoff.
function positive_loft_area(A,width=1.)
    minimum(A)>0 && return true
    a,b,c,d,e=A
    min(a,e)>0 && width>sqrt(eps()) || return false
    p,q,r,s=(a+b)/2,(b+c)/2,(c+d)/2,(d+e)/2
    u,v,w=(p+q)/2,(q+r)/2,(r+s)/2
    x,y=(u+v)/2,(v+w)/2
    mid=(x+y)/2
    return positive_loft_area(SVector(a,p,u,x,mid),width/2) &&
           positive_loft_area(SVector(mid,y,w,s,e),width/2)
end

# All chords can remain distinct as a ring flattens to a line.
# On each interval the fitted vertices are quadratic Bezier curves.
# Their cross products give the quartic for twice the signed area.
# Elevate the quadratic perimeter bound to the same degree.
function oriented_loft(s,C,k,axis,tol)
    n=size(C,2)÷3
    area(p,q)=dot(axis,cross(p,q))
    direction=1.
    for l in 1:length(s)-1
        lo,hi=s[l],s[l+1]
        function controls(i)
            # Translate by the first trajectory before taking products.
            coeff(j)=Vec3(ntuple(h->C[j,3i-3+h]-C[j,h],3))
            a,b,c=coeff(1),coeff(2),coeff(3)
            if k>0 && l>=k
                jump=coeff(4)
                a-=s[k]*jump
                b+=jump
            end
            u=a+lo*(b+lo*c)
            w=a+hi*(b+hi*c)
            return u,(u+w-(hi-lo)^2*c)/2,w
        end
        A=zero(SVector{5,Float64})
        P=zero(Vec3)
        prev=controls(n)
        for i in 1:n
            a,b,c=prev
            prev=controls(i)
            u,v,w=prev
            A+=SVector(area(a,u),(area(a,v)+area(b,u))/2,
                       (area(a,w)+4area(b,v)+area(c,u))/6,
                       (area(b,w)+area(c,v))/2,area(c,w))
            P+=Vec3(norm(a-u),norm(b-v),norm(c-w))
        end
        # Reversing the station order reverses the axis but not the cycles.
        l==1 && (direction=copysign(1.,A[1]))
        p,q,r=P
        bound=SVector(p,(p+q)/2,(p+4q+r)/6,(q+r)/2,r)
        positive_loft_area(direction*A-2tol*bound .- n*tol^2) || return false
    end
    return true
end

function loft_model(E,rows,tol)
    n=length(first(rows.rings))
    r=length(rows.z)
    Y=Matrix{Float64}(undef,r,3n)
    for (l,ring) in enumerate(rows.rings), (i,v) in enumerate(ring)
        Y[l,3i-2:3i].=E.mesh.points[v]
    end
    s=(rows.z.-rows.z[1])/(rows.z[end]-rows.z[1])
    model=loft_hinge(s,Y,tol)
    isnothing(model) && return loft_twist(E,rows,s,Y,tol)
    k,C=model
    separated_chords(s,C,k,tol) || return nothing
    oriented_loft(s,C,k,rows.axis,tol) || return nothing
    k==0 && return (;k,left=Float64[],jump=Float64[])
    return (;k,left=C[2,:]+2s[k]*C[3,:],jump=C[4,:])
end

# Start the fit from both caps. A displacement at the small end of a
# taper grows as it is transported to the larger end. Exchanging the
# caps must not change the choice of supported model. In reverse order
# the incoming velocity is minus the outgoing one, and the jump is
# unchanged. Combine only estimates of a hinge at the same station.
function matched_loft(E,rows,tol)
    forward=loft_model(E,rows,tol)
    backward=loft_model(E,(;rings=reverse(rows.rings),z=-reverse(rows.z),axis=-rows.axis),tol)
    isnothing(backward) && return forward
    if backward.k==0
        return isnothing(forward) || forward.k==0 ? backward : nothing
    end
    k=length(rows.z)+1-backward.k
    incoming=-(backward.left+backward.jump)
    isnothing(forward) && return (;k,left=incoming,jump=backward.jump)
    forward.k==k || return nothing
    norm(forward.jump-backward.jump) <=
        E.settings.straight*max(norm(forward.jump),norm(backward.jump)) || return nothing
    return (;k,left=(forward.left+incoming)/2,jump=(forward.jump+backward.jump)/2)
end

# Compute the angle between the two tangents to the swept chord at
# its midpoint. The slopes include the common drift on both sides.
# This angle supplies a ray hypothesis only.
function loft_turns!(turn,E,planes,generators=nothing,corners=nothing)
    m=E.mesh
    length(m.facets)>=72 && all(p->p[2]>=0,m.neighbors) || return
    all(isnan,turn) || return
    tol=max(4E.resolution,sqrt(eps())*E.size)
    rows=loft_rows(E,planes,tol)
    isnothing(rows) && return
    model=matched_loft(E,rows,tol)
    isnothing(model) && return
    polar=!isnothing(generators) && polar_sweep(E,rows,tol)
    index=zeros(Int,length(m.points))
    for row in rows.rings, (j,i) in enumerate(row)
        index[i]=j
    end
    if !polar && !isnothing(corners)
        repeated_corners!(corners,E,rows,index,tol)
    end
    z=rows.z
    h=z[end]-z[1]
    for (e,(a,b)) in enumerate(m.edges)
        l=rows.labels[a]
        # A closed cap and a verified side strip support a rim ray
        # even when the sampled dihedral is shallow. Exclude internal
        # cap chords, exposed boundaries and flat continuations.
        if !isnothing(corners) && l in (1,length(z)) && l==rows.labels[b] &&
           is_inner(m,e) && !E.flat[e]
            cap=rows.caps[l==1 ? 1 : 2]
            f,g=m.neighbors[e]
            if cap>0 && xor(planes.byface[f]==cap,planes.byface[g]==cap)
                corners[e]=true
            end
        end
        if polar && l>0 && rows.labels[b]>0 && l!=rows.labels[b] &&
           is_inner(m,e) && abs(m.turns[e])<E.settings.steepest_turn-TIE
            generators[e]=true
        end
        1<l<length(z) && l==rows.labels[b] || continue
        is_inner(m,e) && abs(m.turns[e])<=ALLOWANCE*E.settings.steepest_turn || continue
        axis=m.points[a]-m.points[b]
        norm(axis)>100tol || continue
        if l!=model.k
            turn[e]=0.0
            continue
        end
        normal=normalize(cross(rows.axis,axis))
        velocity(Y,i)=Vec3(Y[3i-2],Y[3i-1],Y[3i])
        x,y=index[a],index[b]
        u,v=velocity(model.jump,x),velocity(model.jump,y)
        da,db=dot(normal,u),dot(normal,v)
        err=16h*tol/min(z[l]-z[l-1],z[l+1]-z[l])
        da*db>0 && min(abs(da),abs(db))>err || continue
        left=velocity(model.left,x)+velocity(model.left,y)
        a1=cross(axis,left)
        a2=cross(axis,left+u+v)
        min(norm(a1),norm(a2))>h*norm(axis) || continue
        turn[e]=atan(norm(cross(a1,a2)),dot(a1,a2))
    end
end
