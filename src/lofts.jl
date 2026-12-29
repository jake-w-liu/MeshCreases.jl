# In a strip with uniform diagonals either set of cross edges can join
# the rings. Shortest links can switch material tracks in a turning
# band, even if the other links follow a single smooth motion.
#
# Predict each vertex by linear interpolation between its two neighbors
# along a proposed track. The sum over one ring depends only on the two
# shifts at its ends. Keep the two least sums for each final shift so
# that a tie far back in the sequence cannot disappear on a common tail.
function loft_shifts(X,rings,z,choices,tol)
    r,n=length(rings),length(first(rings))
    all(k->length(k)==1,choices) && return only.(choices)
    function cost(l,a,b)
        span=z[l+1]-z[l-1]
        h=(z[l]-z[l-1])/span
        u,v,w=rings[l-1],rings[l],rings[l+1]
        total=bound=0.
        for i in 1:n
            p=X[v[i]]
            left=X[u[mod1(i-a,n)]]-p
            right=X[w[mod1(i+b,n)]]-p
            total+=sum(abs2,(1-h)*left+h*right)
            bound+=(1+norm(right-left)/span)^2
        end
        return total,bound
    end
    best=zeros(length(first(choices)))
    next=fill(Inf,length(best))
    parents=Vector{Vector{Int}}(undef,r-1)
    budget=0.
    for l in 2:r-1
        width=length(choices[l])
        limit=0.
        low,high=fill(Inf,width),fill(Inf,width)
        parent=zeros(Int,width)
        for (j,b) in enumerate(choices[l]),(i,a) in enumerate(choices[l-1])
            e,bound=cost(l,a,b)
            limit=max(limit,bound)
            t=best[i]+e
            if t<low[j]
                parent[j]=i
                low[j],high[j]=t,min(low[j],next[i]+e)
            else
                high[j]=min(high[j],t)
            end
        end
        budget+=limit
        parents[l]=parent
        best,next=low,high
    end
    value,j=findmin(best)
    second=minimum(next)
    for i in eachindex(best)
        i==j || (second=min(second,best[i]))
    end
    # With the axis fixed, moving the samples by tol changes each
    # height by at most tol. If h' is the new weight in [0,1],
    # |h'-h|*span <= tol + (1-h')*tol + h'*tol. The position error
    # adds at most 2tol more. Bound both competing residual norms.
    sqrt(second)-sqrt(value)>4tol*sqrt(budget) || return nothing
    offsets=zeros(Int,r-1)
    for l in r-1:-1:1
        offsets[l]=choices[l][j]
        l>1 && (j=parents[l][j])
    end
    return offsets
end

# Recover planar cycles between two supporting rims. All vertices have
# to belong to a cap or a cycle. Each band must consist of a single
# strip of quadrilaterals, with either diagonal in each cell.
function loft_rows(E,planes,tol)
    pairs=SurfaceModels.cap_pairs(E,planes,tol)
    isempty(pairs) && return nothing
    length(pairs)==1 && return loft_rows(E,planes,tol,only(pairs)...)
    # Opposing longitudinal strips can also lie on supporting planes.
    # A complete band of n cells needs exactly 2n triangles. Filter by
    # that necessary count, then recover every cycle and bridge before
    # deciding whether the mesh has a unique axial interpretation.
    counts=zeros(Int,length(planes.vertices))
    for f in planes.byface
        counts[f]+=1
    end
    result=nothing
    for (A,B) in pairs
        n=length(A.cycle)
        n==length(B.cycle) && n>=6 || continue
        outside=length(planes.byface)-counts[A.face]-counts[B.face]
        bands,left=divrem(outside,2n)
        bands>=4 && left==0 || continue
        rows=loft_rows(E,planes,tol,A,B)
        isnothing(rows) && continue
        isnothing(result) || return nothing
        result=rows
    end
    return result
end

function loft_rows(E,planes,tol,A,B)
    m=E.mesh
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
    choices=[Int[] for _ in 1:r-1]
    nearest=zeros(Int,r-1)
    unique_nearest=true
    for l in 2:r
        p,q=rings[l-1],rings[l]
        all(i->1<=length(bridges[i])<=3,p) || return nothing
        sum(i->length(bridges[i]),p)==2n || return nothing
        best,second,offset=Inf,Inf,0
        for j in bridges[p[1]]
            d=findfirst(==(j),q)
            isnothing(d) && return nothing
            at(k)=q[mod1(k+d-1,n)]
            all(k->at(k) in bridges[p[k]],1:n) || continue
            all(k->all(j->j in (at(k-1),at(k),at(k+1)),bridges[p[k]]),1:n) || continue
            all(k->xor(at(k+1) in bridges[p[k]], at(k) in bridges[p[mod1(k+1,n)]]),1:n) || continue
            push!(choices[l-1],d-1)
            dist=sqrt(sum(k->sum(abs2,X[p[k]]-X[at(k)]),1:n)/n)
            if dist<best
                best,second,offset=dist,best,d-1
            else
                second=min(dist,second)
            end
        end
        isfinite(best) || return nothing
        nearest[l-1]=offset
        unique_nearest &= second>best+8tol
    end
    shifts=loft_shifts(X,rings,z,choices,tol)
    if isnothing(shifts)
        unique_nearest || return nothing
        shifts=nearest
    end
    offset=0
    for l in 2:r
        offset=mod(offset+shifts[l-1],n)
        rings[l]=circshift(rings[l],-offset)
    end
    return (;rings,labels,z,axis=A.axis,caps=(A.face,B.face))
end

# A quadratic trajectory plus a hinge has a constant second divided
# difference except at one station. Identify that station from the
# whole matrix of trajectories, then verify *all* the samples.
# At fixed stations a quadratic plus a hinge has the same second
# divided difference on every triple except the one straddling the
# hinge. If two adjacent comparisons both exclude equality, their
# shared triple is the only possible location. This avoids comparing
# a noisy narrow triple with a much wider one at face value.
function shared_triple(s,B,tol)
    steps=diff(s)
    # The three coefficients have one-norm 2/(left*right).
    bound(i)=2tol/(steps[i]*steps[i+1])
    first=0
    count=0
    for i in 1:size(B,1)-1
        limit=bound(i)+bound(i+1)
        function separate(j)
            v=Vec3(ntuple(a->B[i,j+a-1]-B[i+1,j+a-1],3))
            return norm(v)>limit
        end
        any(separate,1:3:size(B,2)) || continue
        count+=1
        if count==1
            first=i
        elseif count>2 || i!=first+1
            return 0
        end
    end
    return count==2 ? first+1 : 0
end

function loft_hinge(s,Y,tol;registered=false)
    r=length(s)
    A=hcat(ones(r),s,s.^2)
    sv=svdvals(A)
    sv[end]>1e-4sv[1] || return nothing
    C=A\Y
    fits(B)=size(Y,2)==1 ? maximum(abs,B)<=tol : loft_residual(B)<=tol
    fits(A*C-Y) && return (;k=0,C)
    D=diff(Y;dims=1)./diff(s)
    B=diff(D;dims=1)./(s[3:end]-s[1:end-2])
    unique=registered ? shared_triple(s,B,tol) : 0
    B .-= sum(B;dims=1)/(r-2)
    score=[norm(b) for b in eachrow(B)]
    i=unique>0 ? unique : argmax(score)
    k=i+1
    4<=k<=r-3 || return nothing
    unique>0 || all(j->j==i || score[j]<score[i]/2,eachindex(score)) || return nothing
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
function loft_twist(E,rows,s,Y,tol; refine=Inf)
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
    if isfinite(refine)
        return rotating_loft(E,rows,s,H,tol; fit_tol=refine)
    end
    common=common_twist(E,rows,s,Y,tol,origin,u,v,P,U,radius,H)
    isnothing(common) || return common
    return rotating_loft(E,rows,s,H,tol)
end

function common_twist(E,rows,s,Y,tol,origin,u,v,P,U,radius,H)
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
    r=scale.(s)
    minimum_scale=minimum(r)
    if C[3]>0
        for (lo,hi,d) in ((0.,hinge,C[2]),(hinge,1.,C[2]+jump))
            minimum_scale=min(minimum_scale,scale(clamp(-d/(2C[3]),lo,hi)))
        end
    end
    minimum_scale>floor || return nothing
    # The entire section undergoes one invertible linear map.
    # Its normalized determinant is one, and its largest singular
    # value is bounded by the Frobenius norm. Pull the separation
    # tolerance back to the first ring and check the polygon once.
    initial=zeros(3,3*length(U))
    for (i,p) in enumerate(U)
        initial[1,3i-2:3i-1].=p
    end
    guard=tol*max(sqrt(2.),norm(J))/minimum_scale
    simple_loft((0.,1.),initial,0,Vec3(0.,0.,1.),guard) || return nothing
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

# A nonuniform sample of a section can have a moving centroid even
# when the physical center is stationary. Look for a single material
# point that follows a quadratic trajectory. In an affine section the
# offset is a fixed combination of two independent centered tracks.
# Remove the quadratic part before estimating the two coefficients.
function section_center(X,rings,axis,A,tol)
    n=length(first(rings))
    μ=[sum(i->X[i],row)/n for row in rings]
    points=permutedims(reduce(hcat,μ))
    D=A\points
    residual=points-A*D
    maximum(norm,eachrow(residual))<=tol && return D
    centered(j,i)=X[rings[j][i]]-μ[j]
    i=argmax(k->norm(centered(1,k)),1:n)
    u=cross(axis,centered(1,i))
    k=argmax(l->abs(dot(u,centered(1,l))),1:n)
    abs(dot(u,centered(1,k)))>sqrt(eps())*sum(abs2,u) || return nothing
    track(l)=permutedims(reduce(hcat,[centered(j,l) for j in eachindex(rings)]))
    left,right=track(i),track(k)
    offset(V)=vec(V-A*(A\V))
    B=hcat(offset(left),offset(right))
    σ=svdvals(B)
    σ[end]>max(tol,sqrt(eps())*σ[1]) || return nothing
    a,b=B\vec(residual)
    C=points-a*left-b*right
    D=A\C
    fit=A*D
    maximum(norm,eachrow(C-fit))<=tol || return nothing
    for j in eachindex(rings)
        norm(view(fit,j,:)-μ[j])<=maximum(l->norm(centered(j,l)),1:n)+tol || return nothing
    end
    return D
end

# Successive stretches need not commute. Their product can have
# a polar angle even in the rotating frame. Refine the proposal by
# fitting the entire sequence of maps with and without a hinge.
# For fixed angular velocity the other coefficients enter linearly.
function section_speed(H,s,A,ω)
    Z=[complex(T[1,i],T[2,i]) for T in H, i in 1:2]
    rotated(t)=cis.(-t.*s).*Z
    function fit(B)
        S=svd(B)
        S.S[end]>1e-4S.S[1] || return (Inf,ω)
        project(Y)=Y-S.U*(S.U'*Y)
        t=ω
        for _ in 1:8
            Y=rotated(t)
            residual=project(Y)
            norm(residual)<=64eps()*norm(Z) && break
            gradient=project((-im.*s).*Y)
            scale=sum(abs2,gradient)
            scale>eps()*sum(abs2,Z) || break
            step=real(dot(gradient,residual))/scale
            abs(step)<pi/2 || break
            t-=step
            abs(step)<=16eps()*max(abs(t),1.) && break
        end
        return (norm(project(rotated(t))),t)
    end
    e,t=fit(A)
    e<=64eps()*norm(Z) && return t
    Y=rotated(ω)
    D=diff(Y;dims=1)./diff(s)
    B=diff(D;dims=1)./(s[3:end]-s[1:end-2])
    B.-=sum(B;dims=1)/size(B,1)
    k=argmax(map(norm,eachrow(B)))+1
    if 4<=k<=length(s)-3
        err,trial=fit(hcat(A,max.(0.,s.-s[k])))
        err<e && return trial
    end
    return t
end


# A section can stretch in different directions as it rotates.
# For an in-plane map A = R(t) S with S symmetric positive definite,
# (tr(A), A21-A12) = tr(S) (cos(t), sin(t)). Use the polar angle of
# each inter-ring map, so the total twist may exceed half a turn.
# Treat the angles only as a proposal. Verify every sample against a
# common quadratic center and the trajectories in the rotating frame.
function rotating_loft(E,rows,s,H,tol; fit_tol=tol)
    X=E.mesh.points
    r,n=length(s),length(first(rows.rings))
    axis=rows.axis
    all(T->det(T)>sqrt(eps())*sum(abs2,T),H) || return nothing
    ω=0.
    for i in 1:r-1
        A=H[i+1]*inv(H[i])
        θ=atan(A[2,1]-A[1,2],tr(A))
        abs(θ)<E.settings.steepest_turn || return nothing
        ω+=θ
    end
    # Fit and subtract the same center from every column. Using
    # distinct drifts would invalidate the swept chord bounds.
    A=hcat(ones(r),s,s.^2)
    σ=svdvals(A)
    σ[end]>1e-4σ[1] || return nothing
    D=section_center(X,rows.rings,axis,A,fit_tol)
    isnothing(D) && return nothing
    # The polar angles may cancel even on a rotating wall.
    # Only test for zero rotation after fitting the trajectory.
    ω=section_speed(H,s,A,ω)
    abs(ω)>sqrt(eps()) || return nothing
    abs(ω)*maximum(diff(s))<E.settings.steepest_turn || return nothing
    C=A*D
    Y=Matrix{Float64}(undef,r,3n)
    function rotate(x,t)
        si,co=sincos(t)
        y=cross(axis,x)
        return x+si*y+(1-co)*cross(axis,y)
    end
    for (j,ring) in enumerate(rows.rings)
        c=Vec3(C[j,1],C[j,2],C[j,3])
        for (i,v) in enumerate(ring)
            Y[j,3i-2:3i].=rotate(X[v]-c,-ω*s[j])
        end
    end
    law=loft_hinge(s,Y,fit_tol)
    isnothing(law) && return nothing
    k,B=law
    separated_chords(s,B,k,tol) || return nothing
    oriented_loft(s,B,k,axis,tol) || return nothing
    simple_loft(s,B,k,axis,tol) || return nothing
    k==0 && return (;k,left=Float64[],jump=Float64[])
    t=s[k]
    left,jump=zeros(3n),zeros(3n)
    shift=Vec3(ntuple(i->D[2,i]+2t*D[3,i],3))
    for i in 1:n
        col(j)=Vec3(ntuple(h->B[j,3i-3+h],3))
        point=col(1)+t*(col(2)+t*col(3))
        speed=col(2)+2t*col(3)+ω*cross(axis,point)
        left[3i-2:3i].=shift+rotate(speed,ω*t)
        jump[3i-2:3i].=rotate(col(4),ω*t)
    end
    return (;k,left,jump)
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
    model=loft_hinge(s,Y,tol;registered=true)
    isnothing(model) && return loft_twist(E,rows,s,Y,tol)
    k,C=model
    separated_chords(s,C,k,tol) || return nothing
    oriented_loft(s,C,k,rows.axis,tol) || return nothing
    simple_loft(s,C,k,rows.axis,tol) || return nothing
    k==0 && return (;k,left=Float64[],jump=Float64[])
    # Very slow rotation can lie inside the position tolerance while
    # biasing the recovered derivatives. Keep the same station and
    # require a fourfold reduction in the largest position residual
    # before accepting the additional parameter. Keep the original
    # tolerance for every separation and area test.
    A=hcat(ones(r),s,s.^2,max.(0.,s.-s[k]))
    err=loft_residual(A*C-Y)
    if err>256eps()*maximum(abs,Y)
        trial=loft_twist(E,rows,s,Y,tol;refine=err/4)
        !isnothing(trial) && trial.k==k && return trial
    end
    # At fixed measured stations the fourth least-squares coefficient
    # is the slope jump. If each sample moves by at most tol, its
    # vector changes by at most tol times the row's one-norm. Use
    # this estimate only for the fitted quadratic paths, never for a
    # rotating fit, and only when proposing rays on the hinge.
    weights=A'\[0.,0.,0.,1.]
    return (;k,left=C[2,:]+2s[k]*C[3,:],jump=C[4,:],jump_error=tol*sum(abs,weights),
            residual=err)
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
    isnothing(forward) && return merge(backward,(;k,left=incoming))
    forward.k==k || return nothing
    norm(forward.jump-backward.jump) <=
        E.settings.straight*max(norm(forward.jump),norm(backward.jump)) || return nothing
    estimate=(;k,left=(forward.left+incoming)/2,jump=(forward.jump+backward.jump)/2)
    if hasproperty(forward,:jump_error) && hasproperty(backward,:jump_error)
        return merge(estimate,(;jump_error=max(forward.jump_error,backward.jump_error),
                               residual=max(forward.residual,backward.residual)))
    end
    return estimate
end

# Compute the angle between the two tangents to the swept chord at
# its midpoint. The slopes include the common drift on both sides.
# This angle supplies a ray hypothesis only.
# A pair of triangulated strips can compare a normal at the start
# of one panel with a normal at the far end of the next one. For a
# fitted polar sweep compare both at the same position on the rail.
# On the ruled strips the normals vary linearly. The dot product and
# oriented cross product thus have three quadratic Bernstein controls.
# At all three require sin(limit) dot > cos(limit) abs(cross).
function ruled_turn(E,rows,index,a,b,tol)
    k=index[a]
    k>0 && k==index[b] || return false
    limit=min(E.settings.steepest_turn-TIE,pi/2)
    limit>0 || return false
    X=E.mesh.points
    axis=X[b]-X[a]
    norm(axis)>100tol || return false
    g=normalize(axis)
    function sides(i)
        ring=rows.rings[rows.labels[i]]
        n=length(ring)
        u=X[i]-X[ring[mod1(k-1,n)]]
        v=X[ring[mod1(k+1,n)]]-X[i]
        return u,v
    end
    p,q=sides(a)
    u,v=sides(b)
    for (x,y) in ((p,q),(u,v))
        atan(norm(cross(x,y)),dot(x,y))<limit || return false
    end
    l,r=cross(g,p),cross(g,q)
    h,j=cross(g,u),cross(g,v)
    s,c=sincos(limit)
    control(x,y)=Vec2(dot(x,y),dot(g,cross(x,y)))
    bound=maximum(norm,(p,q,u,v))
    for t in (control(l,r),control(h,j),(control(l,j)+control(h,r))/2)
        s*t[1]>c*abs(t[2])+8tol*bound || return false
    end
    return true
end

# A resolved normal change somewhere along an edge need not have a
# consistent sign along it. Preserve it as a ray hypothesis only.
const PARTIAL_TURN = -5.0
const SLIDING_TURN = -6.0
const UNCERTAIN_TURN = -7.0

include("measured_hinge.jl")

# For a family of ellipses with fixed material angles, the
# transverse jump along a section is a polynomial in sin and cos
# of degree at most two. One resolved value prevents that function
# from vanishing on any open arc. Use this for ray guesses only.
function ring_motion(E,rows,model,tol,err)
    k=model.k
    k>0 || return :unknown
    axis=rows.axis
    n=length(first(rows.rings))
    X=E.mesh.points
    circle=[Vec2(reverse(sincospi(2i/n))) for i in 1:n]
    function moment(V)
        c=sum(V)/n
        M=sum(i->(V[i]-c)*circle[i]',1:n)*(2/n)
        return c,M
    end
    # Require first harmonics at every registered level. An axial
    # fit alone can accept a nonelliptical or unevenly sampled ring.
    P=zero(SMatrix{3,2,Float64,6})
    for (l,row) in enumerate(rows.rings)
        Y=X[row]
        c,M=moment(Y)
        all(i->norm(Y[i]-c-M*circle[i])<=tol,1:n) || return :unknown
        l==k && (P=M)
    end
    J=[Vec3(model.jump[3i-2],model.jump[3i-1],model.jump[3i]) for i in 1:n]
    c,D=moment(J)
    all(i->norm(J[i]-c-D*circle[i])<=err && abs(dot(J[i],axis))<=err,1:n) || return :unknown
    # Orthogonality bounds the error of the first harmonic tangent
    # by sqrt(2) times the maximum position error at fixed stations.
    Y=X[rows.rings[k]]
    p=sqrt(2.)*tol
    supported=true
    for i in 1:n
        a,b=circle[i]
        t=P*Vec2(-b,a)
        j=J[i]
        # At a smooth convex point a supporting tangent leaves
        # both neighbors on the same side. Require evidence against
        # such a change of sampling speed even without the ellipse.
        u,v=Y[mod1(i-1,n)]-Y[i],Y[mod1(i+1,n)]-Y[i]
        x=dot(axis,cross(j,u))
        y=dot(axis,cross(j,v))
        threshold(d)=err*(norm(d)+2tol)+2tol*norm(j)
        strict=abs(x)>threshold(u) && abs(y)>threshold(v)
        across=signbit(x)!=signbit(y)
        supported &= strict && !across
        if hasproperty(model,:jump_error) && strict && across &&
           abs(dot(axis,cross(t,j)))>p*norm(j)+err*(norm(t)+p)
            return :transverse
        end
    end
    # Every proposed velocity jump admits a local supporting
    # line. A shift in angular sampling could mimic the kink,
    # even if the nearly elliptical fit suggests a weak turn.
    return supported ? :supported : :unknown
end

# A large tangential displacement can carry a much smaller common
# expansion or contraction. Test that component in a moving frame.
# This is a ray hypothesis at the measured residual, not a physical
# classification at the full position allowance. Require the slope
# change itself to exceed the full error and the projected change
# to be resolved with the same sign at every sample.
function normal_sweep(axis,T,model,degree,noise,tol)
    hasproperty(model,:residual) || return false
    limit=model.jump_error*max(noise,model.residual)/tol
    limit < model.jump_error || return false
    # The weights of the discrete angular derivative have squared
    # norm 2sum(k^2)/n by orthogonality. Apply Cauchy-Schwarz to
    # the n central samples, each displaced by at most tol.
    margin=tol*sqrt(2sum(abs2,1:degree))
    direction=0
    large=false
    for (i,t) in enumerate(T)
        j=Vec3(model.jump[3i-2],model.jump[3i-1],model.jump[3i])
        large |= abs(dot(t,j))>norm(t)*model.jump_error+margin*(norm(j)+model.jump_error)
        a=dot(cross(axis,t),j)
        abs(a)>norm(t)*limit+margin*(norm(j)+limit) || return false
        direction==0 || (a>0)==(direction>0) || return false
        direction=a>0 ? 1 : -1
    end
    return large
end

# A chord that stays straight on every ring supports a flat strip.
# When two independent directions carry such subdivisions, also test
# the polygon swept by the intervening corners. This is ray evidence
# only. A smooth surface through the same samples is still possible.
function flat_chord_tracks!(tracks,corners,E,rows,index,tol)
    m=E.mesh
    X=m.points
    firstrow,lastrow=first(rows.rings),last(rows.rings)
    n=length(firstrow)
    function chords(ring,k)
        p=X[ring[k]]
        return X[ring[mod1(k-1,n)]]-p,X[ring[mod1(k+1,n)]]-p
    end
    straight=falses(n)
    for k in 1:n
        straight[k]=all(rows.rings) do ring
            u,v=chords(ring,k)
            min(norm(u),norm(v))>4tol && dot(u,v)<0 &&
                norm(cross(u,v))<=tol*norm(u-v)
        end
    end
    any(straight) || return
    # With affine tracks, the signed area between the two chords is
    # quadratic in height. Bound it on the whole sweep by its three
    # Bernstein coefficients, allowing for error in both chords.
    function polygon()
        isnothing(corners) && return false
        a,_=chords(firstrow,findfirst(straight))
        any(findall(straight)) do k
            b,_=chords(firstrow,k)
            norm(cross(a,b))>2tol*(norm(a)+norm(b)+2tol)
        end || return false
        z=rows.z
        for (j,ring) in enumerate(rows.rings)
            t=(z[j]-first(z))/(last(z)-first(z))
            for i in 1:n
                p=X[firstrow[i]]
                norm(X[ring[i]]-p-t*(X[lastrow[i]]-p))<=tol || return false
            end
        end
        for i in 1:n
            u,v=chords(firstrow,i)
            a,b=chords(lastrow,i)
            c0=dot(rows.axis,cross(u,v))
            c1=dot(rows.axis,cross(u,b)+cross(a,v))/2
            c2=dot(rows.axis,cross(a,b))
            margin=4tol*(max(norm(u),norm(a))+max(norm(v),norm(b))+4tol)
            if straight[i]
                max(abs(c0),abs(c1),abs(c2))<=margin || return false
            else
                (min(c0,c1,c2)>margin || max(c0,c1,c2)<-margin) || return false
            end
        end
        return true
    end
    folded=polygon()
    for (e,(a,b)) in enumerate(m.edges)
        k=index[a]
        k>0 && k==index[b] && abs(rows.labels[a]-rows.labels[b])==1 || continue
        if straight[k]
            E.flat[e] && push!(tracks,e)
        elseif folded
            corners[e]=true
        end
    end
    return folded ? straight : nothing
end

# Let A point from the first contact on a rounded bend to the
# intersection of its tangents. Let B point from there to the other
# contact. The arc p + A sin(t) + B (1-cos(t)) meets both lines
# tangentially, even after an affine transformation. Fit one ordered
# set of angles to every ring. The fit guides guesses only.
function transported_fillet(E,rows,a,b,tol)
    X=E.mesh.points
    n=length(first(rows.rings))
    point(r,i)=X[r[mod1(i,n)]]
    area(u,v)=dot(rows.axis,cross(u,v))
    function arc(r)
        p,q=point(r,a+1),point(r,b-1)
        u=p-point(r,a)
        v=point(r,b)-q
        D=area(u,v)
        abs(D)>4tol*(norm(u)+norm(v)+4tol) || return nothing
        x,y=area(q-p,v)/D,area(u,q-p)/D
        x>0 && y>0 || return nothing
        A,B=x*u,y*v
        min(norm(A),norm(B))>4tol || return nothing
        return (;p,A,B,u,v)
    end
    left,right=arc(first(rows.rings)),arc(last(rows.rings))
    (isnothing(left) || isnothing(right)) && return false
    # Both tangent vectors vary linearly. Test the signed area at
    # both ends and its middle Bernstein coefficient. Also check the
    # mixed terms of tangency to the adjacent straight segments.
    radius=max(norm(left.A),norm(left.B),norm(right.A),norm(right.B))
    margin=4tol*(2radius+4tol)
    c0=area(left.A,left.B)
    c1=(area(left.A,right.B)+area(right.A,left.B))/2
    c2=area(right.A,right.B)
    min(c0,c1,c2)>margin || max(c0,c1,c2)<-margin || return false
    for (u,v,A,B) in ((left.u,right.u,left.A,right.A),(left.v,right.v,left.B,right.B))
        abs(area(u,B)+area(v,A))<=4tol*(norm(u)+norm(v)+2radius+4tol) || return false
        min(dot(u,A),dot(v,B),(dot(u,B)+dot(v,A))/2)>0 || return false
    end
    function matches(from,reference)
        lastangle=0.
        for i in a+2:b-2
            w=point(from,i)-reference.p
            D=area(reference.A,reference.B)
            angle=atan(area(w,reference.B)/D,1-area(reference.A,w)/D)
            lastangle<angle<pi/2 || return false
            lastangle=angle
            s,c=sincos(angle)
            start=left.p+s*left.A+(1-c)*left.B
            stop=right.p+s*right.A+(1-c)*right.B
            for (k,ring) in enumerate(rows.rings)
                t=(rows.z[k]-first(rows.z))/(last(rows.z)-first(rows.z))
                norm(point(ring,i)-start-t*(stop-start))<=tol || return false
            end
        end
        return true
    end
    return matches(first(rows.rings),left) || matches(last(rows.rings),right)
end

# A straight side can end in a smooth fillet. Allow each bend its own
# affine deformation, including a change in the length of the straight
# side. Under such a map, the distances to the transported tangent line
# all change in the same ratio. Compare signed double areas instead of
# dividing by a distance that might vanish.
function changed_bends(E,rows,straight,tol)
    X=E.mesh.points
    n=length(straight)
    changed=falses(n)
    fillets=falses(n)
    # A and B are straight subdivisions. The points strictly between
    # them include both ends of the curved part of the section.
    function incompatible(a,b)
        step=sign(b-a)
        point(ring,i)=X[ring[mod1(i,n)]]
        function area(ring,i)
            p=point(ring,a+step)
            u=p-point(ring,a)
            v=point(ring,i)-p
            return dot(rows.axis,cross(u,v)),2tol*(norm(u)+norm(v)+2tol)
        end
        low,high=first(rows.rings),last(rows.rings)
        c,dc=area(low,b-step)
        d,dd=area(high,b-step)
        abs(c)>dc && abs(d)>dd || return false
        for i in a+2step:step:b-2step
            x,dx=area(low,i)
            y,dy=area(high,i)
            error=abs(x)*dd+abs(d)*dx+dx*dd+abs(y)*dc+abs(c)*dy+dy*dc
            abs(x*d-y*c)>error && return true
        end
        return false
    end
    anchors=findall(straight)
    for j in eachindex(anchors)
        a=anchors[j]
        b=j==length(anchors) ? first(anchors)+n : anchors[j+1]
        b-a>=4 || continue
        if transported_fillet(E,rows,a,b,tol)
            for i in a+1:b-1
                fillets[mod1(i,n)]=true
            end
        elseif incompatible(a,b) || incompatible(b,a)
            for i in a+1:b-1
                changed[mod1(i,n)]=true
            end
        end
    end
    return changed,fillets
end

# A rounded section can contain several straight sides. Transporting
# the entire section by one affine map gives no reason to treat its
# round parts as polygons. Check the fit from both ends of the sweep.
function changes_section(E,rows,tol)
    X=E.mesh.points
    axis=rows.axis
    ref=abs(axis[1])<0.75 ? Vec3(1,0,0) : Vec3(0,1,0)
    a=normalize(cross(axis,ref))
    b=cross(axis,a)
    function coordinates(ring)
        c=sum(i->X[i],ring)/length(ring)
        return [dot(X[i]-c,v) for i in ring, v in (a,b)]
    end
    P=coordinates(first(rows.rings))
    Q=coordinates(last(rows.rings))
    # Centering and projection cannot increase the Frobenius norm of
    # the errors. If the true centered rings satisfy Q₀=P₀*A, then
    # ||A|| ≤ (||Q|| + δ)/(σ₂(P) - δ). The least squares residual
    # is at most δ*(1+||A||). Unresolved rank supports no change.
    delta=sqrt(size(P,1))*tol
    function incompatible(U,V)
        F=svd(U)
        last(F.S)>delta || return false
        bound=(norm(V)+delta)/(last(F.S)-delta)
        return norm(V-F.U*(F.U'*V))>delta*(1+bound)
    end
    return incompatible(P,Q) && incompatible(Q,P)
end

function loft_turns!(turn,E,planes,generators=nothing,corners=nothing,varying=nothing;
                     unit=0., flat_tracks=nothing)
    m=E.mesh
    length(m.facets)>=72 && all(p->p[2]>=0,m.neighbors) || return
    all(isnan,turn) || return
    tol=max(4E.resolution,sqrt(eps())*E.size)
    rows=loft_rows(E,planes,tol)
    isnothing(rows) && return
    model=matched_loft(E,rows,tol)
    isnothing(model) && return
    measured = model.k == 0 ? measured_hinge(E,rows,tol,unit) : nothing
    isnothing(measured) || (model = measured)
    polar=!isnothing(generators) && polar_sweep(E,rows,tol)
    index=zeros(Int,length(m.points))
    for row in rows.rings, (j,i) in enumerate(row)
        index[i]=j
    end
    if !isnothing(flat_tracks)
        margin=max(256eps(E.size),4planes.rounding)
        folded=isnothing(corners) ? nothing : falses(length(corners))
        straight=flat_chord_tracks!(flat_tracks,folded,E,rows,index,margin)
        if model.k==0 && !isnothing(straight)
            bends,fillets=changed_bends(E,rows,straight,margin)
            warped=any(bends) && changes_section(E,rows,margin)
            # Each chord sweeps a bilinear patch. A diagonal lies inside
            # it. Offer the competing smooth fit only on that diagonal.
            # The existing decision rule retains supported local jumps.
            for (e,(a,b)) in enumerate(m.edges)
                i,j=index[a],index[b]
                i>0 && j>0 && abs(rows.labels[a]-rows.labels[b])==1 || continue
                if !isnothing(generators) && fillets[i] && fillets[j] && !E.flat[e] &&
                   abs(m.turns[e])<E.settings.steepest_turn-TIE
                    generators[e]=true
                elseif i==j
                    # When a straight subdivision moves with the section,
                    # the triangles can still tilt across its track.
                    # The two swept chords have the same tangent plane
                    # there. Only challenge unresolved guesses.
                    if straight[i] && !isnothing(varying) && !E.flat[e] &&
                       abs(m.turns[e])<E.settings.steepest_turn-TIE
                        varying[e]=true
                    elseif warped && folded[e] && bends[i]
                        corners[e]=true
                    end
                elseif warped && !isnothing(varying) && !E.flat[e] && (bends[i] || bends[j]) &&
                       abs(m.turns[e])<E.settings.steepest_turn-TIE
                    varying[e]=true
                end
            end
        end
    end
    # An affine stretch can concentrate the measured turn at the tip
    # of an ellipse. Check spacing in the fitted circular coordinates
    # before using a smooth alternative on a steep longitudinal edge.
    # The same angular samples must account for every ring.
    elliptic = polar && any(t -> abs(t) >= E.settings.steepest_turn-TIE,m.turns) &&
               polar_sweep(E,rows,tol;ellipse=true)
    samples=length(first(rows.rings))
    tangents=model.k>0 ? Vector{Vec3}(undef,samples) : nothing
    regular=!isnothing(varying) && (!polar || model.k>0) &&
            varying_sections(E,rows,tol,model.k,tangents)
    flexible=!polar && regular
    degree=min(E.settings.passes,(samples-4)÷2)
    margin=2tol*degree*(degree+1)
    if !polar && !isnothing(corners)
        repeated_corners!(corners,E,rows,index,tol)
    end
    z=rows.z
    h=z[end]-z[1]
    k=model.k
    err=k>0 ? 16h*tol/min(z[k]-z[k-1],z[k+1]-z[k]) : 0.
    isnothing(measured) || (err = measured.bound)
    # Stations can cluster near the ends and leave a wide gap
    # around the joint. In that case local spacing understates
    # the effect of position errors on the fitted jump.
    bound=get(model,:jump_error,err)
    err=max(err,bound)
    motion=regular && k>0 ? section_motion(rows.axis,tangents,model.jump,degree,margin,err) : nothing
    frame=if !isnothing(varying) && k>0 && (!regular || motion isa BitVector)
        moving_section(E,rows,tol,k,tangents)
    else
        :none
    end
    flexible |= frame!==:none && !polar
    sweep=frame!==:none && normal_sweep(rows.axis,tangents,model,degree,
                                       max(128eps(E.size),4unit),tol)
    ring=regular && k>0 && motion!==:sliding && frame!==:tangential ?
        ring_motion(E,rows,model,tol,bound) : :unknown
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
        if (polar || flexible) && l>0 && rows.labels[b]>0 && l!=rows.labels[b] &&
           is_inner(m,e) && (abs(m.turns[e])<E.settings.steepest_turn-TIE ||
                             (elliptic && index[a]==index[b]) ||
                             ruled_turn(E,rows,index,a,b,tol))
            (polar ? generators : varying)[e]=true
        end
        1<l<length(z) && l==rows.labels[b] || continue
        is_inner(m,e) && abs(m.turns[e])<=ALLOWANCE*E.settings.steepest_turn || continue
        axis=m.points[a]-m.points[b]
        norm(axis)>100tol || continue
        if l!=model.k
            turn[e]=0.0
            continue
        end
        if ring===:supported
            turn[e]=UNCERTAIN_TURN
            continue
        end
        normal=normalize(cross(rows.axis,axis))
        velocity(Y,i)=Vec3(Y[3i-2],Y[3i-1],Y[3i])
        x,y=index[a],index[b]
        u,v=velocity(model.jump,x),velocity(model.jump,y)
        resolved(t,j,limit=err)=abs(dot(cross(rows.axis,t),j)) >
                                norm(t)*limit+margin*(norm(j)+limit)
        if frame!==:none
            # Closely spaced stations can match a tangential shift
            # within position tolerance and still resolve a jump in
            # the normal velocity. Check both measurements.
            change=sweep || resolved(tangents[x],u) || resolved(tangents[y],v)
            if change || frame===:tangential
                turn[e]=change ? PARTIAL_TURN : SLIDING_TURN
                continue
            end
        end
        if motion isa BitVector
            # The two angular directions number the same interval
            # from different ends, including the closing chord.
            i=mod1(x+1,samples)==y ? x : y
            turn[e]=ring===:transverse || motion[i] ? PARTIAL_TURN : UNCERTAIN_TURN
            continue
        end
        da,db=dot(normal,u),dot(normal,v)
        if da*db<=0 || min(abs(da),abs(db))<=err
            # The normal jump can vanish at one point of the chord.
            # Project against the fitted tangent at each end.
            # A tangential reparameterization can give opposite chord
            # signs even on a completely smooth rotating cylinder.
            if regular && motion!==:sliding
                # When the chord crosses a zero of the normal jump,
                # its two panels can be coplanar. Missing evidence for
                # a crease at the ends cannot establish a seam.
                change=ring===:transverse || resolved(tangents[x],u,bound) || resolved(tangents[y],v,bound)
                turn[e]=change ? PARTIAL_TURN : UNCERTAIN_TURN
            end
            continue
        end
        left=velocity(model.left,x)+velocity(model.left,y)
        a1=cross(axis,left)
        a2=cross(axis,left+u+v)
        min(norm(a1),norm(a2))>h*norm(axis) || continue
        # A transverse change on the straight chord can disagree
        # with a tangential change on the fitted ring.
        turn[e]=motion===:sliding ? SLIDING_TURN :
                !isnothing(measured) ? PARTIAL_TURN : atan(norm(cross(a1,a2)),dot(a1,a2))
    end
end
