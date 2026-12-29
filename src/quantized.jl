# If a rectangular array is triangulated one diagonal per cell, an
# edge changes a row or column number by at most one. A straight run
# along the array attains the bound. Thus distance in edges from each
# side recovers both indices, even when no side lies in a plane.
function chart_steps(nbr,side)
    queue=collect(side)
    steps=Dict(i=>0 for i in queue)
    for i in queue
        for j in nbr[i]
            haskey(steps,j) && continue
            steps[j]=steps[i]+1
            push!(queue,j)
        end
    end
    return steps
end

function warped_grid(m)
    200<=length(m.facets)<=2048 || return nothing
    free=NTuple{2,Int}[]
    for (e,(_,j)) in enumerate(m.neighbors)
        j<0 && return nothing
        j==0 && push!(free,m.edges[e])
    end
    40<=length(free)<=128 || return nothing
    loop=SurfaceModels.simplecycle(free)
    L=length(loop)
    L==length(free) || return nothing
    x(i)=m.points[loop[mod1(i,L)]]
    cue(i)=dot(normalize(x(i)-x(i-1)),normalize(x(i+1)-x(i)))
    turn=cue.(1:L)
    order=sortperm(turn)
    turn[order[5]]-turn[order[4]]>TIE || return nothing
    a,b,c,d=sort(order[1:4])
    p,q=b-a,c-b
    d-c==p && L+a-d==q && 10<=min(p,q)<=max(p,q)<=32 || return nothing
    2p*q==length(m.facets) || return nothing
    nbr=Dict{Int,Vector{Int}}()
    for (u,v) in m.edges
        push!(get!(nbr,u,Int[]),v)
        push!(get!(nbr,v,Int[]),u)
    end
    length(nbr)==(p+1)*(q+1) || return nothing
    left=chart_steps(nbr,vcat(loop[d:end],loop[1:a]))
    bottom=chart_steps(nbr,loop[a:b])
    length(left)==length(nbr) || return nothing
    right=chart_steps(nbr,loop[b:c])
    top=chart_steps(nbr,loop[c:d])
    index=zeros(Int,p+1,q+1)
    for i in keys(nbr)
        s,t=left[i],bottom[i]
        s+right[i]==p && t+top[i]==q || return nothing
        index[s+1,t+1]=i
    end
    all(>(0),index) || return nothing
    # A triangle omits one corner of its unit cell. Each cell has
    # to omit exactly two opposite corners, one on each triangle.
    cells=zeros(Int,p,q)
    for f in m.facets
        s=map(i->left[i],f)
        t=map(i->bottom[i],f)
        i,j=minimum(s),minimum(t)
        maximum(s)==i+1 && maximum(t)==j+1 || return nothing
        missing=15-sum(k->1<<(2*(s[k]-i)+t[k]-j),1:3)
        missing in (1,2,4,8) && iszero(cells[i+1,j+1]&missing) || return nothing
        cells[i+1,j+1]|=missing
    end
    all(v->v in (6,9),cells) || return nothing
    return index
end

# Is there a vector of coefficients whose errors all lie between
# -1/2 and 1/2, in units of the stored coordinate spacing?
# Q spans the proposed model in an orthonormal basis. A feasible
# point and a separating vector both admit direct checks. Failure
# to find either is inconclusive.
function cell_fit(Q,y,witness=nothing)
    n,k=size(Q)
    margin=256eps()*max(1.,norm(y))*sqrt(n)
    margin<.25 || return :unknown
    c=Q'*y
    r=y-Q*c
    target=.5-2margin
    v=similar(r)
    function outside(w)
        # For an exact annihilator of the columns of Q, each
        # admissible error vector gives |w'y| <= norm(w,1)/2.
        # Account for the residual projection of w on Q as well.
        a=norm(Q'*w)*(norm(y)+sqrt(n)/2)
        return abs(dot(w,y))>a+(.5+margin)*norm(w,1)
    end
    outside(r) && return :outside
    for _ in 1:48
        if maximum(abs,r)<.5-margin
            isnothing(witness) || copyto!(witness,c)
            return :inside
        end
        @. v=r-clamp(r,-target,target)
        g=Q'*v
        outside(v-Q*g) && return :outside
        H=zeros(k,k)
        for i in 1:n
            iszero(v[i]) && continue
            for j in 1:k, l in 1:j
                H[l,j]+=Q[i,l]*Q[i,j]
            end
        end
        for j in 1:k
            H[j,j]+=sqrt(eps())
        end
        change=cholesky!(Symmetric(H))\g
        slope=dot(change,g)
        slope>0 || return :unknown
        before=dot(v,v)
        step=1.
        improved=false
        for _ in 1:24
            update=c+step*change
            next=y-Q*update
            error=sum(x->abs2(max(0.,abs(x)-target)),next)
            if error<before-step*slope/2
                c,r=update,next
                improved=true
                break
            end
            step/=2
        end
        improved || return :unknown
    end
    return :unknown
end

function box_status(B,Y,witness=nothing)
    n,k=size(B)
    n>k || return :unknown
    F=svd(B)
    F.S[end]>1.e-6*F.S[1] || return :unknown
    Q=F.U
    # Try the most restrictive component first. One infeasible
    # coordinate excludes the whole surface.
    R=Y-Q*(Q'*Y)
    loss=vec(sum(abs2,R;dims=1))
    order=sortperm(loss,rev=true)
    unknown=false
    for j in order
        coef=isnothing(witness) ? nothing : zeros(k)
        test=cell_fit(Q,view(Y,:,j),coef)
        if test==:inside && !isnothing(witness)
            raw=F.V*(coef./F.S)
            # Recheck after converting from the orthonormal basis.
            maximum(abs,B*raw-Y[:,j])<.5 || return :unknown
            witness[:,j]=raw
        end
        test==:outside && return :outside
        unknown |= test==:unknown
    end
    return unknown ? :unknown : :inside
end

function surface_family(p,q,d)
    x=repeat(collect(range(-1.,1.;length=p)),q)
    y=repeat(collect(range(-1.,1.;length=q));inner=p)
    B=reduce(hcat,(x.^i.*y.^j for i in 0:d for j in 0:d-i))
    return x,y,B
end

function line_basis(x,y,u,diagonal=false)
    d=x.-u
    h=abs.(d)
    A=hcat(h,h.*y,h.*y.*y)
    # On a diagonal, amplitudes varying with either original grid
    # coordinate mix both variables. The last three columns vanish
    # to first order on the line and do not enter its slope jump.
    return diagonal ? hcat(A,h.*d,h.*d.*y,h.*d.*d) : A
end

# Candidate traces are rows, columns and complete runs of aligned
# diagonals. A slope break away from the actual sides of the mesh
# cannot nominate a ray on those sides.
function sheet_index((i,j),r)
    return r==1 ? i : r==2 ? j : r==3 ? i+j : i-j
end

function sheet_lines(index,ids,m,r)
    d=map(i->sheet_index(ids[i],r),vec(index))
    lo,hi=extrema(d)
    rows=collect(lo+1:hi-1)
    if r>2
        count=zeros(Int,hi-lo+1)
        for i in d
            count[i-lo+1]+=1
        end
        samples=copy(count)
        for (a,b) in m.edges
            k=sheet_index(ids[a],r)
            k==sheet_index(ids[b],r) && (count[k-lo+1]-=1)
        end
        filter!(k->count[k-lo+1]==1 && samples[k-lo+1]>=4,rows)
    end
    t=map(i->sheet_index(ids[i],isodd(r) ? r+1 : r-1),vec(index))
    normalize_steps(a)=(2 .* a .- (maximum(a)+minimum(a))) ./ (maximum(a)-minimum(a))
    s,v=normalize_steps(d),normalize_steps(t)
    knots=[(2k-lo-hi)/(hi-lo) for k in rows]
    return (;d,s,v,rows,knots,diagonal=r>2)
end

# Test each transverse line separately. The direction of a ruling
# can vary along a smooth wall. Centering is a contraction in the
# Frobenius norm. The distance to rank one on a true ruling is at
# most the original rounding budget sqrt(3n)/2.
function straight_rulings(v,Y)
    for t in unique(v)
        Z=Y[v.==t,:]
        size(Z,1)>=4 || return false
        a=svdvals(Z .- sum(Z;dims=1)./size(Z,1))
        hypot(a[2],a[3])<=sqrt(length(Z))/2 || return false
    end
    return true
end

# Speed changes enter these models as an affine change of basis.
function speed_basis(base,terms,c)
    B=copy(base)
    for (i,M) in enumerate(terms)
        B .+= c[i].*M
    end
    return B
end

# The least squares speed need not satisfy every rounding box.
# Move the speed and the linear coefficients together. Only an
# interval check on the actual nonlinear model can accept a step.
function speed_boxes(Y,base,terms,c,advances)
    # Leave room for roundoff when restoring the original coordinates.
    margin=256eps()*max(1.,norm(Y))*sqrt(length(Y))
    shrink=1-4margin
    shrink>0 && advances(c) || return false
    for _ in 1:6
        B=speed_basis(base,terms,c)
        box_status(B,Y)==:inside && return true
        F=svd(B)
        F.S[end]>1.e-6*F.S[1] || return false
        C=F\Y
        U=hcat((vec(M*C) for M in terms)...)
        scale=maximum(abs,U)
        scale>0 || return false
        J=hcat(kron(Matrix{Float64}(I,3,3),B),U./scale)
        R=reshape(Y-B*C,:,1)
        delta=zeros(size(J,2),1)
        box_status(J,R/shrink,delta)==:inside || return false
        delta .*= shrink
        c=c+delta[end-length(c)+1:end,1]/scale
        advances(c) || return false
        updated=C+reshape(delta[1:length(C)],size(C))
        test=speed_basis(base,terms,c)
        maximum(abs,test*updated-Y)<.5-margin && return true
    end
    return false
end

# With a constant transverse direction both speeds can be
# quadratics. Eliminate the common background P. The coefficients
# of the six remaining terms must have rank one. Work in an
# orthonormal basis so that the singular values measure coordinate
# error and do not depend on the scaling of the monomials.
function parallel_speed(P,d,v,w,Y)
    Q=svd(P)
    Q.S[end]>1.e-6*Q.S[1] || return false
    G=hcat(d,d.*v,d.*v.^2,w,w.*v,w.*v.^2)
    F=svd(G-Q.U*(Q.U'*G))
    F.S[end]>1.e-6*F.S[1] || return false
    R=svd(F.U'*Y)
    # A 6 by 3 matrix of rank one has eight free parameters
    # instead of eighteen. Use the same rounding penalty as below.
    12sum(abs2,R.S[2:3])<=2*10 || return false
    R.S[1]>0 || return false
    c=F.V*(R.U[:,1]./F.S)
    abs(c[1])>1.e-6*norm(c) || return false
    function advances(h)
        for side in (-1,1)
            a,b,q=[1.,h[1],h[2]]+side*h[3:5]
            # Check both ends and any interior minimum of the speed.
            a+q>abs(b) || return false
            if q>0 && abs(b)<2q
                4a*q>b^2 || return false
            end
        end
        return true
    end
    terms=[hcat(zero(P),G[:,k]) for k in 2:6]
    return speed_boxes(Y,hcat(P,d),terms,c[2:6]/c[1],advances)
end

# Eliminate the linear coefficients at every trial. The other two
# parameters describe a change of speed or a shear along the row.
function speed_trial(Y,full,base,terms,advances)
    function trial(c)
        B=speed_basis(base,terms,c)
        F=svd(B)
        F.S[end]>1.e-6*F.S[1] || return nothing
        C=F\Y
        R=Y-B*C
        return (;C,Q=F.U,R,loss=sum(abs2,R),c)
    end
    best=trial(zeros(length(terms)))
    isnothing(best) && return false
    for _ in 1:16
        project(W)=vec(W-best.Q*(best.Q'*W))
        J=hcat((project(M*best.C) for M in terms)...)
        F=svd(J)
        # A constant tangent can make one parameter redundant at
        # the origin. Keep the identifiable directions.
        F.S[1]>0 || break
        keep=findall(>(1.e-6*F.S[1]),F.S)
        step=F.V[:,keep]*((F.U[:,keep]'*vec(best.R))./F.S[keep])
        updated=false
        for k in 0:12
            c=best.c+ldexp.(step,-k)
            advances(c) || continue
            state=trial(c)
            if !isnothing(state) && state.loss<best.loss
                best=state
                updated=true
                break
            end
        end
        updated && norm(step)>sqrt(eps()) || break
    end
    # Prefer the smaller model only when the reduction in squared
    # error does not pay for the extra coefficients. Use twice the
    # number of additional parameters in units of the variance of
    # uniform rounding. This is a preference for the ray guess,
    # independent of the decision to withhold a physical label.
    extra=3*(size(full,2)-size(base,2))-length(terms)
    gain=best.loss-sum(abs2,Y-full*(full\Y))
    12gain<=2extra || return false
    return speed_boxes(Y,base,terms,best.c,advances)
end

# A quadratic surface with a constant jump needs only a linear
# transverse derivative. If this description already fits the
# boxes, check the speed explanation at that degree too. A cubic
# term can otherwise absorb part of a real slope change.
function quadratic_speed(Y,d,v,w)
    P=hcat(ones(length(d)),v,v.^2,d.^2)
    G=hcat(d,d.*v,w)
    box_status(hcat(P,G),Y)==:inside || return true
    Q=svd(P).U
    F=svd(G-Q*(Q'*G))
    F.S[end]>1.e-6*F.S[1] || return false
    R=svd(F.U'*Y)
    c=F.V*(R.U[:,1]./F.S)
    abs(c[1])>1.e-6*norm(c) || return false
    terms=[hcat(zero(P),G[:,k]) for k in 2:3]
    return speed_boxes(Y,hcat(P,d),terms,c[2:3]/c[1],a->sum(abs,a)<1)
end

function speed_change(L,h,Y,full)
    L.diagonal && return false
    v=L.v
    d=L.s .- L.knots[h]
    w=abs.(d)
    P=hcat(ones(length(v)),v,v.^2,v.^3,d.^2,d.^2 .* v,d.^3)

    # A tangent linear in v with scale d*(1+b*v)+a*abs(d).
    # Both limiting speeds must be positive along the entire row.
    base=hcat(P,d,d.*v)
    J=hcat(zero(P),w,w.*v)
    K=hcat(zero(P),d.*v,d.*v.^2)
    if parallel_speed(P,d,v,w,Y) || speed_trial(Y,full,base,(J,K),c->sum(abs,c)<1)
        quadratic_speed(Y,d,v,w) && return true
    end

    # The samples can also shift along the row. A quadratic trace
    # R(v+b*abs(d)) and transverse term T*(d+a*abs(d)) have the
    # same tangent plane on both sides when |a|<1. The d^2 term
    # absorbs the quadratic correction to R. Keeping T constant
    # distinguishes this model from a changing transverse tangent.
    base=hcat(P[:,[1,2,3,5,6,7]],d)
    J=zero(base)
    J[:,end].=w
    K=zero(base)
    K[:,2:3].=hcat(w,2w.*v)
    return speed_trial(Y,full,base,(J,K),c->abs(c[1])<1)
end

# Test for a single smooth quadric when the grid coordinates do
# not give a cubic parametrization. In units of the storage step
# write F(X) = n'X + B(X)c. Keep the coefficient along the mean
# normal fixed to exclude a vanishing implicit polynomial. Seek
# opposite signs at two corners of every coordinate box. Only an
# actual sign change counts, even when the linear solver converged.
function smooth_quadric(Y)
    N=size(Y,1)
    scale=norm(Y)/sqrt(N)
    scale>0 || return false
    X=Y/scale
    V=svd(X).V
    n=V[:,3]
    function basis(Z)
        x,y,z=eachcol(Z)
        return hcat(ones(size(Z,1)),Z*V[:,1:2],x.*x,x.*y,x.*z,y.*y,y.*z,z.*z)
    end
    function hessian(c)
        return [2c[4] c[5] c[6]
                c[5] 2c[7] c[8]
                c[6] c[8] 2c[9]]
    end
    A=basis(X)
    F=svd(A)
    F.S[end]>1.e-6*F.S[1] || return false
    c=F\(-X*n)
    gradient=X*hessian(c) .+ (n+V[:,1:2]*c[2:3])'
    step=sign.(gradient)./(2scale)
    W=vcat(X+step,X-step)
    B=basis(W)
    heights=W*n
    side=vcat(ones(N),-ones(N))
    # Enforce 0 < sign*scale*F < 4 at each corner, which is
    # equivalent to a unit-width interval after division by four.
    C=zeros(size(B,2),1)
    target=(2side-scale*heights)/4
    box_status(B,reshape(target,:,1),C)==:inside || return false
    c=4 .* vec(C)./scale
    all(side.*(heights+B*c) .> 256eps()*max(norm(c),1.)) || return false
    # A strictly positive directional derivative throughout the
    # convex hull of the boxes excludes local double roots. This
    # derivative is affine, so its minimum on a box is explicit.
    delta=hessian(c)*n
    return minimum(X*delta)+1>norm(delta,1)/(2scale)+TIE
end

# A large change of sampling speed can make the normal component
# look small relative to the total jump. For a single hinge, test
# whether its signed volume stays away from zero throughout the
# coordinate intervals at all sampled stations. H maps coefficients
# to points in units of the rounding step. Each row w of the map
# from samples to a derivative has uncertainty at most
# sqrt(3)*norm(w,1)/2 in Euclidean distance.
function persistent_jump(L,h,H,Y)
    L.diagonal && return false
    F=svd(H)
    F.S[end]>1.e-6*F.S[1] || return false
    W=F.V*Diagonal(1 ./ F.S)*F.U'
    u=L.knots[h]
    direction=0
    for m in eachindex(L.v)
        L.d[m]==L.rows[h] || continue
        v=L.v[m]
        D=zeros(3,13)
        k=0
        for i in 0:3, j in 0:3-i
            k+=1
            i>0 && (D[1,k]=i*u^(i-1)*v^j)
            j>0 && (D[2,k]=j*u^i*v^(j-1))
        end
        D[3,11:13].=(1.,v,v^2)
        B=D*W
        a,b,c=eachrow(B*Y)
        x,y,z=(norm(w,1)*sqrt(3)/2 for w in eachrow(B))
        det=dot(cross(a,b),c)
        bound=x*norm(cross(b,c))+y*norm(cross(c,a))+z*norm(cross(a,b))+
              x*y*norm(c)+y*z*norm(a)+z*x*norm(b)+x*y*z
        abs(det)>bound+TIE*norm(a)*norm(b)*norm(c) || return false
        direction==0 || direction==sign(det) || return false
        direction=Int(sign(det))
    end
    return direction!=0
end

function cusp_type(L,indices,H,C,Y,straight)
    # Evaluate the two one-sided tangents on the trace. The other
    # hinges contribute to the common part of the derivatives.
    for h in indices
        u=L.knots[h]
        high=0.
        direction=0
        for m in eachindex(L.v)
            L.d[m]==L.rows[h] || continue
            v=L.v[m]
            a=b=jump=Vec3(0.,0.,0.)
            k=0
            for i in 0:3, j in 0:3-i
                k+=1
                w=Vec3(C[k,:])
                i>0 && (a+=i*u^(i-1)*v^j*w)
                j>0 && (b+=j*u^i*v^(j-1)*w)
            end
            for l in indices
                x,y,z=Vec3(C[k+1,:]),Vec3(C[k+2,:]),Vec3(C[k+3,:])
                k+=3
                value=x+v*y+v^2*z
                if l==h
                    jump=value
                else
                    gap=u-L.knots[l]
                    a+=sign(gap)*value
                    b+=abs(gap)*(y+2v*z)
                end
            end
            normal=cross(a,b)
            norm(normal)>.5norm(a)*norm(b) || return :unknown
            # Both transverse tangents must advance across the line.
            dot(normal,cross(a+jump,b))>0 && dot(normal,cross(a-jump,b))>0 || return :unknown
            norm(jump)>0 || return :unknown
            ratio=dot(normal,jump)/(norm(normal)*norm(jump))
            high=max(high,abs(ratio))
            if abs(ratio)*SIMILAR>1
                direction==0 || direction==sign(ratio) || return :unknown
                direction=Int(sign(ratio))
            end
        end
        if high<=straight
            length(indices)==1 || return :unknown
            # A change of sampling speed alone needs no launch.
            if high<=TIE || straight_rulings(L.v,Y) || speed_change(L,h,Y,H)
                return :smooth
            end
        elseif direction==0
            length(indices)==1 && persistent_jump(L,h,H,Y) || return :unknown
        end
    end
    return :inside
end

function cusp_model(L,B,indices,Y,straight)
    H=hcat(B,(line_basis(L.s,L.v,L.knots[h],L.diagonal) for h in indices)...)
    C=zeros(size(H,2),size(Y,2))
    status=box_status(H,Y,C)
    status==:inside || return status
    return cusp_type(L,indices,H,C,Y,straight)
end

# Last, try a smooth turn of finite width instead of a kink. At
# each trial width project out the common cubic and solve for the
# three components of the bend. Minimizing a least squares residual
# only proposes a width. The original interval test must still pass
# on every coordinate. A failed search gives no exclusion.
function rounded_sheet(lines,B,Y)
    Q=svd(B).U
    residual=Y-Q*(Q'*Y)
    for r in 1:2
        L=lines[r]
        step=2/(maximum(L.d)-minimum(L.d))
        for u in L.knots
            function curve(logwidth)
                h=hypot.(L.s.-u,exp(logwidth))
                return hcat(h,h.*L.v,h.*L.v.^2)
            end
            function loss(w)
                H=curve(w)
                R=H-Q*(Q'*H)
                F=svd(R)
                F.S[end]>1.e-6*F.S[1] || return Inf
                return sum(abs2,residual-F.U*(F.U'*residual))
            end
            # At half a sample from the center, a narrower bend
            # already has more than 1/sqrt(2) of its limiting slope.
            # Such narrow turns cannot safely veto the local guess.
            lo,hi=log(step/2),log(2.)
            phi=(sqrt(5.)-1)/2
            a,b=hi-phi*(hi-lo),lo+phi*(hi-lo)
            fa,fb=loss(a),loss(b)
            for _ in 1:24
                if fa<fb
                    hi,b,fb=b,a,fa
                    a=hi-phi*(hi-lo)
                    fa=loss(a)
                else
                    lo,a,fa=a,b,fb
                    b=lo+phi*(hi-lo)
                    fb=loss(b)
                end
            end
            min(fa,fb)<=length(Y)/4 || continue
            # The least squares width need not minimize the largest
            # coordinate error. Test the surrounding octave at
            # progressively finer spacings in log width as well.
            center=fa<fb ? a : b
            for level in 0:6
                offsets=level==0 ? (0.,) : (-1.,1.)
                for sign in offsets
                    width=center+sign*ldexp(log(2.),1-level)
                    log(step/2)<=width<=log(2.) || continue
                    box_status(hcat(B,curve(width)),Y)==:inside && return true
                end
            end
        end
    end
    return false
end

# With a stride of three, halving differences need never give
# a unit vector. Try the remaining directions in increasing order
# of length. Check integer coordinates in this frame before the
# full fit to all the vertices.
function strided_axes(refs,fit)
    for i in sortperm(refs;by=v->dot(v,v))
        u=refs[i]
        iszero(u) && continue
        a=normalize(u)
        for j in eachindex(refs)
            i==j && continue
            c=cross(a,refs[j])
            norm(c)>.5 || continue
            c=normalize(c)
            R=hcat(a,cross(c,a),c)
            if all(v->norm(R'*v-round.(R'*v))<.125,refs)
                proposal=fit(R)
                isnothing(proposal) || return proposal
            end
        end
    end
    return nothing
end

# Match two observed directions with an integer pair of the same
# lengths and scalar product. The orthogonal frame takes a proposed
# integer pair to the two observations. Both signs of the normal are
# possible. Only a successful fit to the full mesh ends the search.
function match_pair(refs,fit,u,v,U,V)
    a=normalize(u)
    c=normalize(cross(u,v))
    b=cross(c,a)
    x=normalize(U)
    z=normalize(cross(U,V))
    y=cross(z,x)
    for normal in (z,-z)
        R=hcat(a,b,c)*hcat(x,y,normal)'
        all(w->norm(R'*w-round.(R'*w))<.125,refs) || continue
        proposal=fit(R)
        isnothing(proposal) || return proposal
    end
    return nothing
end

# Signed permutations let us write the first integer triple as
# x >= y >= z >= 0. For the second triple (i,j,k), choosing k fixes
# xi+yj and (xj-yi)^2. Test the two possible signs by exact division.
function oblique_axes(refs,fit)
    u=zero(Vec3)
    v=zero(Vec3)
    for w in refs
        iszero(w) && continue
        (iszero(u) || dot(w,w)<dot(u,u)) && (u=w)
    end
    iszero(u) && return nothing
    for w in refs
        norm(cross(u,w))>.5 || continue
        (iszero(v) || dot(w,w)<dot(v,v)) && (v=w)
    end
    iszero(v) && return nothing
    s,t,f=dot(u,u),dot(v,v),dot(u,v)
    # Round only when the products in the Gram determinant retain
    # fractional bits. This bounds both searches even on ill-conditioned data.
    s*t<=2.0^46 || return nothing
    n,m,d=round(Int64,s),round(Int64,t),round(Int64,f)
    maximum(abs,(n-s,m-t,d-f))<.125 && n*m>d*d || return nothing
    for z in 0:isqrt(n÷3), y in z:isqrt((n-z*z)÷2)
        x=isqrt(n-z*z-y*y)
        x*x+y*y+z*z==n || continue
        p=x*x+y*y
        U=Vec3(x,y,z)
        for k in -isqrt(m):isqrt(m)
            h=d-z*k
            D=p*(m-k*k)-h*h
            D>=0 || continue
            r=isqrt(D)
            r*r==D || continue
            for det in (r,-r)
                i,l=divrem(x*h-y*det,p)
                j,q=divrem(y*h+x*det,p)
                l==q==0 || continue
                result=match_pair(refs,fit,u,v,U,Vec3(i,j,k))
                isnothing(result) || return result
                r==0 && break
            end
        end
    end
    return nothing
end

# A rigid motion hides a coordinate grid but preserves the squared
# length of each side. Test the coarsest dyadic spacing consistent
# with all these lengths. This is only a proposal for a cubic grid.
function metric_spacing(m,lower,noise)
    length(m.edges)>=6 || return 0.
    step=Inf
    for (i,j) in m.edges
        d=m.points[i]-m.points[j]
        s=dot(d,d)
        s>0 || return 0.
        r=sqrt(s)
        tol=16noise*r
        step=min(step,ldexp(1.,exponent(r+16noise)))
        while step>lower
            square=step^2
            n=round(s/square)
            n>=1 && abs(s-square*n)<=tol && break
            step*=.5
        end
        step>lower || return 0.
    end
    return step
end

# In three dimensions an integer vector has all components even
# exactly when its squared length is divisible by four. Repeatedly
# halve differences within each of the eight parity classes. Two
# perpendicular unit vectors determine the axes up to permutation
# and sign. Roundoff in this search can only spoil the proposal.
function cubic_axes(V,fit=identity)
    refs=Vec3[]
    n2(v)=dot(v,v)
    a=zero(Vec3)
    while !isempty(V)
        empty!(refs)
        push!(refs,zero(Vec3))
        kept=0
        progress=false
        for v in V
            s=n2(v)
            s<.5 && continue
            if abs(s-1)<.25
                if iszero(a)
                    a=normalize(v)
                elseif abs(dot(v,a))<.25
                    c=normalize(cross(a,v))
                    return fit(hcat(a,cross(c,a),c))
                end
            end
            k=findfirst(u->mod(round(n2(v-u)),4)==0,refs)
            if isnothing(k)
                length(refs)<8 || return nothing
                push!(refs,v)
            else
                u=refs[k]
                if n2(u)>s
                    refs[k]=v
                    u,v=v,u
                end
                v=dot(v,u)<0 ? (v+u)/2 : (v-u)/2
                progress=true
                n2(v)>.5 || continue
                kept+=1
                V[kept]=v
            end
        end
        if !progress
            result=strided_axes(refs,fit)
            return isnothing(result) ? oblique_axes(refs,fit) : result
        end
        resize!(V,kept)
        for i in 2:length(refs)
            push!(V,refs[i])
        end
    end
    return nothing
end

# A length match alone is insufficient. Verify a common isometry
# from integer triples to every vertex before using any intervals.
function rotated_storage(m,lower,noise)
    step=metric_spacing(m,lower,noise)
    step>lower && noise<=step/1024 || return nothing
    V=[(m.points[i]-m.points[j])/step for (i,j) in m.edges]
    return cubic_axes(V,R->fit_storage(m,R,step,noise))
end

function fit_storage(m,axes,step,noise)
    x=first(m.points)
    for p in m.points
        w=axes'*(p-x)/step
        norm(w-round.(w))<.25 || return nothing
    end
    records=[round.(axes'*(p-x)/step) for p in m.points]
    # Fit the translation as well. Anchoring the least squares fit
    # at a single corner magnifies rounding errors on long patches.
    y=sum(m.points)/length(records)
    center=sum(records)/length(records)
    C=sum((m.points[i]-y)*(records[i]-center)' for i in eachindex(records))
    decomp=svd(Matrix(C))
    R=SMatrix{3,3}(decomp.U*decomp.Vt)
    for i in eachindex(records)
        fitted=R*(step*(records[i]-center))
        norm((m.points[i]-y)-fitted)<=32noise || return nothing
    end
    return (;step,records)
end

# If a trial squared spacing is an integer multiple d of the true
# one, the Gram determinant in trial units times d^3 is a square:
# it is the squared volume of an integer parallelepiped. Therefore
# the squarefree part of the determinant divides d.
function volume_factor(D,limit)
    D>0 || return 0
    factor=1
    p=2
    while true
        isqrt(D)^2==D && return factor
        while !iszero(rem(D,p)) && D>=Int128(p)^3
            p<=limit/factor || return 0
            p+=p==2 ? 1 : 2
        end
        # With all smaller primes removed, a nonsquare below p^3
        # is either prime or the product of two distinct primes.
        if D<Int128(p)^3
            D<=limit/factor || return 0
            return factor*Int(D)
        end
        p<=limit/factor || return 0
        odd=false
        while iszero(rem(D,p))
            D÷=p
            odd=!odd
        end
        odd && (factor*=p)
        p+=p==2 ? 1 : 2
    end
end

# A uniform change of units preserves ratios of scalar products.
# An edge and any difference of two edges still have integer
# coordinates in grid units. Use short nonzero differences so that
# the reference squared length contains few grid cells.
function scaled_storage(m,index,lower,noise)
    X=m.points[index]
    A=diff(X;dims=1)
    B=diff(X;dims=2)
    V=[m.points[j]-m.points[i] for (i,j) in m.edges]
    for changes in (diff(A;dims=1),diff(B;dims=2),diff(A;dims=2)), v in changes
        norm(v)>16noise && push!(V,v)
    end
    sort!(V;by=v->(dot(v,v),Tuple(v)))
    a=first(V)
    r=norm(a)
    r>lower && noise<=r/1024 || return nothing
    b=argmax(x->norm(cross(a,x)),V)
    n=cross(a,b)
    c=argmax(x->abs(dot(n,x)),V)
    abs(dot(n,c))>16noise*norm(n) || return nothing
    # If ||a||^2 = d h^2, each scalar product divided by ||a||^2
    # has a reduced denominator dividing d. An edge difference
    # uses at most four vertices. Allow 8 units of roundoff for
    # its length, including the three coordinate errors.
    base=dot(a,a)
    L=norm(last(V))
    # Retain fractional bits in products of two denominators.
    # A distinguishable metric also requires a squared step
    # above the product uncertainty on the longest vector.
    limit=min(2.0^23,base/max(lower,1024noise)^2,base/(16noise*L))
    d=1
    constraints=Tuple{Float64,Float64}[]
    for v in V, u in (v,a,b,c)
        y=abs(dot(v,u)/base)
        x=abs(y-round(y))
        tol=8noise*(norm(v)+norm(u)+2y*r)/base
        x>tol || continue
        k=denominator(rationalize(Int,x;tol))
        d=max(d,k)
        d<=limit || return nothing
        push!(constraints,(x,tol))
    end
    sort!(constraints)
    # At d, every fractional part must have an integer in
    # d * [x-tol,x+tol]. If the first integer above the lower
    # endpoint is too large, it bounds the next possible d.
    while true
        accepted=true
        for (x,tol) in constraints
            nearest=ceil(d*(x-tol))
            nearest<=d*(x+tol) && continue
            d=max(d+1,ceil(Int,nearest/(x+tol)))
            d<=limit || return nothing
            accepted=false
            break
        end
        accepted && break
    end
    # Refine with progressively longer vectors, then recheck every
    # scalar product against the same proposed spacing.
    q=base/d
    for v in V
        t=dot(v,v)
        tol=8noise*(norm(v)+t/r)/q
        tol<.5 && abs(t/q-round(t/q))<.125 || continue
        q=t/round(t/q)
        r=sqrt(t)
    end
    for v in V, u in (v,a,b,c)
        x=dot(v,u)/q
        tol=8noise*(norm(v)+norm(u)+2abs(x)*q/r)/q
        abs(x-round(x))<=min(tol,.125) || return nothing
    end
    # Six triple products of 40-bit entries fit in signed Int128.
    frame=hcat(a,b,c)
    G=round.(frame'*frame/q)
    maximum(abs,G)<=2.0^40 || return nothing
    u,v,w=eachcol(Int128.(G))
    D=dot(u,cross(v,w))
    factor=volume_factor(D,q/max(lower,1024noise)^2)
    factor>0 || return nothing
    q/=factor
    # Refine the length from a long vector. The full vertex fit
    # still has to confirm this single spacing and orientation.
    s=maximum(v->dot(v,v),V)
    step=sqrt(s/round(s/q))
    step>lower && noise<=step/1024 || return nothing
    for v in V
        d=dot(v,v)
        abs(d-step^2*round(d/step^2))<=32noise*sqrt(d) || return nothing
    end
    edges=[(m.points[i]-m.points[j])/step for (i,j) in m.edges]
    return cubic_axes(edges,R->fit_storage(m,R,step,noise))
end

# A mesh without a chart may have no edge nearly as short as the
# original coordinate step. Scalar products of any two edge vectors
# are integer multiples of the squared step, as are differences of
# those products. Use nearby products to get a short reference.
function product_interval(edges,lower,noise)
    # Bound the proposal cost on large meshes. All vertices still
    # have to pass a common fit. Sample across the length range.
    # The shortest edges on a tube may all be parallel.
    n=min(80,length(edges))
    sort!(edges;by=v->dot(v,v))
    V=length(edges)<=n ? edges : [edges[cld(i*length(edges),n)] for i in 1:n]
    L=norm(last(V))
    # An edge uses two stored vertices. Allow for the errors in
    # both dot products of a difference, including their evaluation.
    tol=8noise*L
    least=max(max(lower,1024noise)^2,4tol)
    L^2>least || return nothing
    values=[0.]
    for i in eachindex(V), j in 1:i
        push!(values,abs(dot(V[i],V[j])))
    end
    # On sparse meshes even adjacent products can differ by many
    # squared steps. Take successive differences of sorted values.
    # Each subtraction doubles the tolerance. Keep the observations
    # at every level to refine a short but noisy proposal.
    observations=Tuple{Float64,Float64}[]
    sort!(values)
    base,err=Inf,0.
    previous=values
    for t in (tol,2tol,4tol)
        gaps=sort!(filter(>(t),diff(previous)))
        isempty(gaps) && break
        # The same gap can recur with a larger error after another
        # difference. Minimize its upper bound so rounding the less
        # precise observation downward cannot displace a better one.
        if first(gaps)+t<base+err
            base,err=first(gaps),t
        end
        append!(observations,((g,t) for g in gaps))
        previous=gaps
    end
    isfinite(base) && base+err>least || return nothing
    append!(observations,((y,tol) for y in values if y>tol))
    # Merge the levels by magnitude. A large gap from a higher
    # difference can span many more cells than an original product.
    sort!(observations)
    # A gap can span more cells than the search allows. Subtract
    # the nearest whole multiple of it from another observation.
    # The remainder is also an integer multiple of the squared step.
    # A squared step larger than (r+e)/budget needs no more than
    # budget multiples for a remainder r with error e. A step above
    # 2e also admits at most one integer in the interval. Choose
    # the reference that minimizes the larger of these two bounds.
    budget=8192
    if base+err>budget*least
        ref,uncertainty=base,err
        best=max((base+err)/budget,2err)
        for (y,t) in observations
            k=round(y/ref)
            1<=k<=2.0^52 || continue
            r=abs(fma(-k,ref,y))
            e=t+k*uncertainty+eps(r)
            r-e>least || continue
            limit=max((r+e)/budget,2e)
            if limit<best
                base,err,best=r,e,limit
            end
        end
    end
    # If the least gap covers d squared steps, start with the
    # interval it permits. Each longer measurement must admit
    # an integer k. Where there are several, try the one nearest
    # the center. This bounded search only proposes a spacing.
    d=1
    while d<=budget && base+err>d*least
        lo,hi=max(least,(base-err)/d),(base+err)/d
        valid=true
        for (y,t) in observations
            k=max(1.,ceil((y-t)/hi))
            if k*lo>y+t
                d=max(d+1,ceil(Int,k*(base-err)/(y+t)))
                valid=false
                break
            end
            if (k+1)*lo<=y+t
                k=clamp(round(2y/(lo+hi)),k,floor((y+t)/lo))
            end
            lo=max(lo,(y-t)/k)
            hi=min(hi,(y+t)/k)
        end
        valid && return (lo+hi)/2
    end
    return nothing
end

function product_storage(m,V,lower,noise)
    q=product_interval(V,lower,noise)
    isnothing(q) && return nothing
    s=maximum(v->dot(v,v),V)
    s>=q/2 || return nothing
    step=sqrt(s/round(s/q))
    # The products of the sampled sides can share a factor. For
    # example, (1,1,0), (1,-1,0) and (0,0,2) give only even products
    # but the volume at the proposed squared step of two is not
    # integral. Use the same volume test as for a rectangular sheet.
    a=argmax(v->dot(v,v),V)
    b=argmax(v->norm(cross(a,v)),V)
    n=cross(a,b)
    c=argmax(v->abs(dot(n,v)),V)
    frame=hcat(a,b,c)
    G=frame'*frame/step^2
    if maximum(abs,G)<=2.0^40 && maximum(abs,G-round.(G))<.125
        i,j,k=eachcol(round.(Int128,G))
        D=dot(i,cross(j,k))
        if D>0
            factor=volume_factor(D,(step/max(lower,1024noise))^2)
            factor>0 || return nothing
            step/=sqrt(factor)
        end
    end
    step>lower && noise<=step/1024 || return nothing
    for i in eachindex(V)
        v=V[i]/step
        d=dot(v,v)
        abs(d-round(d))<.125 || return nothing
        V[i]=v
    end
    return cubic_axes(V,R->fit_storage(m,R,step,noise))
end

# An arbitrary triangulation gives the same metric constraints
# on a chord as on a side. For a sparse set of sides, try the
# remaining chords too. Bound the work even on disconnected input.
function unstructured_storage(m,lower,noise)
    length(m.edges)>=6 || return nothing
    X=m.points
    V=[X[i]-X[j] for (i,j) in m.edges]
    result=product_storage(m,V,lower,noise)
    if isnothing(result) && length(m.edges)<80 && length(X)<=32
        chords=[X[i]-X[j] for i in eachindex(X) for j in 1:i-1]
        return product_storage(m,chords,lower,noise)
    end
    return result
end

# The displacement of each edge vector between two rounded
# endpoints is at most sqrt(3)*step. Expand the cross product of
# the perturbed vectors and bound its two linear terms and the
# product of the displacements. A positive margin keeps the sign
# of the projected area throughout both coordinate intervals.
function resolved_corner(a,b,n,step)
    p,q=norm(a),norm(b)
    r=sqrt(3.)*step
    return dot(cross(a,b),n)>norm(n)*(r*(p+q+r)+TIE*p*q)
end

function stored_sheet(E,step,coarse,records=nothing,index=warped_grid(E.mesh))
    m=E.mesh
    isnothing(index) && return nothing
    p,q=size(index)
    # Use the same cell centers and units for the projection
    # and the subsequent surface fits.
    X=isnothing(records) ? m.points[index] : records[index]
    width=isnothing(records) ? step : 1.
    u=sum(X[end,:]-X[1,:])/q
    v=sum(X[:,end]-X[:,1])/p
    n=cross(u,v)
    norm(n)>.5norm(u)*norm(v) || return nothing
    # Every cell must project to a convex quadrilateral. Test both
    # diagonals, including the one omitted by the triangulation.
    for i in 1:p-1, j in 1:q-1, k in i:i+1, l in j:j+1
        a=X[i+1,l]-X[i,l]
        b=X[k,j+1]-X[k,j]
        resolved_corner(a,b,n,width) || return nothing
    end
    # The rounding intervals refer to the original axes. Only a
    # signed permutation and a common translation can be ignored.
    Y=[point[k]/width for point in vec(X), k in 1:3]
    Y .-= sum(Y;dims=1)./length(X)
    x,y,B=surface_family(p,q,3)
    smooth=box_status(B,Y)
    smooth==:unknown && return nothing
    ids=fill((0,0),length(m.points))
    for i in 1:p,j in 1:q
        ids[index[i,j]]=(i,j)
    end
    # A smooth cubic can accommodate arbitrarily small jumps too.
    # Keep the physical interpretation open on poorly resolved faces.
    plain=(;ids,axis=0,rows=Int[])
    smooth==:inside && return coarse ? plain : nothing
    lines=[sheet_lines(index,ids,m,r) for r in 1:4]
    axis=0
    tangent=false
    uncertain=false
    rows=Int[]
    for (r,L) in enumerate(lines)
        isempty(L.rows) && continue
        P=reduce(hcat,(L.s.^i.*L.v.^j for i in 0:3 for j in 0:3-i))
        for h in eachindex(L.rows)
            status=cusp_model(L,P,(h,),Y,E.settings.straight)
            status==:outside && continue
            # No orientation of the lookup grid is preferred. Check
            # every competing line before accepting a tangent fit.
            if status==:smooth
                tangent=true
            elseif status==:unknown
                uncertain=true
            else
                axis==0 || return nothing
                axis=r
                push!(rows,L.rows[h])
            end
        end
    end
    if axis==0
        coarse || return nothing
        # A change of speed can occur on a single smooth quadric.
        # Test the physical coordinates before a pair of putative
        # hinges can intercept that explanation.
        smooth_quadric(Y) && return plain
        uncertain && return nothing
        tangent && return plain
        # A sheet can have two separate parallel folds. Search on
        # both axes. A second admissible pair leaves the choice open.
        for r in 1:2
            L=lines[r]
            P=reduce(hcat,(L.s.^i.*L.v.^j for i in 0:3 for j in 0:3-i))
            for h in eachindex(L.rows), k in 1:h-1
                status=cusp_model(L,P,(k,h),Y,E.settings.straight)
                status==:outside && continue
                status==:inside && axis==0 || return nothing
                axis=r
                push!(rows,L.rows[k],L.rows[h])
            end
        end
        if axis==0
            return rounded_sheet(lines,B,Y) ? plain : nothing
        end
    elseif uncertain || tangent
        return nothing
    elseif coarse
        # A smooth quartic is a competing explanation.
        _,_,D=surface_family(p,q,4)
        box_status(D,Y)==:outside || return nothing
    end
    return (;ids,axis,rows)
end

# A different integer frame can have the same distances but
# different rounding intervals. Three independent displacements
# determine a frame. Group signed permutations of its axes.
function frame_key(M)
    cols=[Tuple(M[:,i]) for i in 1:3]
    return Tuple(sort!([min(v,map(-,v)) for v in cols]))
end

function grid_sheet(E,step,coarse,records,index)
    best=stored_sheet(E,step,coarse,records,index)
    (!coarse || isnothing(index) || (!isnothing(best) && best.axis==0)) && return best
    m=E.mesh
    X=isnothing(records) ? [x/step for x in m.points] : records
    X=X .- Ref(first(X))
    # Keep the scalar products of integer triples exact in Float64.
    all(x->norm(x)<2.0^24 && all(isinteger,x),X) || return best
    a=argmax(norm,X)
    b=argmax(x->norm(cross(a,x)),X)
    n=cross(a,b)
    c=argmax(x->abs(dot(n,x)),X)
    origin=hcat(a,b,c)'
    dot(Int128.(n),Int128.(c))!=0 || return best
    key=frame_key(origin)
    seen=Set([key])
    conflict=false
    function consider(R)
        axes=round.(origin*R)
        maximum(abs,axes)<2.0^24 || return nothing
        k=frame_key(axes)
        k in seen && return nothing
        Y=[round.(R'*x) for x in X]
        for i in eachindex(X)
            norm(Y[i])<2.0^24 && origin*X[i]==axes*Y[i] || return nothing
        end
        push!(seen,k)
        model=stored_sheet(E,step,true,Y,index)
        isnothing(model) && return nothing
        # A smooth fit already leaves every physical mark open.
        model.axis==0 && return model
        if isnothing(best)
            best=model
        elseif model.axis!=best.axis || model.rows!=best.rows
            conflict=true
        end
        return nothing
    end
    smooth=cubic_axes([X[i]-X[j] for (i,j) in m.edges],consider)
    isnothing(smooth) || return smooth
    return conflict ? nothing : best
end

function stored_votes!(exterior,model,E,coarse)
    for (e,(a,b)) in enumerate(E.mesh.edges)
        is_inner(E.mesh,e) || continue
        axis=model.axis
        k=sheet_index(model.ids[a],axis)
        ontrace=axis>0 && k==sheet_index(model.ids[b],axis) && k in model.rows
        if ontrace
            exterior[e]=3
        elseif coarse
            exterior[e]=-3
        end
    end
end
