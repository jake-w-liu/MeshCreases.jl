# Test whether a polar radius of low angular order can explain a closed
# wall. The center and the shape of the reference ellipse are unknown.
# Translation and a symmetric traceless stretch supply four parameters.
# They replace the first two harmonics, which would be redundant at a
# circle. At least three extra samples are required at every order.
function polar_model(points,degree,tol,passes; limit=Inf)
    n=length(points)
    Y=points
    m=1+2(degree-2)
    A=ones(n,m)
    D=zeros(n,m)
    r=zeros(n)
    J=zeros(n,m+4)
    for _ in 1:passes
        for (i,p) in enumerate(Y)
            r[i]=norm(p)
            r[i]>100tol || return false
            θ=atan(p[2],p[1])
            for k in 3:degree
                s,c=sincos(k*θ)
                a=2k-4
                A[i,a],A[i,a+1]=c,s
                D[i,a],D[i,a+1]=-k*s,k*c
            end
        end
        F=svd(A)
        F.S[end]>1e-4F.S[1] || return false
        h=F\r
        residual=r-A*h
        derivative=D*h
        for i in eachindex(Y)
            x,y=Y[i]
            a,b=Y[i]/r[i]+(derivative[i]/r[i]^2)*Vec2(y,-x)
            J[i,1]=a
            J[i,2]=b
            J[i,3]=x*a-y*b
            J[i,4]=x*b+y*a
        end
        J[:,5:end].=-A
        G=svd(J)
        G.S[end]>1e-4G.S[1] || return false
        if maximum(abs,residual)<=tol
            # Require a positive radius everywhere, a single traversal,
            # and angular samples less than a half period apart.
            margin=h[1]
            for a in 2:2:m
                margin-=hypot(h[a],h[a+1])
            end
            margin>100tol || return false
            total=0.0
            for i in eachindex(Y)
                p,q=Y[i],Y[mod1(i+1,n)]
                step=atan(p[1]*q[2]-p[2]*q[1],dot(p,q))
                TIE<abs(step)<limit && degree*abs(step)<pi-TIE || return false
                total*step>=0 || return false
                total+=step
            end
            return abs(abs(total)-2pi)<=TIE
        end
        a,b,c,d=G\(-residual)
        hypot(c,d)<0.5 || return false
        update=@SMatrix [1+c d;d 1-c]
        Y=[update*p+Vec2(a,b) for p in Y]
        tol*=1-hypot(c,d)
    end
    return false
end

# An affine map can move, stretch, or rotate a cross section. Fit a
# common shape only if these maps account for every station. Carry
# the residual allowance back through all maps to the input units.
function polar_sweep(E,rows,tol; ellipse=false)
    # The order of the cap pair is arbitrary. With an even number of
    # rings, either middle section can supply the reference shape.
    n=length(rows.rings)
    a,b=cld(n,2),fld(n,2)+1
    return polar_reference(E,rows,tol,a;ellipse) || (a!=b && polar_reference(E,rows,tol,b;ellipse))
end

function polar_reference(E,rows,tol,anchor; ellipse=false)
    m=E.mesh
    n=length(first(rows.rings))
    n>=8 || return false
    X=m.points
    row=rows.rings[anchor]
    mean(row)=sum(i->X[i],row)/length(row)
    center=mean(row)
    p=X[argmax(i->norm(X[i]-center),row)]-center
    u=normalize(SurfaceModels.project(p,rows.axis))
    v=cross(rows.axis,u)
    function coordinates(ring)
        c=mean(ring)
        return [Vec2(dot(X[i]-c,u),dot(X[i]-c,v)) for i in ring]
    end
    points=coordinates(row)
    G=sum(p->p*p',points)
    det(G)>1e-6tr(G)^2 || return false
    invG=inv(G)
    bound=0.0
    for ring in rows.rings
        Y=coordinates(ring)
        H=sum(y*x' for (y,x) in zip(Y,points))*invG
        det(H)>1e-6sum(abs2,H) || return false
        all(i->norm(Y[i]-H*points[i])<=tol,1:n) || return false
        bound=max(bound,norm(H))
    end
    Q=eigen(Symmetric(Matrix(G)))
    W=Diagonal(sqrt.((n/2)./Q.values))*Q.vectors'
    Y=[Vec2(W*p) for p in points]
    limit=tol*sqrt(n/(2Q.values[end]))/bound
    if ellipse
        E.settings.passes >= 2 || return false
        return polar_model(Y,2,limit,E.settings.passes; limit=E.settings.steepest_turn-TIE)
    end
    for d in 2:min(E.settings.passes,div(n-4,2))
        polar_model(Y,d,limit,E.settings.passes) && return true
    end
    return false
end

# A polygonal section may repeat a corner at several orientations.
# The local uncertainty can then vary with the inclination of the
# generators. Pool the turn evidence for a ray only after verifying
# that every section is a translated and scaled copy, including all
# vertices and the locations of the intervening mesh edges.
function repeated_corners!(mask,E,rows,index,tol)
    for anchor in (first(rows.rings),last(rows.rings))
        corner_orbits!(mask,E,rows,index,tol,anchor)
    end
    return nothing
end

function corner_orbits!(mask,E,rows,index,tol,anchor)
    m=E.mesh
    X=m.points
    n=length(first(rows.rings))
    function centered(ring)
        c=sum(i->X[i],ring)/n
        return [X[i]-c for i in ring]
    end
    P=centered(anchor)
    energy=sum(x->dot(x,x),P)
    energy>n*(100tol)^2 || return
    normal=rows.axis
    area=sum(i->dot(normal,cross(P[i],P[mod1(i+1,n)])),1:n)
    normal=sign(area)*normal
    # Regular polygons already have a competing circular interpretation.
    period=0
    for k in 1:div(n,2)
        n%k==0 || continue
        s,c=sincospi(2k/n)
        if all(i->norm(P[mod1(i+k,n)]-c*P[i]-s*cross(normal,P[i]))<=tol,1:n)
            period=k
            break
        end
    end
    period>1 || return
    for ring in rows.rings
        Q=centered(ring)
        scale=sum(i->dot(P[i],Q[i]),1:n)/energy
        scale>0 && all(i->norm(Q[i]-scale*P[i])<=tol,1:n) || return
    end
    columns=[Int[] for _ in P]
    for (e,(i,j)) in enumerate(m.edges)
        k=index[i]
        k>0 && k==index[j] && rows.labels[i]!=rows.labels[j] || continue
        push!(columns[k],e)
    end
    all(v->length(v)==length(rows.rings)-1,columns) || return
    for k in 1:period
        orbit=columns[k:period:end]
        # Require one continuously resolved generator and a strict
        # majority over the whole orbit. Keep weak edges undecided.
        any(col->all(e->E.creases[e],col),orbit) || continue
        2sum(col->count(e->E.creases[e],col),orbit)>sum(length,orbit) || continue
        for col in orbit, e in col
            !E.flat[e] && abs(m.turns[e])>E.settings.certain*E.roundoff[e] && (mask[e]=true)
        end
    end
    return
end

# A changing shape need not be an affine image of any one ring.
# Fit periodic coordinates at equally spaced parameter values.
# For points p,q on the unit circle, |p^k-q^k| <= k |p-q|.
# If the first harmonic dominates this bound for every other
# harmonic together, the resulting section is simple and regular.
function varying_sections(E,rows,tol,station=0,tangents=nothing)
    n=length(first(rows.rings))
    d=min(E.settings.passes,(n-4)÷2)
    d>=2 || return false
    X=E.mesh.points
    axis=rows.axis
    # Do not select a particular chord. Both the starting sample
    # and the choice of the first cap are arbitrary.
    ref=abs(axis[1])<0.75 ? Vec3(1,0,0) : Vec3(0,1,0)
    a=normalize(cross(axis,ref))
    b=cross(axis,a)
    P=[Vec2(reverse(sincospi(2k*i/n))) for i in 1:n,k in 1:d]
    prior=nothing
    straight=falses(n)
    for (level,row) in enumerate(rows.rings)
        center=sum(i->X[i],row)/n
        Y=[Vec2(dot(X[i]-center,a),dot(X[i]-center,b)) for i in row]
        # Three collinear samples on consecutive rings support a
        # panel even when the same samples admit a smooth interpolant.
        # Each endpoint and the interior sample can move by tol.
        for i in 1:n
            u=Y[i]-Y[mod1(i-1,n)]
            v=Y[mod1(i+1,n)]-Y[i]
            flat=dot(u,v)>0 && abs(u[1]*v[2]-u[2]*v[1])<=2tol*norm(u+v)
            flat && straight[i] && return false
            straight[i]=flat
        end
        H=[sum(i->Y[i]*P[i,k]',1:n)*(2/n) for k in 1:d]
        all(i->norm(sum(k->H[k]*P[i,k],1:d)-Y[i])<=tol,1:n) || return false
        det(H[1])>0 || return false
        if !isnothing(prior)
            # Linear interpolation in the strip interpolates every
            # coefficient matrix. Use a fixed change of coordinates
            # on this entire strip so its midpoint first harmonic is
            # the identity, even for an oblong section. Bound deviations
            # at both ends and include the transformed error allowance.
            mid=(H[1]+prior[1])/2
            margin=2tol*d*(d+1)
            minimum(svdvals(mid))>margin || return false
            B=inv(mid)
            spread=opnorm(B*(H[1]-prior[1]))/2
            tail=sum(k->k*max(opnorm(B*H[k]),opnorm(B*prior[k])),2:d)
            spread+tail+margin*opnorm(B)<1 || return false
        end
        if level==station && !isnothing(tangents)
            # Use this derivative only if every ring and every
            # intervening strip passes the regularity check.
            for i in 1:n
                v=sum(k->k*H[k]*Vec2(-P[i,k][2],P[i,k][1]),1:d)
                tangents[i]=v[1]*a+v[2]*b
            end
        end
        prior=H
    end
    return true
end

# A kink in the paths of the vertices can be a change of sampling
# speed. Test whether the whole fitted velocity change is tangential.
# Testing only the sampled angles could alias a transverse oscillation.
function section_motion(axis,T,jump,d,margin,err)
    n=length(T)
    J=[Vec3(jump[3i-2],jump[3i-1],jump[3i]) for i in 1:n]
    signed(t,j)=dot(cross(axis,t),j)
    all(i->abs(signed(T[i],J[i]))<=err*norm(T[i]) &&
           abs(dot(axis,J[i]))<=err/2,1:n) || return nothing
    wave(k,s)=Vec2(reverse(sincospi(2k*s)))
    function series(V)
        center=sum(V)/n
        H=[sum(i->V[i]*wave(k,i/n)',1:n)*(2/n) for k in 1:d]
        return s->center+sum(k->H[k]*wave(k,s),1:d)
    end
    velocity=series(J)
    all(i->norm(velocity(i/n)-J[i])<=err/2,1:n) || return nothing
    tangent=series(T)
    # The determinant has degree at most 2d. Parseval on 4d+1
    # samples and Cauchy-Schwarz bound its supremum by the Euclidean
    # norm of those samples. The section test bounds the speed below
    # by margin, so division gives a bound on normal velocity.
    m=4d+1
    sum(i->abs2(signed(tangent(i/m),velocity(i/m))),1:m)<=(margin*err/2)^2 &&
        return :sliding

    # A change can look tangential at every node and still be
    # transverse inside an interval. Look for a witness on each
    # arc. The Fourier projection of node errors bounded by err
    # has pointwise norm at most sqrt(2d+1)*err by Parseval.
    allowance=sqrt(2d+1)*err
    function witness(s)
        t,j=tangent(s),velocity(s)
        return abs(signed(t,j))>norm(t)*allowance+margin*(norm(j)+allowance)
    end
    return BitVector(any(q->witness((i+q)/n),(.25,.5,.75)) for i in 1:n)
end

sliding_section(axis,T,jump,d,margin,err)=
    section_motion(axis,T,jump,d,margin,err)===:sliding

# Multiplying a tangent by a varying speed can exceed the angular
# order of either factor. Fit the scalar displacement along the
# central ring instead of truncating that product at the sample limit.
function moving_section(E,rows,tol,k,tangents)
    n=length(first(rows.rings))
    d=min(E.settings.passes,(n-4)÷2)
    d>=2 || return :none
    X=E.mesh.points
    axis=rows.axis
    ref=abs(axis[1])<0.75 ? Vec3(1,0,0) : Vec3(0,1,0)
    a=normalize(cross(axis,ref))
    b=cross(axis,a)
    origin=sum(i->X[i],rows.rings[k])/n
    project(i)=Vec2(dot(X[i]-origin,a),dot(X[i]-origin,b))
    P=[Vec2(reverse(sincospi(2l*i/n))) for i in 1:n,l in 1:d]
    Y=project.(rows.rings[k])
    H=[sum(i->Y[i]*P[i,l]',1:n)*(2/n) for l in 1:d]
    Q=[sum(l->H[l]*P[i,l],1:d) for i in 1:n]
    all(i->norm(Q[i]-Y[i])<=tol,1:n) || return :none
    margin=2tol*d*(d+1)
    det(H[1])>0 && minimum(svdvals(H[1]))>margin || return :none
    B=inv(H[1])
    tail=sum(l->l*opnorm(B*H[l]),2:d)
    safety=margin*opnorm(B)
    tail+safety<1 || return :none
    # In these coordinates the primary harmonic is the identity.
    # Bound the magnitude and chord Lipschitz constant of Q'.
    speed=1+tail
    change=1+sum(l->l^2*opnorm(B*H[l]),2:d)
    T=[sum(l->l*H[l]*Vec2(-P[i,l][2],P[i,l][1]),1:d) for i in 1:n]
    # In the normalized frame a normal displacement involves the
    # conjugate of a quarter turn by the first harmonic matrix.
    scale=opnorm(B*(@SMatrix [0. -1.; 1. 0.])*H[1])
    N=[Vec2(-v[2],v[1]) for v in T]
    function component(D)
        c=sum(D)/n
        V=[sum(i->D[i]*P[i,l],1:n)*(2/n) for l in 1:d]
        amplitude=abs(c)+sum(norm,V)
        variation=sum(l->l*norm(V[l]),1:d)
        return [c+sum(l->dot(V[l],P[i,l]),1:d) for i in 1:n],
               change*amplitude+speed*variation
    end
    kind=:tangential
    straight=falses(n)
    for (level,row) in enumerate(rows.rings)
        R=project.(row)
        for i in 1:n
            u=R[i]-R[mod1(i-1,n)]
            v=R[mod1(i+1,n)]-R[i]
            flat=dot(u,v)>0 && abs(u[1]*v[2]-u[2]*v[1])<=2tol*norm(u+v)
            flat && straight[i] && return :none
            straight[i]=flat
        end
        level==k && continue
        projection(V)=[dot(R[i]-Q[i],V[i])/dot(V[i],V[i]) for i in 1:n]
        along,budget=component(projection(T))
        rest=[R[i]-Q[i]-along[i]*T[i] for i in 1:n]
        if maximum(norm,rest)>tol
            normal,cost=component(projection(N))
            all(i->norm(rest[i]-normal[i]*N[i])<=tol,1:n) || return :none
            kind=:mixed
            budget+=scale*cost
        end
        # The product inequality bounds the change of each term.
        # Linear blends inherit the bound shared by their two ends.
        tail+budget+safety<1 || return :none
    end
    for i in 1:n
        tangents[i]=T[i][1]*a+T[i][2]*b
    end
    return kind
end
