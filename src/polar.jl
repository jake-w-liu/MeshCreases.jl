# Test whether a polar radius of low angular order can explain a closed
# wall. The center and the shape of the reference ellipse are unknown.
# Translation and a symmetric traceless stretch supply four parameters.
# They replace the first two harmonics, which would be redundant at a
# circle. At least three extra samples are required at every order.
function polar_model(points,degree,tol,passes)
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
                TIE<abs(step) && degree*abs(step)<pi-TIE || return false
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
function polar_sweep(E,rows,tol)
    # The order of the cap pair is arbitrary. With an even number of
    # rings, either middle section can supply the reference shape.
    n=length(rows.rings)
    a,b=cld(n,2),fld(n,2)+1
    return polar_reference(E,rows,tol,a) || (a!=b && polar_reference(E,rows,tol,b))
end

function polar_reference(E,rows,tol,anchor)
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
