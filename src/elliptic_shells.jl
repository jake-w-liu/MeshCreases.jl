# The global quadric can be much better resolved than the local
# fits. A polyhedron with the same vertices admits the same test.
# This is only a competing explanation for an undecided ray.
function sampled_ellipsoid(E,fit,joint,sections)
    m=E.mesh
    any(joint) && return false
    all(x->x in (:quadric,:unresolved),fit) || return false
    all(isnan,sections) && all(n->n[2]>0,m.neighbors) || return false
    limit=E.settings.steepest_turn
    maximum(abs,m.turns)+TIE<limit || return false
    used=falses(length(m.points))
    for (i,j) in m.edges
        used[i]=used[j]=true
    end
    ids=findall(used)
    length(ids)>=12 && length(ids)-length(m.edges)+length(m.facets)==2 || return false
    q=SurfaceModels.quadric(m.points,ids,E.resolution)
    origin=zero(Vec3)
    W=@SMatrix [1. 0. 0.;0. 1. 0.;0. 0. 1.]
    retry=isnothing(q) || !any(==(:quadric),fit)
    if retry
        # Equalize the three measured spreads before fitting. Noise
        # grows by at most the inverse of the smallest spread. A nearly
        # flat point cloud cannot supply a well-resolved third axis.
        origin=sum(i->m.points[i],ids)/length(ids)
        C=zero(W)
        for i in ids
            v=m.points[i]-origin
            C+=v*v'
        end
        B=eigen(Symmetric(Matrix(C/length(ids))))
        lo=first(B.values)
        lo>max((100*E.resolution)^2,eps()*last(B.values)) || return false
        W=SMatrix{3,3,Float64}(B.vectors*Diagonal(inv.(sqrt.(B.values)))*B.vectors')
        points=[W*(m.points[i]-origin) for i in ids]
        q=SurfaceModels.quadric(points,eachindex(points),E.resolution/sqrt(lo))
        isnothing(q) && return false
    end
    H=copysign(1.,q.H[1,1])*q.H
    idx=SVector(1,2,3)
    F=cholesky(Symmetric(Matrix(H[idx,idx]));check=false)
    issuccess(F) || return false
    b=H[idx,4]
    center=Vec3(F\(-b))
    size2=-H[4,4]-dot(b,center)
    size2>0 || return false
    warp=SMatrix{3,3,Float64}(F.U)/sqrt(size2)
    gradient=(warp*W)'
    # When the local support or the original rank test fails,
    # require roundoff-scale agreement also in physical distance.
    # The first-order distance to radius one is the radial error
    # divided by the length of the physical gradient.
    span=retry ? maximum(i->norm(m.points[i]-origin),ids) : 0.
    tol=retry ? 1e-10 : q.tol
    Y=Vector{Vec3}(undef,length(m.points))
    for i in ids
        v=warp*((W*(m.points[i]-origin)-q.origin)/q.unit-center)
        radius=norm(v)
        abs(radius-1)<=tol || return false
        Y[i]=v/radius
        if retry
            abs(radius-1)*q.unit<=128eps()*span*norm(gradient*Y[i]) || return false
        end
    end
    cut=cos(limit/2)+TIE
    physical=max(0.,cos(limit))+TIE
    total=0.
    for (i,j,k) in m.facets
        a,b,c=Y[i],Y[j],Y[k]
        n=cross(b-a,c-a)
        d=dot(a,n)
        !iszero(d) && total*d>=0 || return false
        # An obtuse triangle may fit a smaller cap whose diameter
        # joins two vertices. Every vertex must lie in the same cap.
        obtuse=abs(d)<=cut*norm(n)
        if obtuse
            covered=false
            for (p,r,s) in ((a,b,c),(b,c,a),(c,a,b))
                t=p+r
                h=norm(t)
                if h>2cut && dot(t,s)>cut*h
                    covered=true
                    break
                end
            end
            covered || return false
        end
        # Without the original local evidence, also require each
        # physical facet normal to agree with all three endpoint
        # normals. The outward direction is fixed by the sphere.
        if retry || obtuse
            u,v=m.points[j]-m.points[i],m.points[k]-m.points[i]
            N=sign(d)*cross(u,v)
            L=norm(N)
            # The largest two lengths give a bound independent of
            # the indexing of the three vertices.
            x,y,z=norm(u),norm(v),norm(v-u)
            L>2*E.resolution*(x+y+z-min(x,y,z)+2*E.resolution) || return false
            for t in (a,b,c)
                g=gradient*t
                dot(N,g)>physical*L*norm(g) || return false
            end
        end
        total+=2atan(d,1+dot(a,b)+dot(b,c)+dot(c,a))
    end
    return abs(abs(total)-4pi)<sqrt(eps())
end

# For c = |cos θ| and width w, a rounded ramp has value
# D(c) = (hypot(c,w)-w)/(hypot(1,w)-w). Fit axial scale and width
# jointly, starting from the sharp fit. A smooth alternative must
# agree at every sample, with resolvable departure from the sharp law.
function rounded_polar_law(u,t,k,p,limit)
    ids=findall(!iszero,t)
    g(q)=p==1 ? sqrt(q) : q
    slope(q)=p==1 ? .5/sqrt(q) : 1.
    J=zeros(length(ids),2)
    res=zeros(length(ids))
    w=0.
    for _ in 1:8
        b=g(k)-1
        h=hypot(1.,w)
        for (j,i) in enumerate(ids)
            q=u[i]+k*t[i]^2
            q>0 || return false
            c=t[i]*sqrt(k/q)
            r=hypot(c,w)
            d=c^2*(h+w)/(r+w)
            res[j]=g(q)-1-b*d
            J[j,1]=slope(q)*t[i]^2-slope(k)*d-b*(h+w)*c^2*u[i]/(2r*k*q)
            J[j,2]=b*d*(1/r-1/h)
        end
        if maximum(abs,res)<=limit
            return abs(b)*w>8limit
        end
        F=qr(J)
        minimum(abs,diag(F.R))>sqrt(eps())*norm(J) || return false
        dk,dw=F\res
        k-=dk
        w-=dw
        0.5<k<2 && 0<w<1 || return false
    end
    return false
end

# A rounded shoulder can agree with an extrapolated fold except
# near its center. Determine a transverse ellipse from the central
# ring alone and measure its scatter. At this stricter precision
# require a polynomial in axial distance or a linear radial trend
# in direction cosine. For q=r²=u+kt², u is the squared transverse
# radius and t the absolute axial coordinate scaled to one at the
# poles. If r^p is affine in |cos θ|, then
# sqrt(q)*(r^p-1)=t*sqrt(k)*(k^(p/2)-1).
function supported_polar_law(A,t,residual,a,tol)
    ring=findall(iszero,t)
    B=A[:,1:3]
    F=qr(B[ring,:])
    minimum(abs,diag(F.R))>sqrt(eps())*norm(F.R) || return :unknown
    c=F\ones(length(ring))
    c[1]>0 && 2c[1]*c[3]>c[2]^2 || return :unknown
    u=B*c
    noise=maximum(i->abs(u[i]-1),ring)
    limit=min(tol,max(512eps(),8noise))
    noise<=limit || return :unknown
    maximum(abs,residual)<=limit && return :sharp
    minimum(u)<=limit^2 || return :unknown
    # Bracket a moderate radial change. Check every sample after
    # solving for the axial scale.
    rounded=false
    for p in (1,2)
        f(q)=p==1 ? q-sqrt(q) : (q-1)*sqrt(q)
        balance(k)=sum(i->f(max(0.,u[i]+k*t[i]^2))-t[i]*f(k),eachindex(t))
        l,h=0.5,2.
        balance(l)>0 && balance(h)<0 || continue
        while nextfloat(l)<h
            k=l+(h-l)/2
            l<k<h || break
            balance(k)>0 ? (l=k) : (h=k)
        end
        b=f(l)
        a*b<0 && maximum(i->abs(f(max(0.,u[i]+l*t[i]^2))-t[i]*b),eachindex(t))<=limit && return :sharp
        a*b<0 && rounded_polar_law(u,t,l,p,limit) && (rounded=true)
    end
    return rounded ? :smooth : :unknown
end

# A closed surface can have a kink along an elliptical section.
# In principal coordinates with that section at z=0, test whether
# the squared transverse radius is a single polynomial in |z|.
# The linear coefficient gives the derivative jump. After projection
# onto the other columns, require that even a bounded perturbation of
# every residual cannot account for that coefficient.
function equatorial_kink(x,y,t,tol,certain)
    z=t.^2
    A=hcat(x.^2,sqrt(2.)*x.*y,y.^2,z,z.*t,z.^2)
    function estimate(A)
        F=qr(hcat(A,t))
        minimum(abs,diag(F.R))>sqrt(eps())*norm(t) || return nothing
        q=Matrix(F.Q)[:,end]
        return F\ones(length(t)),tol*sum(abs,q)/abs(F.R[end,end])
    end
    fit=estimate(A)
    isnothing(fit) && return :unknown
    p,err=fit
    a=p[end]
    abs(a)>certain*err || return :unknown
    # Require a positive definite section and positive interior
    # Bernstein coefficients for the squared radius. The extreme
    # samples constrain the last coefficient up to the residual.
    p[1]>0 && 2p[1]*p[3]>p[2]^2 || return :unknown
    for i in 1:3
        r=1-i*a/4-binomial(i,2)*p[4]/6-binomial(i,3)*p[5]/4
        r>tol || return :unknown
    end
    residual=1 .- a*t .- A*p[1:end-1]
    maximum(abs,residual)<=tol || return :unknown
    model=supported_polar_law(A,t,residual,a,tol)
    model===:sharp || return model
    # The next two orders test extrapolation from clustered samples.
    expanded=estimate(hcat(A,t.^5,t.^6))
    isnothing(expanded) && return :unknown
    alt,margin=expanded
    sign(a)*alt[end]>margin || return :unknown
    # Rounding a corner can shift just the samples closest to it.
    if norm(residual)>sqrt(length(t))*tol/max(1.,certain)
        ring=Float64.(iszero.(t))
        Q=Matrix(qr(hcat(A,t)).Q)
        ring-=Q*(Q'*ring)
        norm(ring)>sqrt(eps()) || return :unknown
        away=residual-ring*(dot(ring,residual)/dot(ring,ring))
        SIMILAR*norm(away)>norm(residual) || return :unknown
    end
    return :sharp
end

function equatorial_edges!(corners,varying,E,fit,joint,sections)
    m=E.mesh
    any(joint) && return
    # The global radial law can be determined even when no vertex
    # has enough neighbors for a local quadratic fit.
    any(x->x in (:panel,:boundary,:subdivision),fit) && return
    all(isnan,sections) && all(n->n[2]>0,m.neighbors) || return
    used=falses(length(m.points))
    for (i,j) in m.edges
        used[i]=used[j]=true
    end
    ids=findall(used)
    length(ids)-length(m.edges)+length(m.facets)==2 || return
    origin=sum(i->m.points[i],ids)/length(ids)
    X=[p-origin for p in m.points]
    C=sum(i->X[i]*X[i]',ids)/length(ids)
    vals,V=eigen(Symmetric(Matrix(C)))
    tol=4E.resolution
    vals[1]>tol^2 || return
    winner=nothing
    for k in 1:3
        gap=minimum(j->j==k ? Inf : abs(vals[k]-vals[j]),1:3)
        gap>tol*E.size || continue
        axis=Vec3(V[:,k])
        z=[dot(axis,p) for p in X]
        level=abs.(z).<=tol
        count(i->level[i],ids)>=6 || continue
        all(i->level[i] || abs(z[i])>4tol,ids) || continue
        rim=Int[]
        valid=true
        for (e,(i,j)) in enumerate(m.edges)
            if level[i] && level[j]
                push!(rim,e)
            elseif !level[i] && !level[j] && z[i]*z[j]<0
                valid=false
                break
            end
        end
        valid && length(SurfaceModels.simplecycle(m.edges[rim]))==count(i->level[i],ids) || continue
        z[level].=0.
        t=abs.(z[ids])
        h=maximum(t)
        high=maximum(z[i] for i in ids)
        low=minimum(z[i] for i in ids)
        h>100tol && abs(high+low)<=tol || continue
        t/=h
        enough=true
        for sign in (-1,1)
            samples=sort!([sign*z[i]/h for i in ids if sign*z[i]>=0])
            maximum(diff(samples))<0.5 || (enough=false)
        end
        enough || continue
        u,v=Vec3(V[:,mod1(k+1,3)]),Vec3(V[:,mod1(k+2,3)])
        x=[dot(u,X[i]) for i in ids]
        y=[dot(v,X[i]) for i in ids]
        w=min(maximum(abs,x),maximum(abs,y),h)
        w>100tol || continue
        choice=equatorial_kink(x/w,y/w,t,tol/w,E.settings.certain)
        choice===:unknown && continue
        isnothing(winner) || return
        winner=(rim,choice)
    end
    isnothing(winner) && return
    rim,choice=winner
    marks=choice===:sharp ? corners : varying
    marks[rim].=true
    # Between the equator and either extreme, a single regular
    # profile and a local quadric both explain these turns.
    for e in eachindex(fit)
        fit[e]===:quadric && !corners[e] &&
            abs(m.turns[e])+TIE<E.settings.steepest_turn && (varying[e]=true)
    end
    return
end
