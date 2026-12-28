# A scattered wall can retain two rims and one interior planar loop.
# Recover the ellipse centers, principal directions and area-normalized
# scale. Neither the rim vertex average nor a cap hub is a center.
function scattered_end(X,C,axis,tol)
    P=[X[i]-dot(axis,X[i]-C.center)*axis for i in C.cycle]
    f=SurfaceModels.ellipse_model(P,axis,tol)
    isnothing(f) && return nothing
    y=-(f.B\f.l)
    center=f.o+f.r*(y[1]*f.u+y[2]*f.w)
    H=f.B*(sign(tr(f.B))/sqrt(det(f.B)))
    e,V=eigen(Symmetric(Matrix(H)))
    e[1]>0 || return nothing
    u=V[1,1]*f.u+V[2,1]*f.w
    scale=sqrt(e[1])
    return (;center,u,scale,spread=f.r*(1-e[1]))
end

# Fit one side without using the loop. Do not let copies at the rim
# count as independent heights. Bound the change of the estimated
# derivative under a uniform bound on the radius residuals.
function scattered_slope(s,r,span,tol)
    length(s)>=4 || return nothing
    last=-Inf
    levels=0
    for v in sort(s)
        if v>last+2tol
            levels+=1
            last=v
        end
    end
    levels>=4 || return nothing
    t=s/span
    A=hcat(ones(length(t)),t,t.^2)
    F=svd(A)
    F.S[3]>sqrt(tol/abs(span))*F.S[1] || return nothing
    b=F\r
    maximum(abs,A*b-r)<=tol || return nothing
    # The quadratic must stay positive between samples.
    y=clamp(-b[2]/(2b[3]),0.,1.)
    min(b[1],sum(b))>tol || return nothing
    b[3]>0 && evalpoly(y,b)<=tol && return nothing
    w=F.U*(F.Vt[:,2]./F.S)
    return (;radius=b[1],slope=b[2]/span,error=tol*sum(abs,w)/abs(span))
end

# Require a single cover of the parameter cylinder. Every facet
# unwraps on a short angular arc with the same orientation. Together
# they must cover one revolution across the measured height.
function scattered_cover(faces,a,z,h)
    signed=0.
    for (i,j,k) in faces
        b=rem2pi(a[j]-a[i],RoundNearest)
        c=rem2pi(a[k]-a[i],RoundNearest)
        max(abs(b),abs(c),abs(b-c))<pi-sqrt(eps()) || return false
        d=b*(z[k]-z[i])-c*(z[j]-z[i])
        abs(d)>sqrt(eps())*h && (signed==0 || d*signed>0) || return false
        signed+=d
    end
    return abs(abs(signed)-4pi*h)<=sqrt(eps())*h
end

# Test a constant-aspect elliptical sweep with affine translation and
# the shortest constant rotation of its principal axes. Use all the
# off-loop observations without matching angular samples. A transition
# hidden entirely between samples is still possible. The loop supplies
# ray guesses only, never a definite physical mark.
function scattered_loft!(corners,E,planes,tol)
    m=E.mesh
    any(E.partial_contact) && return
    all(isnan,E.joints) || return
    pairs=SurfaceModels.cap_pairs(E,planes,tol)
    length(pairs)==1 || return
    L,R=only(pairs)
    X=m.points
    axis=normalize(L.axis-R.axis)
    h=dot(axis,R.center-L.center)
    h>200tol || return
    z=[dot(axis,x-L.center) for x in X]
    ids=findall(m.edges) do (i,j)
        2tol<z[i]<h-2tol && 2tol<z[j]<h-2tol && abs(z[i]-z[j])<=2tol
    end
    loop=SurfaceModels.simplecycle(m.edges[ids])
    isempty(loop) && return
    k=sum(i->z[i],loop)/length(loop)
    min(k,h-k)>100tol && all(i->abs(z[i]-k)<=tol,loop) || return
    faces=[p for (f,p) in enumerate(m.facets) if !(planes.byface[f] in (L.face,R.face))]
    side=falses(length(X))
    for p in faces, i in p
        side[i]=true
    end
    for (rim,c) in ((L.cycle,0.),(R.cycle,h),(loop,k))
        all(i->side[i] && abs(z[i]-c)<=tol,rim) || return
        count(i->side[i] && abs(z[i]-c)<=2tol,eachindex(X))==length(rim) || return
        z[rim].=c
    end
    all(p->!(minimum(i->z[i],p)<k<maximum(i->z[i],p)),faces) || return
    A=scattered_end(X,L,axis,tol)
    B=scattered_end(X,R,axis,tol)
    (isnothing(A) || isnothing(B)) && return
    u=A.u
    v=cross(axis,u)
    spread=min(A.spread,B.spread)
    if max(A.spread,B.spread)<=tol
        w=0.
        scale=1.
    else
        spread*abs(dot(u,B.u))>tol || return
        w=atan(dot(v,B.u)/dot(u,B.u))
        scale=sqrt(A.scale*B.scale)
    end
    a=zeros(length(X))
    radius=zeros(length(X))
    I=findall(side)
    for i in I
        t=z[i]/h
        0<=t<=1 || return
        p=X[i]-A.center-t*(B.center-A.center)
        x,y=dot(p,u),dot(p,v)
        sn,cs=sincos(w*t)
        U,V=(cs*x+sn*y)*scale,(cs*y-sn*x)/scale
        a[i]=atan(V,U)
        radius[i]=hypot(U,V)
    end
    scattered_cover(faces,a,z,h) || return
    δ=2tol/scale
    minimum(radius[I])>δ || return
    lo,hi=filter(i->z[i]<k,I),filter(i->z[i]>k,I)
    left=scattered_slope(z[lo].-k,radius[lo],-k,δ)
    right=scattered_slope(z[hi].-k,radius[hi],h-k,δ)
    (isnothing(left) || isnothing(right)) && return
    for b in (left,right)
        all(i->abs(radius[i]-b.radius)<=δ,loop) || return
    end
    abs(right.slope-left.slope)>left.error+right.error || return
    # Reject a continuous slope with independent quadratic and cubic
    # terms on the two sides, both for the radius and its square.
    g=z[I].-k
    l,r=min.(g,0.)/k,max.(g,0.)/(h-k)
    M=hcat(ones(length(I)),g/h,l.^2,l.^3,r.^2,r.^3)
    F=svd(M)
    F.S[6]>sqrt(δ/h)*F.S[1] || return
    y=radius[I]
    norm(y-M*(F\y))>sqrt(length(y))*δ || return
    q=y.^2
    norm(q-M*(F\q))>sqrt(length(q))*(2maximum(y)+δ)*δ || return
    corners[ids].=true
    return
end
