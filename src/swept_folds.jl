module SweptSections
using LinearAlgebra
using ..MeshCreases: check_mesh, panel_incidence, Vec3, input_float

# One triangulated disk, one boundary, m by n cells. The fit uses
# both swept boundaries and tests every intervening vertex.
function rim(P,X,nfaces)
    all(v in (:seam,:crease,:boundary) for v in P.kind) || return nothing
    any(t->0 in t,P.sides) && return nothing
    used=BitSet()
    adj=Dict{Int,Vector{Int}}()
    for (i,(u,v)) in enumerate(P.edges)
        push!(used,u,v)
        P.kind[i]===:boundary || continue
        push!(get!(adj,u,Int[]),v)
        push!(get!(adj,v,Int[]),u)
    end
    length(used)+nfaces==length(P.edges)+1 || return nothing
    b=length(adj)
    b>=18 && iseven(b) && iseven(nfaces) || return nothing
    all(length(row)==2 for row in values(adj)) || return nothing
    h=b÷2
    diff=Int128(h)*h-2Int128(nfaces)
    diff>=0 || return nothing
    d=Int(isqrt(diff))
    Int128(d)*d==diff && iseven(h+d) || return nothing
    m,n=(h+d)÷2,(h-d)÷2
    m>=7 && n>=2 || return nothing
    start=argmin(k->Tuple(X[k]),keys(adj))
    u,v=adj[start]
    chain=Int[start,isless(Tuple(X[u]),Tuple(X[v])) ? u : v]
    for i in 2:b
        a,c=adj[last(chain)]
        w=a==chain[i-1] ? c : a
        (w==start)==(i==b) || return nothing
        i<b && push!(chain,w)
    end
    return (;used,chain,m,n)
end

# Quadratic least squares on equally spaced boundary stations. With
# the abscissae centered, 1, z and z²-mean(z²) are orthogonal.
function parabola(C,step)
    n=length(C)
    mean=step*(n-1)/2
    variance=(Float64(n)^2-1)/12
    u=v=w=zero(Vec3)
    s=q=0.
    for i in eachindex(C)
        z=(i-1)*step-mean
        r=z*z-variance
        u+=C[i]
        v+=z*C[i]
        w+=r*C[i]
        s+=z*z
        q+=r*r
    end
    a,b,c=u/n,v/s,w/q
    return (a-mean*b+(mean*mean-variance)*c,b-2mean*c,c)
end
point(P,t)=P[1]+t*(P[2]+t*P[3])
deriv(P,t)=P[2]+2t*P[3]

function branch_pair(C,S,tol)
    hits=findall(i->norm((C[i+3]-C[i])-3*(C[i+2]-C[i+1]))>8tol,1:length(C)-3)
    length(hits)>=2 || return nothing
    k=last(hits)
    k-first(hits)==2 && 4<=k<=length(C)-4 || return nothing
    L=parabola(view(C,k:-1:1),-1)
    R=parabola(view(C,k+1:length(C)),1)
    all(norm(C[i]-point(L,i-k))<=tol for i in 1:k) || return nothing
    all(norm(C[i]-point(R,i-k-1))<=tol for i in k+1:length(C)) || return nothing
    delta=L[1]-point(R,-1)
    h=point(L,1)-R[1]-delta
    norm(h)>64tol || return nothing
    a,c=dot(L[3]-R[3],h)/dot(h,h),dot(delta,h)/dot(h,h)
    abs(a)<1 && -1<c<0 || return nothing
    b=1-a
    det=b*b-4a*c
    det>0 || return nothing
    t=-2c/(b+sqrt(det))
    min(t,1-t)*norm(h)*(1-abs(a))>16tol || return nothing
    shift=point(L,t)-point(R,t-1)
    norm(shift)<=tol || return nothing
    L=(L[1]-shift/2,L[2],L[3])
    R=(R[1]+shift/2,R[2],R[3])
    U=normalize(S)
    V=C[end]-C[1]
    V-=dot(V,U)*U
    norm(V)>64tol || return nothing
    A=normalize(V)
    B=cross(U,A)
    a0,b0=1-k,length(C)-k-1
    for v in (deriv(L,a0),deriv(L,t),deriv(R,t-1),deriv(R,b0))
        dot(A,v)>64tol || return nothing
    end
    dot(R[1]-L[1],A)>64tol || return nothing
    return (;L,R,A,U,B,S,k,t,a0,b0)
end

# Reject folds in the projected triangulation. Give every face its
# positive projected orientation before comparing the two uses of a side.
function oriented(X,F,P,fit,tol)
    track=zeros(Int8,length(P.edges))
    for (f,face) in enumerate(F)
        a,b,c=map(i->X[i],face)
        # At a skinny triangle a cyclic change of the leading
        # vertex can almost double the sum of its incident lengths.
        # Fix the order in space, test the largest sum, then restore
        # the winding when comparing adjacent triangles.
        sign=1
        if isless(Tuple(b),Tuple(a))
            a,b=b,a
            sign=-sign
        end
        if isless(Tuple(c),Tuple(b))
            b,c=c,b
            sign=-sign
        end
        if isless(Tuple(b),Tuple(a))
            a,b=b,a
            sign=-sign
        end
        e,h=b-a,c-a
        x,y,z=norm(e),norm(h),norm(c-b)
        area=sign*dot(cross(e,h),fit.B)
        abs(area)>4tol*max(x+y,y+z,x+z) || return false
        for j in 1:3
            k=P.sides[f][j]
            dir=(face[j]<face[mod1(j+1,3)])==(area>0) ? Int8(1) : Int8(-1)
            track[k]==dir && return false
            track[k]=dir
        end
    end
    true
end

# Invert the increasing transverse projection of one quadratic arc.
function project_time(P,A,x,lo,hi)
    x<=dot(point(P,lo),A) && return Float64(lo)
    x>=dot(point(P,hi),A) && return Float64(hi)
    a,b,c=dot(P[3],A),dot(P[2],A),x-dot(P[1],A)
    d=b*b+4a*c
    d>0 && b>0 || return nothing
    return clamp(2c/(b+sqrt(d)),lo,hi)
end
function samples(X,P,used,g,n,tol)
    x0,x1=dot(g.A,g.L[1]),dot(g.A,g.R[1])
    rail=(Tuple{Float64,Int}[],Tuple{Float64,Int}[])
    uv=fill((NaN,NaN),length(X))
    residual=0.
    for i in used
        x=dot(X[i],g.A)
        r=abs(x-x0)<=tol ? 1 : abs(x-x1)<=tol ? 2 : 0
        s=if r>0
            Float64(r-1)
        elseif x<x0
            project_time(g.L,g.A,x,g.a0,0)
        elseif x>x1
            v=project_time(g.R,g.A,x,0,g.b0)
            isnothing(v) ? nothing : 1+v
        else
            return nothing
        end
        isnothing(s) && return nothing
        site=s<=0 ? point(g.L,s) : point(g.R,s-1)
        u=X[i]-site
        y=clamp(dot(u,g.U),0.,norm(g.S))
        residual=max(residual,norm(u-y*g.U))
        residual<=tol || return nothing
        uv[i]=(s,y/norm(g.S))
        r>0 && push!(rail[r],(y,i))
    end
    sides=Dict(e=>i for (i,e) in enumerate(P.edges))
    ids=(Int[],Int[])
    for k in 1:2
        line=sort!(rail[k])
        length(line)==n+1 || return nothing
        line[1][1]<=tol && norm(g.S)-line[end][1]<=tol || return nothing
        for i in 1:n
            line[i+1][1]-line[i][1]>4tol || return nothing
            e=get(sides,minmax(line[i][2],line[i+1][2]),0)
            e>0 && P.kind[e]!==:boundary || return nothing
            push!(ids[k],e)
        end
    end
    (;ids,uv)
end


const Rat=Rational{BigInt}
exact(v)=Rat.(v)

# Compute projected distances on the returned coordinates. The
# world offset can discard a fraction of an ulp from either probe.
function clearance(designs,axis,scale,exactgap2)
    normal=exact(axis)
    points=map(d->map(exact,d.probes),designs)
    delta(i,j)=max(abs(dot(normal,points[i][1]-points[j][1])),
                   abs(dot(normal,points[i][2]-points[j][2])))
    d=minimum(delta(i,j) for i in 2:4 for j in 1:i-1)
    limit=min(exactgap2,d*d/dot(normal,normal))
    limit>(4Rat(scale))^2 || return 0.
    # Projected lengths divided by the requested tolerance remain
    # representable even for very large and very small models.
    bound=scale*sqrt(input_float(limit/Rat(scale)^2))
    isfinite(bound) || return 0.
    while bound>0 && Rat(bound)^2>limit
        bound=prevfloat(bound)
    end
    bound
end


# The fitted points and velocities stored in section define exact
# rational quadratics. Test their derivative jumps, including the
# two ends of each bridge. Squaring twice compares the transverse
# area to 16*tol*|span|*(|v|+|w|) without square roots.
function resolved(D,v,w,limit)
    d=dot(D,cross(v,w))
    a,b=dot(v,v),dot(w,w)
    h=d^2/((16limit)^2*dot(D,D))-a-b
    h>0 && h^2>4a*b
end

function witnesses(c,g,offset,tol,f)
    a=Rat(g.t*f)
    b=Rat(1-(1-g.t)*f)
    0<a<c.r<b<1 || return nothing
    left(x)=c.origin+(x-c.r)*(c.U[1]+(x-c.r)*c.U[2])
    right(x)=c.origin+(x-c.r)*(c.V[1]+(x-c.r)*c.V[2])
    velocity(U,x)=U[1]+2*(x-c.r)*U[2]
    positions=((c.r,c.r),(zero(Rat),one(Rat)),(zero(Rat),b),(a,one(Rat)))
    limit=Rat(offset(tol))
    for (x,y) in positions
        v,w=velocity(c.U,x),velocity(c.V,y)
        if x==y
            resolved(c.D,v,w,limit) || return nothing
        else
            d=right(y)-left(x)
            resolved(c.D,v,d,limit) && resolved(c.D,d,w,limit) || return nothing
        end
    end
    # At each selected station, any one of the four models either
    # passes through that point or follows a chord. Intersect each
    # chord with the same transverse plane.
    function level(p)
        x=dot(c.A,p)
        sites=map(positions) do (s,t)
            l,h=left(s),right(t)
            v=h-l
            dot(l,c.A)<x<dot(h,c.A) ? l+((x-dot(l,c.A))/dot(v,c.A))*v : p
        end
        z=map(u->dot(c.D,u),sites)
        lo,hi=maximum(z),minimum(z)+dot(c.D,c.D)
        hi>lo && (hi-lo)^2>(16limit)^2*dot(c.D,c.D) || return nothing
        y=(hi+lo)/2
        return map(p->p+((y-dot(p,c.D))/dot(c.D,c.D))*c.D,sites)
    end
    v,w=level(left(a)),level(right(b))
    (isnothing(v) || isnothing(w)) && return nothing
    # Use the same reported direction for both the exact and rounded sites.
    axis=exact(g.B)
    separation2=minimum(max(dot(axis,v[i]-v[j])^2,dot(axis,w[i]-w[j])^2)
                        for i in 2:4 for j in 1:i-1)/dot(axis,axis)
    separation2>(4limit)^2 || return nothing
    trace(p)=(input_float.(p),input_float.(p+c.D))
    designs=ntuple(4) do i
        p,q=positions[i]
        lines=p==q ? (trace(left(p)),) : (trace(left(p)),trace(right(q)))
        (;interval=(input_float(p),input_float(q)),folds=lines,
          probes=(input_float.(v[i]),input_float.(w[i])))
    end
    all(all(all(isfinite,x) for x in d.probes) &&
        all(all(all(isfinite,x) for x in e) for e in d.folds) for d in designs) || return nothing
    # Use the smaller clearance before and after rounding to world coordinates.
    gap=clearance(designs,g.B,offset(tol),separation2)
    gap>4offset(tol) || return nothing
    (;normal=g.B,neither=designs[1],both=designs[2],first_only=designs[3],
      second_only=designs[4],separation=gap)
end

# An end of the bridge can meet a branch tangentially. For a fixed
# end the projected tangent determinant is quadratic in the other
# station. Try both quarters if the midpoint fails a check.
function alternatives(c,g,offset,tol)
    middle=witnesses(c,g,offset,tol,0.5)
    isnothing(middle) || return middle
    low=witnesses(c,g,offset,tol,0.25)
    high=witnesses(c,g,offset,tol,0.75)
    isnothing(low) && return high
    isnothing(high) && return low
    low.separation>=high.separation ? low : high
end

# Interpret the returned section as two exact quadratics with a
# common meeting point. For parameter u on either side of t,
# P(u,z) = meeting + (u-t)*velocity + (u-t)^2*curvature + z*span.
# No sample lies strictly between u=0 and u=1. A change of section
# inside this interval therefore preserves every fitted sample.
function chart(g,offset,restore,X,used,uv,F,P,tol)
    t=g.t
    scale(v)=offset.(v)
    meeting=restore(point(g.L,t))
    span=scale(g.S)
    first=(scale(deriv(g.L,t)),scale(g.L[3]))
    second=(scale(deriv(g.R,t-1)),scale(g.R[3]))
    all(all(isfinite,p) for p in (meeting,span,first...,second...)) || return nothing
    lo,hi=g.a0,1+g.b0
    data=(;meeting,t,span,first,second,domain=(lo,hi),transverse=g.A)
    origin=exact(meeting)
    D=exact(span)
    A=exact(data.transverse)
    N=cross(D,A)
    A=cross(N,D)
    U,V=map(exact,first),map(exact,second)
    r=Rat(t)
    iszero(dot(N,N)) && return nothing
    for v in (U[1]+2*(lo-r)*U[2],U[1],V[1],V[1]+2*(hi-r)*V[2])
        dot(A,v)>0 || return nothing
    end
    location(W,h)=origin+h*(W[1]+h*W[2])
    distance2=zero(Rat)
    for i in used
        u,z=uv[i]
        (lo<=u<=0 || 1<=u<=hi) && 0<=z<=1 || return nothing
        position=location(u<=0 ? U : V,Rat(u)-r)+Rat(z)*D
        diff=exact(X[i])-position
        distance2=max(distance2,dot(diff,diff))
    end
    limit=offset(tol)
    distance2<=Rat(limit)^2 || return nothing
    # The signed boundary is a single rectangle. Consistent positive
    # triangles in this parameter plane rule out covering it twice.
    track=zeros(Int8,length(P.edges))
    for (f,face) in enumerate(F)
        a,b,c=map(i->exact(uv[i]),face)
        area=(b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1])
        iszero(area) && return nothing
        for j in 1:3
            k=P.sides[f][j]
            dir=(face[j]<face[mod1(j+1,3)])==(area>0) ? Int8(1) : Int8(-1)
            track[k]==dir && return nothing
            track[k]=dir
        end
    end
    (;data,origin,D,A,U,V,r,distance2)
end
function upper_error(q,limit)
    iszero(q) && return 0.
    ratio=input_float(q/Rat(limit)^2)
    ratio>=floatmin(Float64) || return limit
    estimate=min(limit,limit*sqrt(ratio))
    while Rat(estimate)^2<q
        estimate=nextfloat(estimate)
    end
    estimate
end

function sweep_trial(source,X,F,P,outline,m,n,chain,tol,restore,offset)
    S=(X[chain[m+n+1]]-X[chain[m+1]]+X[chain[2m+n+1]]-X[chain[1]])/2
    norm(S)>64n*tol || return nothing
    for j in 1:n
        step=(j/n)*S
        norm(X[chain[m+j+1]]-X[chain[m+1]]-step)<=tol || return nothing
        norm(X[chain[2(m+n)-j+1]]-X[chain[1]]-step)<=tol || return nothing
    end
    C=Vector{Vec3}(undef,m+1)
    for i in 0:m
        left=X[chain[1+i]]
        right=X[chain[1+2m+n-i]]-S
        norm(left-right)<=tol || return nothing
        C[i+1]=(left+right)/2
    end
    g=branch_pair(C,S,tol)
    isnothing(g) && return nothing
    oriented(X,F,P,g,tol) || return nothing
    data=samples(X,P,outline.used,g,n,tol)
    isnothing(data) && return nothing
    uv=data.uv
    for i in 0:m
        uv[chain[i+1]]=(i+1-g.k,0.)
        uv[chain[2m+n-i+1]]=(i+1-g.k,1.)
    end
    for i in 1:n-1
        uv[chain[m+i+1]]=(g.b0+1,i/n)
        uv[chain[2(m+n)-i+1]]=(g.a0,i/n)
    end
    checked=chart(g,offset,restore,source,outline.used,uv,F,P,tol)
    isnothing(checked) && return nothing
    shapes=alternatives(checked,g,offset,tol)
    isnothing(shapes) && return nothing
    parameters=uv[P.vertex]
    return (;rows=data.ids,error=upper_error(checked.distance2,offset(tol)),
            section=checked.data,parameters,shapes...)
end

function examples(points,triangles,tolerance::Real)
    tolerance isa Bool && throw(ArgumentError("a Boolean flag cannot specify a distance"))
    limit=input_float(tolerance)
    isfinite(limit) && limit>0 || throw(ArgumentError("tolerance must be finite and positive"))
    X,T=check_mesh(points,triangles)
    P=panel_incidence(X,T)
    F=[map(i->P.vertex[i],t) for t in T]
    outline=rim(P,X,length(F))
    isnothing(outline) && return nothing
    m,n=outline.m,outline.n
    mag=maximum(maximum(abs,X[i]) for i in outline.used)
    mag>0 && limit>=64eps(mag) || return nothing
    power=exponent(mag)
    scaled(v)=ldexp.(v,-power)
    origin=scaled(X[first(outline.chain)])
    Y=fill(zero(Vec3),length(X))
    for i in outline.used
        Y[i]=scaled(X[i])-origin
    end
    tol=ldexp(limit,-power)
    0<tol<1 || return nothing
    restore(v)=ldexp.(v+origin,power)
    offset(x)=ldexp(x,power)
    loop=vcat(outline.chain,outline.chain)
    result=nothing
    for (w,h) in unique([(m,n),(n,m)])
        w>=7 || continue
        for i in 1:w+h
            path=view(loop,i:i+2(w+h)-1)
            candidate=sweep_trial(X,Y,F,P,outline,w,h,path,tol,restore,offset)
            isnothing(candidate) && continue
            isnothing(result) || return nothing
            result=candidate
        end
    end
    result
end
end

"""
    swept_fold_examples(points, triangles; tolerance)

Look for four swept sheets that fit the same vertices within an absolute
Euclidean position tolerance. The examples have physical folds on neither,
both, the first or the second of two sampled rows. Three examples also have
a fold strictly between the rows. The search needs a single rectangular disk with
uniformly sampled boundaries, two quadratic branches and an unsampled gap.

The two vectors in `rows` index `facet_edges(points, triangles).edges`.
Each of `neither`, `both`, `first_only` and `second_only` gives the
section interval replaced by a chord, the rounded endpoints of each fold
and two rounded probe points. For each pair of examples, the heights
along `normal` differ by at least `separation` at one or both probes.
The manual gives the parameterization in `section` and `parameters`.
`error` bounds the largest sample discrepancy for the returned model.

Supply a finite, positive distance in the units of the input points.
The coordinates and `tolerance` are converted to Float64 before the
comparison. Include export and registration error. The return value
`nothing` leaves the question open. The examples do not exhaust possible
designs and never change the selector's ray mask.
"""
function swept_fold_examples(points,triangles; tolerance::Real)
    standard_subnormals()
    SweptSections.examples(points,triangles,tolerance)
end
