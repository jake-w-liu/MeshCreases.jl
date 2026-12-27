# Infer the height direction from the two pairs of opposite sides.
# A chord and its departures span a side plane even for irregular
# steps along the chord. The planes have one direction in common.
function grid_axis(at,corners,tol)
    normals=Vec3[]
    for pair in ((1,3),(2,4))
        scatter=zero(SMatrix{3,3,Float64,9})
        for l in pair
            i,j=corners[l],corners[l+1]
            u=normalize(at(j)-at(i))
            for k in i+1:j-1
                r=cross(u,at(k)-at(i))
                scatter+=r*r'
            end
        end
        dim=corners[first(pair)+1]-corners[first(pair)]
        e=eigen(Symmetric(scatter))
        e.values[3]>2dim*(20tol)^2 && e.values[2]<=8dim*tol^2 || return nothing
        push!(normals,e.vectors[:,3])
    end
    axis=cross(normals...)
    return norm(axis)>.5 ? normalize(axis) : nothing
end

# A cropped height field may contain a whole ridge even if the
# transverse stencils at its two ends are one-sided. Infer an affine
# lattice only from an open, completely sampled rectangular patch.
# In space the four sides need not be straight. Their departures
# from their endpoint chords must have a common direction.
function height_lattice(E)
    m=E.mesh
    length(m.facets)>=64 || return nothing
    free=NTuple{2,Int}[]
    for (e,(_,g)) in enumerate(m.neighbors)
        g<0 && return nothing
        g==0 && push!(free,m.edges[e])
    end
    loop=SurfaceModels.simplecycle(free)
    L=length(loop)
    L>=24 || return nothing
    X=m.points
    at(i)=X[loop[mod1(i,L)]]
    # The four strongest changes of direction propose corners. Check
    # their spacing and the position of every vertex before using them.
    score(i)=dot(normalize(at(i)-at(i-1)),normalize(at(i+1)-at(i)))
    order=sortperm(score.(1:L))
    score(order[5])-score(order[4])>TIE || return nothing
    a,b,c,d=sort(order[1:4])
    p,q=b-a,c-b
    p==d-c && q==L+a-d && min(p,q)>=4 && max(p,q)>=8 || return nothing
    2p*q==length(m.facets) || return nothing
    tol=E.resolution
    n=grid_axis(at,(a,b,c,d,L+a),tol)
    isnothing(n) && return nothing
    planar(v)=v-dot(v,n)*n
    u,v=planar(at(b)-at(a))/p,planar(at(d)-at(a))/q
    h=min(norm(u),norm(v))
    h>100tol && norm(cross(u,v))>.5norm(u)*norm(v) || return nothing
    frame=inv(hcat(u,v,n))
    ids=fill((0,0),length(X))
    z=fill(NaN,p+1,q+1)
    xx,yy=similar(z),similar(z)
    for f in m.facets, i in f
        ids[i]!=(0,0) && continue
        x,y,t=frame*(X[i]-at(a))
        -.25<=x<=p+.25 && -.25<=y<=q+.25 || return nothing
        l,k=round(Int,x),round(Int,y)
        max(abs(x-l),abs(y-k))<.3 || return nothing
        isnan(z[l+1,k+1]) || return nothing
        z[l+1,k+1]=t
        xx[l+1,k+1],yy[l+1,k+1]=x+1,y+1
        ids[i]=(l+1,k+1)
    end
    # Each cell must have two triangles sharing the same diagonal.
    cells=zeros(Int8,p,q)
    slop=4tol/h
    projected(t)=Vec2(xx[t...],yy[t...])
    for f in m.facets
        r,s,t=map(i->ids[i],f)
        i,j=min(r[1],s[1],t[1]),min(r[2],s[2],t[2])
        max(r[1],s[1],t[1])==i+1 && max(r[2],s[2],t[2])==j+1 || return nothing
        # Correct cell numbers do not guarantee a graph. A triangle
        # can turn over between its nominal slots. Each coordinate
        # spans at most 1.6 cells, so the absolute first variation
        # of twice the area is at most 6.4 times the slot error.
        sign=(s[1]-r[1])*(t[2]-r[2])-(t[1]-r[1])*(s[2]-r[2])
        a1=projected(s)-projected(r)
        a2=projected(t)-projected(r)
        sign*(a1[1]*a2[2]-a1[2]*a2[1])>8slop || return nothing
        mask=0
        for (x,y) in (r,s,t)
            mask |= 1 << (x-i+2*(y-j))
        end
        tag=mask==7 || mask==14 ? 1 : -1
        cells[i,j] in (0,tag) || return nothing
        cells[i,j]+=tag
    end
    all(a->abs(a)==2,cells) && all(isfinite,z) || return nothing
    # A straight side in the projection is part of the evidence for
    # the frame. Enforce it again after the integer cell assignment.
    for i in (1,p+1)
        all(t->abs(t-i)*norm(u)<=4tol,view(xx,i,:)) || return nothing
    end
    for j in (1,q+1)
        all(t->abs(t-j)*norm(v)<=4tol,view(yy,:,j)) || return nothing
    end
    return ids,z,xx,yy,slop
end

# The width scales either a height bump or a localized curvature.
# Return the height and minus its derivative in scaled coordinates.
@inline function radial_bend(t,kind)
    if kind==1
        g=exp(-.5t^2)
        return g,g*t
    elseif kind==2
        g=inv(1+t^2)
        return g,2t*g^2
    elseif kind==3
        g=sech(t)
        return g,g*tanh(t)
    elseif kind==4
        g=inv(1+t^4)
        return g,4t^3*g^2
    elseif kind==5
        # The next two shapes have curvature proportional to
        # (1+t^2)^(-3/2) and (1+t^2)^(-2), respectively.
        g=hypot(1.,t)
        return g,-t/g
    else
        a=atan(t)
        return t*a,-a-t/(1+t^2)
    end
end

# Test both the typical error and the worst missed sample. A short
# rounded transition can have a tiny RMS error on a long profile.
profile_error(v)=max(norm(v),sqrt(length(v))*maximum(abs,v)/2)

# Compare a cubic profile with and without a change of slope at a
# measured column. Allow the same smooth height bumps in both fits.
# First project out the polynomial and any hinge, then eliminate
# the amplitude by normalizing the projected bend.
function bend_residual(Q,r,centers,x,m,kind)
    seeds=NTuple{3,Float64}[]
    lower=kind<=4 ? .75 : .25
    upper=(m-1)/3
    # Reuse storage for all trial centers and widths. The full
    # grid can have several hundred times as many points as columns.
    v,y,d1,d2=similar(r),similar(r),similar(r),similar(r)
    weights=zeros(size(Q,2))
    function project!(z)
        mul!(weights,Q',z)
        mul!(z,Q,weights,-1.,1.)
    end
    function value(c,w,gradient)
        for i in eachindex(x)
            t=(x[i]-c)/w
            g,d=radial_bend(t,kind)
            v[i]=g
            if gradient
                d1[i]=d
                d2[i]=t*d
            end
        end
        size0=norm(v)
        project!(v)
        s=norm(v)
        s>1e-4*size0 || return Inf
        v./=s
        coeff=dot(v,r)
        @. y=r-coeff*v
        if gradient
            for z in (d1,d2)
                project!(z)
                a=dot(v,z)
                @. z=(z-a*v)*(coeff/(s*w))
            end
        end
        return norm(y)
    end
    # Seed both sides of a gap in the sparse list of centers.
    for l in centers, offset in (-.5,0.,.5)
        offset<0 && l-1 in centers && continue
        c=l+offset
        2<=c<=m-1 || continue
        for k in (kind<=4 ? -1 : -4):ceil(Int,2log2(upper))
            w=clamp(exp2(k/2),lower,upper)
            loss=value(c,w,false)
            isfinite(loss) && push!(seeds,(loss,c,w))
        end
    end
    # Projection against a nearby hinge can leave several local
    # minima. Refine separate basins and keep tied starts together.
    sort!(seeds)
    low=Inf
    tried=Tuple{Float64,Float64}[]
    cutoff=Inf
    for (loss,c,w) in seeds
        loss>cutoff && break
        any(p->hypot(p[1]-c,p[2]-w)<.5min(w,p[2])-TIE,tried) && continue
        push!(tried,(c,w))
        length(tried)==4 && (cutoff=loss+TIE*norm(r))
        low=min(low,refine_bend!(value,d1,d2,y,c,w,m,lower,upper))
    end
    return low
end

function refine_bend!(value,d1,d2,y,c,w,m,lower,upper)
    for _ in 1:14
        loss=value(c,w,true)
        isfinite(loss) || return Inf
        # Gauss-Newton in center and width after elimination of
        # the linear terms. Stop before a singular update.
        b=dot(d1,d2)
        A=@SMatrix [dot(d1,d1) b; b dot(d2,d2)]
        det(A)>1e-8*tr(A)^2 || break
        step=A\Vec2(dot(d1,y),dot(d2,y))
        norm(step)>TIE*w || break
        improved=false
        for alpha in (1.,.5,.25,.125)
            h=clamp(c+alpha*step[1],2.,Float64(m-1))
            k=clamp(w+alpha*step[2],lower,upper)
            if value(h,k,false)<loss
                c,w=h,k
                improved=true
                break
            end
        end
        improved || break
    end
    return isfinite(value(c,w,false)) ? profile_error(y) : Inf
end

# Zero describes a smooth line. A positive result is the location
# of a single supported hinge. Refuse competing locations and fits
# outside the positional tolerance, including single-cell end folds.
function line_model(z,x,B,m,centers,knots,tol,certain)
    budget=2sqrt(length(z))*tol
    Q=Matrix(qr(B).Q)
    r=z-Q*(Q'*z)
    profile_error(r)<=budget && return 0
    function best(H,y)
        low=profile_error(y)
        for kind in 1:4
            low<=budget && break
            low=min(low,bend_residual(H,y,centers,x,m,kind))
        end
        return low
    end
    smooth=best(Q,r)
    smooth<=budget && return 0
    # Also test a single rounded corner instead of the hinge. Do
    # not combine a free corner with a hinge at the same location.
    # The two shapes then have almost collinear tails.
    for kind in 5:6
        bend_residual(Q,r,centers,x,m,kind)<=budget && return 0
    end
    # A residual includes errors in both measured and fitted height.
    # Require separation in units of one measurement or of the
    # observed discrepancy, whichever is greater.
    smooth>certain*budget/2 || return nothing
    choice=nothing
    for k in knots
        C=hcat(B,abs.(x .- k)./m)
        H=Matrix(qr(C).Q)
        s=z-H*(H'*z)
        err=best(H,s)
        err>SIMILAR*budget && continue
        isnothing(choice) && err<=budget && smooth>certain*err || return nothing
        choice=k
    end
    return choice
end

function lattice_hinge(z,tol,certain)
    m=length(z)
    m>=9 || return nothing
    x=collect(range(-1.,1.,length=m))
    B=hcat(ones(m),x,x.^2,x.^3)
    # Sparse departures from a cubic give isolated fourth differences.
    # On long lines limit the search to their strongest neighborhoods.
    centers=collect(2:m-1)
    if m>33
        d=abs.(diff(diff(diff(diff(z)))))
        cut=partialsort(d,6;rev=true)
        lower=max(cut-TIE*maximum(d),16tol)
        peaks=findall(t->t>=lower,d)
        length(peaks)<=8 || return nothing
        centers=sort!(unique([k+i for k in peaks for i in 1:3]))
    end
    return line_model(z,collect(1.:m),B,m,centers,centers,tol,certain)
end

function grid_profile(z,X,Y,slop,tol,certain)
    m,n=size(z)
    m>=9 || return nothing
    regular=all(t->abs(t-round(t))<=slop,X) && all(t->abs(t-round(t))<=slop,Y)
    if !regular
        # On a jittered lattice only a measured line through all
        # rows is a candidate. Fit the actual projected coordinates.
        m<=33 && n<=33 || return nothing
        x=vec(X)
        a=(x .- (m+1)/2)./m
        b=(vec(Y) .- (n+1)/2)./n
        B=hcat(ones(m*n),a,b,a.^2,a.*b,b.^2,a.^3,a.^2 .*b,a.*b.^2,b.^3)
        knots=[i for i in 2:m-1 if all(t->abs(t-i)<=slop,view(X,i,:))]
        return line_model(vec(z),x,B,m,2:m-1,knots,tol,certain)
    end
    # Every row of z=f(x)+g(y)+c*x*y contributes the same
    # transverse profile up to an affine function. Otherwise
    # require each line to reproduce the pooled choice.
    result=lattice_hinge(vec(sum(z,dims=2))/n,tol,certain)
    isnothing(result) && return nothing
    twist=z[end,end]-z[end,1]-z[1,end]+z[1,1]
    for j in 2:n, i in 2:m
        r=z[i,j]-z[i,1]-z[1,j]+z[1,1]-twist*((i-1)/(m-1))*((j-1)/(n-1))
        if abs(r)>8tol
            all(t->lattice_hinge(t,tol,certain)==result,eachcol(z)) || return nothing
            break
        end
    end
    return result
end

function lattice_turns!(votes,E,fit,sections)
    all(isnan,sections) || return
    grid=height_lattice(E)
    isnothing(grid) && return
    ids,z,x,y,slop=grid
    a=grid_profile(z,x,y,slop,E.resolution,E.settings.certain)
    b=grid_profile(z',y',x',slop,E.resolution,E.settings.certain)
    # The irregular fit explains every height with one cubic surface
    # and a transverse term. A smooth fit in either direction thus
    # covers the diagonals and the orthogonal lines as well.
    if (a===0 || b===0) && !(all(t->abs(t-round(t))<=slop,x) && all(t->abs(t-round(t))<=slop,y))
        isnothing(a) && (a=0)
        isnothing(b) && (b=0)
    end
    for (e,(i,j)) in enumerate(E.mesh.edges)
        is_inner(E.mesh,e) && fit[e] in (:unresolved,:possible,:flat,:quadric) || continue
        r,s=ids[i]
        u,v=ids[j]
        # Decide only across complete rows. A diagonal needs both
        # profiles. The model contributes no new physical marks.
        k=r==u ? a : s==v ? b : nothing
        if !isnothing(k) && k==(r==u ? r : s)
            votes[e]=3
        elseif abs(E.mesh.turns[e])+TIE<E.settings.steepest_turn &&
               (!isnothing(k) || (!isnothing(a) && !isnothing(b)))
            votes[e]=-3
        end
    end
end
