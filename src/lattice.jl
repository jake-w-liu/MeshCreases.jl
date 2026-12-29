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
function height_lattice(E; graded=false)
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
    # Opposite sides may share a grid with unequal steps. In that
    # case use their observed stations and require complete alignment.
    # The separate nearly uniform fit also admits jitter within a cell.
    slop=4tol/h
    xs=graded ? [(frame*(at(a+i)-at(a)))[1] for i in 0:p] : Float64[]
    ys=graded ? [(frame*(at(a-j)-at(a)))[2] for j in 0:q] : Float64[]
    if graded
        all(>(16slop),diff(xs)) && all(>(16slop),diff(ys)) || return nothing
    end
    ids=fill((0,0),length(X))
    z=fill(NaN,p+1,q+1)
    xx,yy=similar(z),similar(z)
    for f in m.facets, i in f
        ids[i]!=(0,0) && continue
        x,y,t=frame*(X[i]-at(a))
        -.25<=x<=p+.25 && -.25<=y<=q+.25 || return nothing
        if graded
            l=searchsortedfirst(xs,x-slop)-1
            k=searchsortedfirst(ys,y-slop)-1
            l<=p && k<=q || return nothing
            max(abs(x-xs[l+1]),abs(y-ys[k+1]))<=slop || return nothing
        else
            l,k=round(Int,x),round(Int,y)
            max(abs(x-l),abs(y-k))<.3 || return nothing
        end
        isnan(z[l+1,k+1]) || return nothing
        z[l+1,k+1]=t
        xx[l+1,k+1],yy[l+1,k+1]=x+1,y+1
        ids[i]=(l+1,k+1)
    end
    # Each cell must have two triangles sharing the same diagonal.
    cells=zeros(Int8,p,q)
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
function bend_residual(Q,r,centers,x,m,kind;rounded=.25,amplitude=Inf)
    seeds=NTuple{3,Float64}[]
    lower=kind<=4 ? .75 : rounded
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
        abs(coeff)<=amplitude*s || return Inf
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
        for k in floor(Int,2log2(lower)):ceil(Int,2log2(upper))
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

# Remove an independent quadratic in x from every transverse row.
# If a slope jump varies along a column, the remaining variation
# from row to row must lie along a single projected hinge. Locate
# that hinge again on the mean profile, then check every jump sign.
function graded_hinge(z,X,Y,slop,tol,certain,prior=nothing;unit=0.)
    m,n=size(z)
    5<=m<=33 || return nothing
    x=vec(sum(X,dims=2))/n
    y=vec(sum(Y,dims=1))/m
    all(>(16slop),diff(x)) && all(>(16slop),diff(y)) || return nothing
    for j in 1:n, i in 1:m
        max(abs(X[i,j]-x[i]),abs(Y[i,j]-y[j]))<=slop || return nothing
    end
    a=(2x .- x[1] .- x[end])/(x[end]-x[1])
    # Preserve the source spacing after a change of origin. No more
    # than one part in certain of the positional tolerance can count
    # as arithmetic error, even far from the coordinate origin.
    noise=min(4unit,tol/max(1.,certain))
    arithmetic(v)=max(128eps()*norm(v),sqrt(length(v))*noise)
    B=hcat(ones(m),a,a.^2)
    F=qr(B)
    minimum(abs,diag(F.R))>sqrt(eps())*sqrt(m) || return nothing
    P=Matrix(F.Q)
    R=z-P*(P'*z)
    if m<9
        # Two stations beyond each side of a knot and at least
        # two unused degrees of freedom. Fit each row separately.
        limit=max(arithmetic(z),sqrt(length(z))*tol/4)
        norm(R)<=limit && return 0
        m>=6 && norm(R)>certain*arithmetic(z) || return nothing
        # A cubic is a smooth competitor of the same dimension.
        v=a.^3
        v-=P*(P'*v)
        norm(v)>sqrt(eps())*sqrt(m) || return nothing
        norm(R-v*((v'*R)/dot(v,v)))>SIMILAR*limit || return nothing
        site=nothing
        for i in 2:m-1
            v=abs.(a .- a[i])
            v-=P*(P'*v)
            norm(v)>sqrt(eps())*sqrt(m) || return nothing
            amplitudes=(v'*R)/dot(v,v)
            loss=norm(R-v*amplitudes)
            loss>SIMILAR*limit && continue
            isnothing(site) && 3<=i<=m-2 && loss<=limit || return nothing
            minimum(amplitudes)*maximum(amplitudes)>0 || return nothing
            minimum(abs,amplitudes)*norm(v)>sqrt(m)*tol || return nothing
            site=i
        end
        return site
    end
    variation=R .- sum(R,dims=2)/n
    changing=maximum(abs,variation)>8tol
    function supported(site)
        changing || return true
        site==0 && return false
        kink=abs.(a .- a[site])
        kink-=P*(P'*kink)
        weight=(kink'*variation)/dot(kink,kink)
        return maximum(abs,variation-kink*weight)<=8tol
    end
    result(k)=supported(k) ? k : nothing
    B=hcat(ones(m),a,a.^2,a.^3,a.^4,a.^5,a.^6)
    F=qr(B)
    minimum(abs,diag(F.R))>sqrt(eps())*sqrt(m) || return nothing
    axes=Matrix(F.Q)
    heights=vec(sum(z,dims=2))/n
    budget=2sqrt(m)*tol
    # Repeated rows also reveal rounding left by an earlier mesh
    # export, even after a change of frame. Compare the mean fit
    # with the scatter of the individual projected rows. A smooth
    # model with more parameters can interpolate the mean exactly
    # on a short symmetric grid. Its improvement below this scale
    # is insufficient evidence to discard a simpler fold.
    scatter=norm(variation)/sqrt((m-3)*(n-1))
    floor_error=max(arithmetic(heights),sqrt(m)*min(scatter,tol/max(1.,certain)))
    # A previously fitted cubic with a localized bend and hinge may
    # be much more accurate than another fit inside the tolerance.
    # Require a clear improvement or an exact smooth explanation.
    smooth_limit=budget
    if !isnothing(prior)
        D=hcat(view(B,:,1:4),abs.(a .- a[prior]))
        H=Matrix(qr(D).Q)
        r0=heights-H*(H'*heights)
        old=profile_error(r0)
        for kind in 1:4
            old=min(old,bend_residual(H,r0,2:m-1,x,m,kind))
        end
        smooth_limit=min(budget,max(arithmetic(heights),old/certain))
    end
    # Compare the best measured hinge against a rounded or wavy
    # alternative on the same background. If its amplitude varies
    # with the row, require all the quartic residuals to be multiples
    # of one shape. The scale cannot change sign across the rows.
    function resolved_bend(hit=Inf)
        H=view(axes,:,1:5)
        y0=heights-H*(H'*heights)
        if changing
            norm(y0)>certain*budget || return nothing
            rows=z-H*(H'*z)
            scale=(y0'*rows)/dot(y0,y0)
            minimum(scale)>0 && maximum(abs,rows-y0*scale)<=8tol || return nothing
        end
        stop=min(smooth_limit,max(arithmetic(heights),budget/8),hit/certain)
        for kind in 1:6
            bend_residual(H,y0,2:m-1,x,m,kind;rounded=1/32)<=stop && return 0
        end
        if m>=10
            loss,freq=oscillation_fit(a,heights,view(B,:,1:5))
            if loss<=stop
                J=qr(hcat(view(B,:,1:5),sin.(freq*a),cos.(freq*a)))
                minimum(abs,diag(J.R))>sqrt(eps())*sqrt(m) || return nothing
                W=Matrix(J.Q)
                profile_error(heights-W*(W'*heights))<=stop && return 0
            end
        end
        return nothing
    end
    # Work from the least flexible background to the most flexible.
    # At nine samples leave two independent residual components even
    # for the largest fit. The same bound applies with a hinge.
    for degree in 3:6
        Q=view(axes,:,1:degree+1)
        residual(u)=u-Q*(Q'*u)
        r=residual(heights)
        error=profile_error(r)
        error<=smooth_limit && return result(0)
        degree==6 && break
        site=0
        best=Inf
        for i in 2:m-1
            v=residual(abs.(a .- a[i]))
            norm(v)>sqrt(eps())*sqrt(m) || return resolved_bend()
            slope=dot(v,r)/dot(v,v)
            err=profile_error(r-slope*v)
            err>SIMILAR*budget && continue
            # Keep two other samples on each side. A competing fit
            # even at a less well supported site rules out the vote.
            iszero(site) && 3<=i<=m-2 && err<=budget || return resolved_bend()
            site=i
            best=err
        end
        if !iszero(site)
            error>certain*budget/2 || return resolved_bend()
            # A smooth term of the same cost can absorb this hinge.
            smooth=view(axes,:,degree+2)
            profile_error(r-smooth*dot(smooth,r))>SIMILAR*budget || return resolved_bend()
            # A freely placed smooth bend has three continuous
            # parameters. A measured hinge contributes one. Compare
            # a rounded competitor too, respecting this difference
            # when the data fit the simpler model to roundoff.
            if best>floor_error
                resolved_bend(best)===0 && return 0
                for kind in 1:6
                    bend_residual(Q,r,2:m-1,x,m,kind)>SIMILAR*budget || return nothing
                end
            end
            if changing
                v=residual(abs.(a .- a[site]))
                slopes=(v'*z)/dot(v,v)
                minimum(slopes)*maximum(slopes)>0 || return nothing
                minimum(abs,slopes)*norm(v)>sqrt(m)*tol || return nothing
            end
            return result(site)
        end
        if degree==4 && !changing
            for kind in 1:6
                bend_residual(Q,r,2:m-1,x,m,kind)<=smooth_limit && return result(0)
            end
        end
    end
    return resolved_bend()
end

# A fold can terminate where it meets a second fold. On a product
# grid, first identify one change of slope per axis on a quadratic
# background. The columns share its position, not its amplitude.
function crossing_profile(z,X,slop,tol,certain)
    m,n=size(z)
    6<=m<=33 || return nothing
    x=vec(sum(X,dims=2))/n
    all(>(16slop),diff(x)) || return nothing
    maximum(abs,X .- x)<=slop || return nothing
    a=(2x .- x[1] .- x[end])/(x[end]-x[1])
    F=qr(hcat(ones(m),a,a.^2))
    minimum(abs,diag(F.R))>sqrt(eps())*sqrt(m) || return nothing
    Q=Matrix(F.Q)
    R=z-Q*(Q'*z)
    maximum(abs,R)>certain*tol || return nothing
    found=nothing
    for i in 2:m-1
        v=abs.(a .- a[i])
        v-=Q*(Q'*v)
        size0=maximum(abs,v)
        size0>sqrt(eps()) || return nothing
        v/=size0
        jumps=(v'*R)/dot(v,v)
        loss=maximum(abs,R-v*jumps)
        loss>SIMILAR*tol && continue
        isnothing(found) && 3<=i<=m-2 && loss<=tol || return nothing
        found=(i,a,vec(jumps))
    end
    return found
end

# Between junctions the slope jump must vary linearly. A run can
# be deleted only if every sample on that arm supports zero. A
# single vanishing value at the junction still permits two creases.
function crossing_arms(jumps,x,k,tol,certain)
    function arm(I)
        lo,hi=first(I),last(I)
        slope=(jumps[hi]-jumps[lo])/(x[hi]-x[lo])
        size0=maximum(abs,view(jumps,I))
        size0<=tol && return false
        size0>certain*tol || return nothing
        all(i->abs(jumps[i]-jumps[lo]-slope*(x[i]-x[lo]))<=SIMILAR*tol,I) || return nothing
        return true
    end
    before=arm(1:k)
    after=arm(k:length(x))
    (isnothing(before) || isnothing(after)) && return nothing
    return before,after
end

function ending_folds(z,X,Y,slop,tol,certain)
    6<=min(size(z)...) && max(size(z)...)<=33 || return nothing
    row=crossing_profile(z,X,slop,tol,certain)
    isnothing(row) && return nothing
    col=crossing_profile(z',Y',slop,tol,certain)
    isnothing(col) && return nothing
    a,x,h=row
    b,y,g=col
    vertical=crossing_arms(h,y,b,tol,certain)
    horizontal=crossing_arms(g,x,a,tol,certain)
    (isnothing(vertical) || isnothing(horizontal)) && return nothing
    all(vertical) && all(horizontal) && return nothing
    return a,b,vertical,horizontal
end

# With chord slope s over a span h and 0 <= f'' <= K, admissible
# initial slopes p lie in [s-Kh/2,s]. The end slope q ranges from
# p+Kh-sqrt((Kh)^2-2Kh(s-p)) to p+sqrt(2Kh(s-p)). These endpoints
# come from placing the curvature at the start or at the end.
# Both bounds decrease with p. Carry the reachable interval, which
# gives a C¹ interpolation of all samples, not just each triple.
function convex_path(h,s,K)
    lo,hi=-Inf,Inf
    for i in eachindex(h)
        a=K*h[i]
        l=max(lo,s[i]-a/2)
        u=min(hi,s[i])
        u-l>TIE*a || return false
        lo=u+a-sqrt(max(0.,a*(a-2*(s[i]-u))))
        hi=l+sqrt(max(0.,2a*(s[i]-l)))
    end
    return true
end

# A row of guesses can depend on the diagonals despite a common
# measured profile. Require repetition up to a tilt, a single sign
# of curvature and a smooth competing section whose second derivative
# is at most twice the mean over the observed chord midpoints.
function taper_profile(z,X,Y,slop,tol,part)
    m,n=size(z)
    9<=m<=33 && part>0 || return nothing
    x=vec(sum(X,dims=2))/n
    y=vec(sum(Y,dims=1))/m
    h=diff(x)
    minimum(h)>16slop && minimum(diff(y))>16slop || return nothing
    twist=(z[end,end]-z[end,1]-z[1,end]+z[1,1])/((x[end]-x[1])*(y[end]-y[1]))
    for j in 1:n,i in 1:m
        max(abs(X[i,j]-x[i]),abs(Y[i,j]-y[j]))<=slop || return nothing
        r=z[i,j]-z[i,1]-z[1,j]+z[1,1]-twist*(x[i]-x[1])*(y[j]-y[1])
        abs(r)<=8tol || return nothing
    end
    s=diff(vec(sum(z,dims=2))/n)./h
    s[end]<s[1] && (s .*= -1)
    noise=(2tol .+ 2slop*abs.(s))./(h .- 2slop)
    span=(x[end]+x[end-1]-x[1]-x[2])/2
    K=2*(s[end]-s[1]-noise[1]-noise[end])/(span+2slop)
    K>0 && convex_path(h,s,K) && convex_path(reverse(h),-reverse(s),K) || return nothing
    # D is the second derivative averaged against a triangular hat.
    # Its centroid is the mean abscissa of the three samples.
    width=h[1:end-1]+h[2:end]
    D=2diff(s)./width
    err=2*(noise[1:end-1]+noise[2:end]+slop*abs.(D))./(width .- 2slop)
    all(D .> err) || return nothing
    use=falses(m)
    for i in eachindex(D)
        # Estimate the ambient curvature from other stations. With
        # only one neighbor, use its average without extrapolation.
        if i==1 || i==length(D)
            j=i==1 ? 2 : i-1
            base,e=D[j],err[j]
        else
            a,b=x[i+2]-x[i-1],x[i+3]-x[i]
            base=(b*D[i-1]+a*D[i+1])/(a+b)
            e=max(err[i-1],err[i+1])+2slop*abs(D[i+1]-D[i-1])/(a+b-4slop)
        end
        use[i+1]=abs(D[i]-base)+err[i]+e<part*(D[i]-err[i])
    end
    return use
end

# Remove a common profile (no restriction on its shape) and a
# separate quadratic from every measured row. A fold changing
# quadratically along the sheet leaves a rank-one term. Its location
# can be visible even when the mean profile admits no global fit.
function changing_fold(z,X,Y,slop,tol,certain;unit=0.)
    m,n=size(z)
    9<=m<=33 && 5<=n<=33 || return nothing
    x=vec(sum(X,dims=2))/n
    y=vec(sum(Y,dims=1))/m
    minimum(diff(x))>16slop && minimum(diff(y))>16slop || return nothing
    maximum(abs,X .- x)<=slop && maximum(abs,Y .- y')<=slop || return nothing
    x=(2x .- x[1] .- x[end])/(x[end]-x[1])
    y=(y .- sum(y)/n)/(y[end]-y[1])
    F=qr(hcat(ones(m),x,x.^2))
    minimum(abs,diag(F.R))>sqrt(eps())*sqrt(m) || return nothing
    Q=Matrix(F.Q)
    R=z .- sum(z,dims=2)/n
    R-=Q*(Q'*R)
    maximum(abs,R)>certain*tol || return nothing
    B=hcat(y,y.^2 .- dot(y,y)/n)
    G=qr(B)
    minimum(abs,diag(G.R))>sqrt(eps())*sqrt(n) || return nothing
    floor=max(256eps()*norm(z),sqrt(m*n)*min(4unit,tol/max(1.,certain)))
    result=nothing
    for i in 2:m-1
        h=abs.(x .- x[i])
        h-=Q*(Q'*h)
        a=maximum(abs,h)
        a>sqrt(eps()) || return nothing
        h/=a
        coeff=G\((R'*h)/dot(h,h))
        strength=B*coeff
        residual=R-h*strength'
        loss=maximum(abs,residual)
        loss>SIMILAR*tol && continue
        isnothing(result) && 3<=i<=m-2 && loss<=tol || return nothing
        # Even if the strength is the same at both endpoints, the
        # midpoint of a quadratic can reveal a change on this span.
        for j in 1:n-1
            l,r=strength[j],strength[j+1]
            mid=(l+r)/2-coeff[2]*(y[j+1]-y[j])^2/4
            max(l,r,mid)-min(l,r,mid)>certain*tol || return nothing
        end
        # A shallow rounding first departs from the absolute value
        # at the knot. A correction at that station alone must not
        # explain most of the disagreement above the rounding floor.
        if norm(residual)>floor
            b=zeros(m)
            b[i]=1.
            b-=Q*(Q'*b)
            b-=h*(dot(h,b)/dot(h,h))
            norm(b)>sqrt(eps()) || return nothing
            SIMILAR*norm(residual-b*((b'*residual)/dot(b,b)))>norm(residual) || return nothing
        end
        result=i
    end
    return result
end

function lattice_turns!(votes,E,fit,sections;unit=0.)
    all(isnan,sections) || return
    grid=height_lattice(E)
    graded=isnothing(grid)
    graded && (grid=height_lattice(E;graded=true))
    isnothing(grid) && return warped_votes!(votes,E,fit;unit)
    ids,z,x,y,slop=grid
    tol,certain=E.resolution,E.settings.certain
    a=graded ? nothing : grid_profile(z,x,y,slop,tol,certain)
    b=graded ? nothing : grid_profile(z',y',x',slop,tol,certain)
    # The irregular fit explains every height with one cubic surface
    # and a transverse term. A smooth fit in either direction thus
    # covers the diagonals and the orthogonal lines as well.
    if (a===0 || b===0) && !(all(t->abs(t-round(t))<=slop,x) && all(t->abs(t-round(t))<=slop,y))
        isnothing(a) && (a=0)
        isnothing(b) && (b=0)
    end
    # A product fit describes only its own transverse profile.
    if a!==0
        choice=graded_hinge(z,x,y,slop,tol,certain,a;unit)
        if isnothing(a) || choice===0
            a=choice
        end
    end
    if b!==0
        choice=graded_hinge(z',y',x',slop,tol,certain,b;unit)
        if isnothing(b) || choice===0
            b=choice
        end
    end
    ending=ending_folds(z,x,y,slop,tol,certain)
    if !isnothing(ending)
        a,b,vertical,horizontal=ending
    end
    # On an unresolved measured axis, suppress only local ray
    # guesses. A broad continuous bend may still hide a true fold.
    ax=graded && isnothing(a) && b===0 ? taper_profile(z,x,y,slop,tol,E.settings.crease_part) : nothing
    ay=graded && isnothing(b) && a===0 ? taper_profile(z',y',x',slop,tol,E.settings.crease_part) : nothing
    kx=graded && isnothing(a) && b===0 && isnothing(ax) ? changing_fold(z,x,y,slop,tol,certain;unit) : nothing
    ky=graded && isnothing(b) && a===0 && isnothing(ay) ? changing_fold(z',y',x',slop,tol,certain;unit) : nothing
    for (e,(i,j)) in enumerate(E.mesh.edges)
        is_inner(E.mesh,e) && fit[e] in (:unresolved,:possible,:flat,:quadric) || continue
        r,s=ids[i]
        u,v=ids[j]
        # Decide only across complete rows. A diagonal needs both
        # profiles. The model contributes no new physical marks.
        k=r==u ? a : s==v ? b : nothing
        onfold=!isnothing(k) && k==(r==u ? r : s)
        if onfold && !isnothing(ending)
            onfold=r==u ? vertical[max(s,v)<=b ? 1 : 2] : horizontal[max(r,u)<=a ? 1 : 2]
        end
        taper=fit[e] in (:unresolved,:possible) &&
            ((r==u && !isnothing(ax) && ax[r]) || (s==v && !isnothing(ay) && ay[s]))
        # A changing jump locates one fold only. The unknown common
        # profile may contain other folds, so keep their local votes.
        if onfold || (fit[e] in (:unresolved,:possible) && (r==u==kx || s==v==ky))
            votes[e]=3
        elseif abs(E.mesh.turns[e])+TIE<E.settings.steepest_turn &&
               (taper || !isnothing(k) || (!isnothing(a) && !isnothing(b)))
            votes[e]=-3
        end
    end
end
