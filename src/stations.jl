# A triangulator may insert an extra vertex inside a side cell. The
# two end cycles can then identify complete stations without assuming
# that all vertices lie on their rims. Both rims may instead be open.
function fan_stations(E,planes; poles=false)
    m=E.mesh
    length(m.facets)>=108 && all(h->h[2]>=0,m.neighbors) || return nothing
    X=m.points
    adj=[Int[] for _ in X]
    for (a,b) in m.edges
        push!(adj[a],b)
        push!(adj[b],a)
    end
    if any(h->h[2]==0,m.neighbors)
        pairs=SurfaceModels.cap_pairs(E,planes,max(4E.resolution,sqrt(eps())*E.size))
        length(pairs)==1 || return nothing
        L,R=only(pairs)
        n=length(L.cycle)
        n==length(R.cycle) && n>=9 || return nothing
        rims=[L.cycle,R.cycle]
        hubs=Int[]
    else
        n=maximum(length,adj)
        n>=9 || return nothing
        hubs=findall(t->length(t)==n,adj)
        length(hubs)==2 || return nothing
        u,v=hubs
        u in adj[v] && return nothing
        rims=adj[hubs]
    end
    isempty(intersect(rims...)) || return nothing
    # Estimate the common normal of both fans. Allow measured
    # departures from planarity only well below the band spacing.
    mean(row)=sum(i->X[i],row)/length(row)
    centers=mean.(rims)
    cov(t,c)=sum(i->(X[i]-c)*(X[i]-c)',t)
    vals,V=eigen(Symmetric(Matrix(cov(rims[1],centers[1])+cov(rims[2],centers[2]))))
    vals[2]>1e-6*vals[3] || return nothing
    axis=Vec3(V[:,1])
    sigma=sqrt(max(0.,vals[1])/(2n))
    sigma<=sqrt(eps(Float32))*E.size || return nothing
    tol=max(4E.resolution,sigma,sqrt(eps())*E.size)
    height(i)=dot(X[i],axis)
    # Four neighbors do not distinguish the center of a cell
    # from a corner of a band. Require two neighbors in the plane
    # before accepting the station, then verify its single cycle.
    on_ring(i)=count(j->!(j in hubs) && abs(height(i)-height(j))<=12tol,adj[i])==2
    rows=[i for i in eachindex(X) if !(i in hubs) && on_ring(i)]
    r,left=divrem(length(rows),n)
    left==0 && r>=7 || return nothing
    sort!(rows;by=height)
    rings=[rows[j-n+1:j] for j in n:n:length(rows)]
    labels=zeros(Int,length(X))
    for (k,ring) in enumerate(rings)
        labels[ring].=k
    end
    z=[sum(height,row)/n for row in rings]
    minimum(diff(z))>100tol || return nothing
    all(i->abs(height(i)-z[labels[i]])<=6tol,rows) || return nothing
    for ring in rims
        k=labels[first(ring)]
        k in (1,r) && all(j->labels[j]==k,ring) || return nothing
    end
    for i in hubs
        gap = abs(height(i)-z[labels[first(adj[i])]])
        (poles ? gap>100tol : gap<=6tol) || return nothing
    end
    for i in eachindex(adj)
        (i in hubs || isempty(adj[i])) && continue
        k=labels[i]
        if k==0
            length(adj[i])==4 || return nothing
            a,b,c,d=sort(labels[adj[i]])
            1<=a==b && c==d==b+1 && z[a]+tol<height(i)<z[c]-tol || return nothing
        else
            all(j->labels[j]==0 || abs(labels[j]-k)<=1,adj[i]) || return nothing
            k==1 || any(j->labels[j]==k-1,adj[i]) || return nothing
            k==r || any(j->labels[j]==k+1,adj[i]) || return nothing
        end
    end
    edges=[NTuple{2,Int}[] for _ in rings]
    for (a,b) in m.edges
        k=labels[a]
        k>0 && k==labels[b] && push!(edges[k],(a,b))
    end
    for k in 1:r
        ring=SurfaceModels.simplecycle(edges[k])
        length(ring)==n || return nothing
        center=mean(ring)
        area=sum(i->cross(X[ring[i]]-center,X[ring[mod1(i+1,n)]]-center),1:n)
        dot(axis,area)<0 && reverse!(ring)
        rings[k]=ring
    end
    return (;rings,labels,z,axis,adj,tol)
end

# The second divided difference of a piecewise quadratic with a
# common curvature is constant except directly at its slope changes.
# A change in one height can affect three consecutive differences.
# Only use separated outliers to a majority curvature, and check the
# entire fitted radius law against the input coordinates.
function fan_jumps(z,radius,tol)
    n=length(z)
    s=(z.-z[1])/(z[end]-z[1])
    ds=diff(s)
    B=diff(diff(radius)./ds)./(s[3:end]-s[1:end-2])
    bend=upper_median(copy(B))
    dev=abs.(B.-bend).*ds[1:end-1].*ds[2:end]
    at=findall(>(6tol),dev).+1
    2length(at)<n-2 && length(at)<=8 || return nothing
    isempty(at) || (first(at)>=3 && last(at)<=n-2 && all(>(1),diff(at))) || return nothing
    # Reversing the stations only permutes the columns of the fit.
    A=hcat((1 .- s).^2,2s.*(1 .- s),s.^2,abs.(s .- s[at]')/2)
    cond(A)<1e4 || return nothing
    c=A\radius
    r=A*c
    maximum(abs,r-radius)<=2tol && minimum(r)>100tol || return nothing
    # On each interval the quadratic differs from its chord by
    # -b*h*(width-h), where h is the offset from the left endpoint.
    b=c[1]-2c[2]+c[3]
    if b>0
        for i in 1:n-1
            slope=(r[i+1]-r[i])/ds[i]-b*ds[i]
            h=clamp(-slope/(2b),0.,ds[i])
            r[i]+h*(slope+b*h)>100tol || return nothing
        end
    end
    return at
end

# The fitted radius in units of its range is
# a+b*x + sign*sqrt(u+v*x+w*x^2). The two terms can reach their
# minima at different positions. Where the linear term cannot decide
# positivity, compare squares on just that interval.
function positive_branch(a,b,u,v,w,sign)
    lo,hi=-1.,1.
    if sign<0
        a>abs(b) || return false
    elseif a>=abs(b)
        return true
    elseif a > -abs(b)
        # Here |a|<|b|, so the linear term has one zero.
        if b>0
            hi=-a/b
        else
            lo=-a/b
        end
    end
    p=sign*(u-a^2)
    q=sign*(v-2a*b)
    r=sign*(w-b^2)
    f(t)=p+t*(q+t*r)
    low=min(f(lo),f(hi))
    r>0 && (low=min(low,f(clamp(-q/(2r),lo,hi))))
    return low>TIE*max(1.,abs(u)+abs(v)+abs(w))
end

# A concentrated but smooth bend can admit a sparse approximation.
# Compare it with a polynomial of equal dimension and with one regular
# branch of a conic. These fits can veto a proposed corner, never add one.
function smooth_competitor(s,radius,d,limit)
    P=[binomial(d,j)*t^j*(1-t)^(d-j) for t in s,j in 0:d]
    if cond(P)<1e5
        c=P\radius
        minimum(c)>0 && norm(P*c-radius)<=limit && return true
    end
    return conic_radius(s,radius,limit)
end

function conic_radius(s,radius,limit,minimum_radius=0.)
    # Write the conic as (y - a - b*x)^2 = u + v*x + w*x^2.
    x=2s .- 1
    center=sum(radius)/length(s)
    scale=maximum(abs,radius .- center)
    scale>0 || return center>minimum_radius
    y=(radius .- center)/scale
    A=hcat(ones(length(s)),x,x.^2,y,x.*y)
    cond(A)<1e5 || return false
    e,f,g,m,h=A\(y.^2)
    a,b=m/2,h/2
    u,v,w=e+a^2,f+2a*b,g+b^2
    D(t)=u+t*(v+t*w)
    values=(D(-1.),D(1.),D(iszero(w) ? 0. : clamp(-v/(2w),-1.,1.)))
    low,high=extrema(values)
    low>TIE*max(1,high) || return false
    for sign in (-1.,1.)
        positive_branch((center-minimum_radius)/scale+a,b,u,v,w,sign) || continue
        norm(a .+ b.*x .+ sign.*sqrt.(max.(0.,D.(x))) .- y)*scale<=limit && return true
    end
    return false
end

# A varying curvature can mimic several changes of slope. Test the
# simplest fit that predicts both the radii and the changes of secant
# slope. Reserve three residual degrees of freedom. A sparse fit must
# also beat the next set of stations by a resolved margin.
function varying_bend(s,radius,tol,settings)
    n=length(s)
    9<=n<=min(48,settings.view_facets) || return nothing
    d=min(6,n-4)
    return fit_bend(s,radius,tol,settings,d,0:min(3,n-d-4),false)
end

# On a short sequence a degree-six background can use every free
# coefficient. Try lower degrees with the same three residual degrees
# of freedom. Require a fit to measurement accuracy, and reject competing
# sets of joints. A smooth fit of equal complexity still takes precedence.
function short_bend(s,radius,tol,settings)
    n=length(s)
    7<=n<=min(12,settings.view_facets) || return nothing
    result=nothing
    for k in 1:min(3,n-6)
        d=n-k-4
        d<6 || continue
        at=fit_bend(s,radius,tol,settings,d,k:k,true)
        isnothing(at) && continue
        isnothing(result) || return nothing
        result=at
    end
    return result
end

function fit_bend(s,radius,tol,settings,d,counts,measured)
    n=length(s)
    B=[binomial(d,j)*x^j*(1-x)^(d-j) for x in s,j in 0:d]
    cond(B)<1e4 || return nothing
    ds=diff(s)
    delta(y)=diff(diff(y)./ds)
    change=delta(radius)
    floor=n*tol^2
    ranks=rank_hinges(s,radius,B,floor)
    isnothing(ranks) && return nothing
    for k in counts
        at=Int[]
        if k>0
            gain=ranks.best[k]
            gain>max(floor,TIE*ranks.base) || continue
            gain-ranks.second[k]>max(floor,SIMILAR*(ranks.base-gain)) || continue
            at=[ranks.target[k][j]+1 for j in 1:k]
            all(>(1),diff(at)) || continue
        end
        A=hcat(B,abs.(s .- s[at]')/2)
        cond(A)<1e4 || continue
        c=A\radius
        # Bound the radius between samples by the convex hull of
        # the Bernstein coefficients and the worst hinge excursion.
        bound=minimum(c[1:d+1])
        for (j,i) in enumerate(at)
            bound+=min(0.,c[d+1+j])*max(s[i],1-s[i])/2
        end
        bound>100tol || continue
        err=A*c-radius
        measured && maximum(abs,err)>2tol && continue
        e=delta(err)
        norm(e)<=settings.straight*norm(change) || continue
        maximum(abs,e)<=settings.straight*maximum(abs,change) || continue
        maximum(abs,err)<=max(2tol,settings.straight*minimum(ds)*minimum(radius)) || continue
        k>0 && smooth_competitor(s,radius,d+k,max(sqrt(floor),2norm(err))) && return nothing
        return at
    end
    return nothing
end

# Adjacent folds in a corrugation need not be isolated curvature
# peaks. Use the entire strip to test a two-level profile. Require
# distinct flat runs at each level and check every intervening sample
# against the chord between them, including on a graded mesh. The
# same samples can come from rounded grooves. Only propose rays.
function radial_steps(z,radius,tol)
    lo,hi=extrema(radius)
    hi-lo>100tol || return nothing
    level(i)=radius[i]-lo<=4tol ? -1 : hi-radius[i]<=4tol ? 1 : 0
    n=length(z)
    at=Int[]
    a=1
    low=high=0
    while true
        sign=level(a)
        sign!=0 || return nothing
        b=a
        while b<n && level(b+1)==sign
            b+=1
        end
        b>a || return nothing
        if sign>0
            high+=1
        else
            low+=1
        end
        b==n && break
        a=b+1
        while a<n && level(a)==0
            a+=1
        end
        level(a)==-sign || return nothing
        for i in b+1:a-1
            t=(z[i]-z[b])/(z[a]-z[b])
            abs(radius[i]-((1-t)*radius[b]+t*radius[a]))<=4tol || return nothing
        end
        push!(at,b,a)
    end
    return min(low,high)>=2 ? at : nothing
end

# Sparse rings can hide the normal at an intermediate station.
# Require a smooth fit with either a cubic radius or two quadratics
# meeting with a common tangent at the largest chord departure.
# On each straight branch a chord residual larger than twice the
# allowance rules out the corresponding two-line explanation.
function continuous_radius(z,r,tol)
    s=(z .- z[1])/(z[end]-z[1])
    δ=r .- r[1] .- (r[end]-r[1]).*s
    k=argmax(abs.(δ))
    abs(δ[k])>4tol || return false
    # A kink in two lines attains its peak deviation at the hinge.
    # Check every station that could maximize within the allowance.
    for j in 2:length(s)-1
        abs(δ[j])+4tol<abs(δ[k]) && continue
        agrees(i)=abs(δ[i]-δ[j]*(i<j ? s[i]/s[j] : (1-s[i])/(1-s[j])))<=2tol
        all(agrees,eachindex(s)) && return false
    end
    # Positive Bernstein control values keep the radius positive
    # between observations. Use the measured station positions.
    B=hcat(ones(length(s)),s,s.^2)
    function check(t,split)
        A=hcat(B,t)
        cond(A)<1e4 || return false
        w=A\r
        maximum(abs,A*w-r)<=tol || return false
        y,b,c,d=w
        if split
            x=s[k]
            a=evalpoly(x,(y,b,c))
            return min(y,y+b*x/2,a,a+(1-x)*(b+2c*x)/2,
                       sum(w[1:3])+d*(1-x)^2)>tol
        end
        return min(y,y+b/3,y+(2b+c)/3,sum(w))>tol
    end
    check(s.^3,false) && return true
    4<=k<=length(s)-3 && check(max.(s .- s[k],0.).^2,true)
end

# A short interval next to a rim can make the angle allowance
# large even if two straight branches are well sampled. Check a
# single break by its distance from the overall endpoint chord.
# Compare it with two quadratics that share a tangent at that break.
function frustum_turn!(angles,check_hinge,row,z,radius,tol)
    n=length(z)
    slope=(radius[end]-radius[1])/(z[end]-z[1])
    dev=abs.(radius .- radius[1] .- slope.*(z .- z[1]))
    k=argmax(dev)
    4<=k<=n-3 && iszero(angles[row[k]]) || return
    maximum(i->i==k ? 0. : dev[i],eachindex(dev))+4tol*hypot(1.,slope)<dev[k] || return
    # Check each sample against the straight branch on its side.
    # Treat the two endpoints of each chord as uncertain too.
    a=(radius[k]-radius[1])/(z[k]-z[1])
    b=(radius[end]-radius[k])/(z[end]-z[k])
    for i in eachindex(z)
        t=i<k ? a : b
        abs(radius[i]-radius[k]-t*(z[i]-z[k]))<=2tol*hypot(1.,t) || return
    end
    # At fixed stations a row of the pseudoinverse annihilates
    # every C1 pair of quadratics and returns the slope jump.
    # Its one-norm bounds the effect of radius errors on this test.
    s=(z .- z[k])/(z[end]-z[1])
    p=max.(s,0.)
    A=hcat(ones(n),s,s.^2,p.^2,p)
    cond(A)<1e4 || return
    w=A'\[0.,0.,0.,0.,1.]
    abs(dot(w,radius .- radius[k]))>tol*sum(abs,w)*hypot(1.,max(abs(a),abs(b))) || return
    angles[row[k]]=abs(atan(b)-atan(a))
    check_hinge[row[k]]=true
end

# The profile of a verified revolution may start and end on the
# axis. Strip the caps, and require height to be strictly monotone
# on the remaining part. Use the same whole-strip test as on lofts.
function stepped_section!(angles,check_hinge,P,order,tol)
    lo,hi=1,length(order)
    height(i)=P[order[i]][1]
    while lo<hi && abs(height(lo+1)-height(lo))<=4tol
        lo+=1
    end
    while hi>lo && abs(height(hi)-height(hi-1))<=4tol
        hi-=1
    end
    hi-lo>=6 || return
    row=@view order[lo:hi]
    z=[P[k][1] for k in row]
    radius=[P[k][2] for k in row]
    minimum(radius)>100tol || return
    all(>(100tol),diff(z)) || all(<(-100tol),diff(z)) || return
    at=hi-lo>=7 ? radial_steps(z,radius,tol) : nothing
    if isnothing(at)
        interior=@view row[2:end-1]
        if all(k->iszero(angles[k]) || isnan(angles[k]),interior) &&
           any(k->isnan(angles[k]),interior) && continuous_radius(z,radius,tol)
            for k in interior
                isnan(angles[k]) && (angles[k]=SLIDING_TURN)
            end
            return
        end
        # For two straight branches use the position resolution,
        # one quarter of the allowance for grouping a full ring.
        # Each observed turn must also agree with its fitted angle.
        return frustum_turn!(angles,check_hinge,row,z,radius,tol/4)
    end
    for k in @view row[2:end-1]
        angles[k]=0.
        check_hinge[k]=false
    end
    for i in at
        angles[row[i]]=PARTIAL_TURN
    end
end

# When no common radius law resolves the joint, votes from individual
# triangles depend on the diagonals and on extra panel centers. Use a
# single radial test on the verified homothetic sections instead.
#
# The second divided difference of a smooth radius averages half its
# second derivative over three stations. A jump in slope contributes
# only at its own station and is divided by the width of that stencil.
# Compare it with the largest bend on the two nearest stencils on each
# side, including the first and last available stations. A perturbation
# of at most 2tol per radius changes this difference by at most
# 4tol/(left*right) at fixed heights. This is a ray guess only.
function radial_peaks(s,radius,tol,settings)
    ds=diff(s)
    q=diff(diff(radius)./ds)./(s[3:end]-s[1:end-2])
    error=4tol./(ds[2:end].*ds[1:end-1])
    high=abs.(q).+error
    at=Int[]
    for i in eachindex(q)
        nearby=max(1,i-2):min(length(q),i+2)
        # A rounded transition spreads the change over several
        # stencils. Compare the isolated term to their joint norm.
        bend=sqrt(sum(abs2(high[j]) for j in nearby if j!=i))
        peak=abs(q[i])-error[i]
        if i==1 || i==length(q)
            # At a rim there is no second side from which to measure
            # the background bend. A cubic radius has second divided
            # differences affine in the sum of their three abscissae.
            # Allow its extrapolated bend as well as the nearby values.
            step=i==1 ? 1 : -1
            j=i+step
            k=j+step
            width(l)=s[l+3]-s[l]
            ratio=width(min(i,j))/width(min(j,k))
            predicted=q[j]+ratio*(q[j]-q[k])
            uncertainty=(1+ratio)*error[j]+ratio*error[k]
            # A fold can reverse a bend. A new extremum of the
            # opposite sign to both the nearest bend and its linear
            # continuation lies outside the entire interval between
            # those estimates. The farther sample can lie across an
            # inflection, so use it in the slope and magnitude tests.
            opposite=-sign(q[i])
            if peak>max(high[j],high[k]) && opposite*q[j]>error[j] &&
                    opposite*predicted>uncertainty
                bend=zero(bend)
            else
                bend=max(bend,abs(predicted)+uncertainty)
            end
        end
        (1-settings.crease_part)*peak>bend && push!(at,i+1)
    end
    # A local peak need not coincide with a candidate jump. Even
    # when the sharp fit has failed its pointwise check, a smooth
    # transition elsewhere can still account for every station.
    n=length(s)
    if !isempty(at) && 10<=n<=min(12,settings.view_facets)
        smooth_oscillation(s.-.5,radius,2:n-1,tol) && empty!(at)
    end
    return at
end

# Verify a common section shape, constant angular velocity and
# quadratic drift. An off-center sample centroid moves with the
# section, so include its rotated and scaled offset in the drift fit.
function fan_corners!(mask,generators,E,fit,planes)
    rows=fan_stations(E,planes)
    isnothing(rows) && return
    rings,labels,z,axis,adj,tol=rows
    m=E.mesh
    n=length(first(rings))
    origin(ring)=sum(i->m.points[i],ring)/n
    centers=origin.(rings)
    u=SurfaceModels.project(m.points[first(first(rings))]-centers[1],axis)
    norm(u)>100tol || return
    u=normalize(u)
    v=cross(axis,u)
    point(p)=complex(dot(p,u),dot(p,v))
    P=[[point(m.points[i]-centers[k]) for i in ring] for (k,ring) in enumerate(rings)]
    radius=[norm(U)/sqrt(n) for U in P]
    minimum(radius)>100tol || return
    jumps=fan_jumps(z,radius,tol)
    phi=zeros(length(z))
    shift=zeros(Int,length(z))
    dirs=zeros(ComplexF64,length(m.points))
    for k in 1:length(rings)-1
        r,t=rings[k],rings[k+1]
        U,V=P[k],P[k+1]
        # Only actual edges can register the two sets of samples.
        # A regular grid can admit a rotation along its diagonals
        # as well as a translation and dilation of the whole ring.
        # Prefer the unique unrotated registration, for which opposite
        # sides of every cell are parallel. Otherwise require uniqueness.
        choice=0
        plain=0
        matches=0
        candidates=filter(j->labels[j]==k+1,adj[r[1]])
        1<=length(candidates)<=3 || return
        for j in candidates
            d=findfirst(==(j),t)
            isnothing(d) && return
            idx(i)=mod1(i+d-1,n)
            all(i->t[idx(i)] in adj[r[i]],1:n) || continue
            rot=sum(i->conj(U[i])*V[idx(i)],1:n)
            abs(rot)>0 || continue
            w=radius[k+1]/radius[k]*rot/abs(rot)
            all(i->abs(V[idx(i)]-w*U[i])<=6tol*(1+abs(w)),1:n) || continue
            matches+=1
            choice=d
            phi[k+1]=phi[k]+angle(rot)
            if all(i->abs(V[idx(i)]-abs(w)*U[i])<=6tol*(1+abs(w)),1:n)
                plain==0 || return
                plain=d
            end
        end
        if matches>1
            plain!=0 || return
            choice=plain
            phi[k+1]=phi[k]
        end
        choice!=0 || return
        shift[k+1]=mod(shift[k]+choice-1,n)
    end
    s=(z.-z[1])/(z[end]-z[1])
    omega=phi[end]
    maximum(abs,(phi.-omega.*s).*radius)<=12tol || return
    maximum(abs,diff(phi))<E.settings.steepest_turn || return
    # Small changes in shape between successive rings can accumulate
    # into a fold at constant RMS radius. Check all correspondences
    # against one least squares section before replacing a local ray.
    model=radius.*cis.(omega.*s)
    mass=sum(abs2,model)
    elliptic=fan_ellipses(E,rows,P)
    for i in 1:n
        point_at(k)=P[k][mod1(i+shift[k],n)]
        common=sum(k->conj(model[k])*point_at(k),eachindex(z))/mass
        if any(k->abs(point_at(k)-common*model[k])>6tol,eachindex(z))
            elliptic && changing_shape!(mask,E,rows,shift)
            return
        end
    end
    # A side cell split about an extra sample can admit interior
    # edges that are not physical corners. A verified convex ellipse
    # on each ring and a verified subdivision allow a smooth
    # interpretation between the rings even without a radius law.
    if elliptic
        # In a matched ellipse a rail can separate two flat panels
        # created by triangulation alone. An inserted interior point
        # contributes no independent sample, even on a longer strip
        # with only some of its cells divided about their centers.
        for (e,(i,j)) in enumerate(m.edges)
            k,l=labels[i],labels[j]
            if fit[e]===:panel && min(k,l)>0 && !(k==l && k in (1,length(z))) &&
                    abs(m.turns[e])<E.settings.steepest_turn-TIE
                fit[e]=:subdivision
            end
            labels[i]==labels[j] && continue
            # The endpoints of a spoke can include the cap center.
            (labels[i]==0 && length(adj[i])!=4 || labels[j]==0 && length(adj[j])!=4) && continue
            abs(m.turns[e])<E.settings.steepest_turn-TIE && (generators[e]=true)
        end
    end
    if isnothing(jumps)
        elliptic || return
        if length(s)>=9 && conic_radius(s,radius,2tol,100tol)
            jumps=Int[]
        else
            jumps=short_bend(s,radius,tol,E.settings)
            if isnothing(jumps)
                jumps=oscillating_bend(s,radius,tol,E.settings)
            end
            if isnothing(jumps)
                jumps=ripple_bend(s,radius,tol,E.settings)
            end
            if isnothing(jumps)
                jumps=varying_bend(s,radius,tol,E.settings)
            end
            if isnothing(jumps)
                jumps=radial_steps(z,radius,tol)
            end
            if isnothing(jumps)
                length(s)<=min(E.settings.view_facets,48) || return
                jumps=radial_peaks(s,radius,tol,E.settings)
            end
        end
    end
    # Use one length unit for the two transverse distances. The
    # condition number must not depend on the units of the input.
    scale=maximum(radius)
    B=hcat((1 .- s).^2,2s.*(1 .- s),s.^2,model/scale)
    y=point.(centers)/scale
    if isempty(jumps) && cond(B)>=1e5
        B=B[:,1:3]
    end
    cond(B)<1e5 || return
    c=B\y
    maximum(abs,B*c-y)<=6tol/scale || return
    if elliptic
        # A flat chord at a bent station may result from cancellation.
        # Retain flat labels inside the panels and on straight profiles.
        ds=diff(s)
        bends=abs.(diff(diff(radius)./ds)).*min.(ds[1:end-1],ds[2:end])
        for (e,(i,j)) in enumerate(m.edges)
            k=labels[i]
            k==labels[j] && 1<k<length(z) || continue
            if E.flat[e] && maximum(@view bends[max(1,k-2):min(k,end)])>8tol
                fit[e]=:subdivision
            end
            k in jumps && continue
            abs(m.turns[e])<E.settings.steepest_turn-TIE && (generators[e]=true)
        end
    end
    for k in jumps, (i,p) in zip(rings[k],P[k])
        dirs[i]=p/radius[k]+cis(omega*s[k])*c[4]
    end
    for (e,(i,j)) in enumerate(m.edges)
        k=labels[i]
        k==labels[j] && k in jumps || continue
        # A real change of slope can cancel the smooth bend over the
        # adjacent bands. The measured dihedral can then be exactly
        # zero. Test the fitted jump against the transverse chord.
        chord=point(m.points[i]-m.points[j])
        a,b=imag(conj(chord)*dirs[i]),imag(conj(chord)*dirs[j])
        a*b>0 && min(abs(a),abs(b))>E.settings.straight*abs(chord) && (mask[e]=true)
    end
    return nothing
end


# A scalar radius can be nearly constant while a section grows in
# one direction and shrinks in another. Register the actual points
# and test their trajectories for a common change of slope. Opposite
# changes at the ends of a chord may cancel at the midpoint.
function changing_shape!(mask,E,rows,shift)
    n=length(first(rows.rings))
    rings=[circshift(r,-shift[k]) for (k,r) in enumerate(rows.rings)]
    z=rows.z
    model=matched_loft(E,(;rings,z,axis=rows.axis),rows.tol)
    (isnothing(model) || iszero(model.k)) && return
    k=model.k
    m=E.mesh
    ring=rings[k]
    project(i)=SurfaceModels.project(m.points[i],rows.axis)
    ellipse=SurfaceModels.ellipse_model(project.(ring),rows.axis,6rows.tol)
    isnothing(ellipse) && return
    o,u,v,r,B,l=ellipse
    step=min(z[k]-z[k-1],z[k+1]-z[k])/(z[end]-z[1])
    detected=falses(length(rows.labels))
    for (j,i) in enumerate(ring)
        # The ellipse gradient gives a normal at each endpoint,
        # even when the average jump along the chord vanishes.
        x=(project(i)-o)/r
        w=B*Vec2(dot(x,u),dot(x,v))+l
        normal=normalize(w[1]*u+w[2]*v)
        jump=Vec3(model.jump[3j-2],model.jump[3j-1],model.jump[3j])
        detected[i]=abs(dot(normal,jump))*step>8rows.tol
    end
    for (e,(i,j)) in enumerate(m.edges)
        detected[i] && detected[j] && (mask[e]=true)
    end
    return nothing
end

# A planar side panel can be divided about any interior point. Check
# its boundary on the original mesh. The two ring edges must be
# parallel and both transverse edges must connect corresponding ends.
# Check absolute distances to the plane and all four supporting lines.
# An offset in the normal direction can encode a genuine fold.
function fan_interior(X,i,neighbors,rows)
    a,b,c,d=sort(neighbors;by=j->rows.labels[j])
    u=X[b]-X[a]
    dot(u,X[c]-X[d])<0 && ((c,d)=(d,c))
    a in rows.adj[b] && c in rows.adj[d] && b in rows.adj[c] &&
        d in rows.adj[a] || return false
    return inside_panel(X[i],X[a],X[b],X[c],X[d],8rows.tol)
end

function inside_panel(x,a,b,c,d,tol)
    u=b-a
    v=c-d
    scale=max(norm(u),norm(v))
    scale>tol && dot(u,v)>0 && norm(cross(u,v))<=tol*scale || return false
    normal=cross(u,d-a)
    norm(normal)>tol*norm(u) || return false
    n=normalize(normal)
    max(abs(dot(n,x-a)),abs(dot(n,c-a)))<=tol || return false
    for (p,q) in ((a,b),(b,c),(c,d),(d,a))
        dot(n,cross(q-p,x-p))>tol*norm(q-p) || return false
    end
    return true
end

function fan_ellipses(E,rows,P)
    m=E.mesh
    X=m.points
    for (k,ring) in enumerate(rows.rings)
        w=P[k]
        height(i)=SurfaceModels.project(X[i],rows.axis)
        SurfaceModels.ellipse(height.(ring),rows.axis,6rows.tol) || return false
        total=0.0
        for i in eachindex(w)
            a,b=w[i],w[mod1(i+1,length(w))]
            min(abs(a),abs(b))>100rows.tol || return false
            step=angle(conj(a)*b)
            TIE<step<pi-TIE || return false
            total+=step
        end
        abs(total-2pi)<=TIE || return false
    end
    for (i,neighbors) in enumerate(rows.adj)
        rows.labels[i]==0 && length(neighbors)==4 || continue
        norm(X[i]-sum(j->X[j],neighbors)/4)<=8rows.tol && continue
        fan_interior(X,i,neighbors,rows) || return false
    end
    return true
end
