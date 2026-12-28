# Simultaneous changes of slope. A split at x_i contributes a hinge
# |x-x_i|/2. Its derivative changes by one, irrespective of which end
# supplied the first station. Remove the common bend before comparing
# hinges to avoid displacing two nearby corners by a greedy first fit.
function rank_hinges(x,y,A,floor)
    n=length(x)
    F=svd(A)
    F.S[end]>sqrt(eps())*F.S[1] || return nothing
    Q=F.U
    r=y-Q*(Q'*y)
    base=sum(abs2,r)
    best=zeros(3)
    second=zeros(3)
    target=fill((0,0,0),3)
    base<=floor && return (;base,best,second,target)
    H=abs.(x .- x[2:n-1]')/2
    H .-= Q*(Q'*H)
    G=H'*H
    b=H'*r
    function record(p,g,i,j,k)
        if g>best[p]
            best[p],second[p]=g,best[p]
            target[p]=(i,j,k)
        else
            second[p]=max(second[p],g)
        end
    end
    for i in 1:n-2
        G[i,i]>eps()*n || continue
        wi=b[i]/G[i,i]
        first=wi*b[i]
        record(1,first,i,0,0)
        for j in i+1:n-2
            q=G[j,i]/G[i,i]
            jj=G[j,j]-q*G[j,i]
            jj>eps()*n || continue
            bj=b[j]-wi*G[j,i]
            pair=first+bj*bj/jj
            record(2,pair,i,j,0)
            for k in j+1:n-2
                kj=G[k,j]-q*G[k,i]
                kk=G[k,k]-G[k,i]^2/G[i,i]-kj^2/jj
                kk>eps()*n || continue
                bk=b[k]-wi*G[k,i]-kj*bj/jj
                record(3,pair+bk*bk/kk,i,j,k)
            end
        end
    end
    return (;base,best,second,target)
end

function slope_changes(x,y,A,unit)
    n=length(x)
    floor=n*unit^2
    ranks=rank_hinges(x,y,A,floor)
    isnothing(ranks) && return nothing
    base,best,second,target=ranks
    base<=floor && return Int[]
    # Compare the reduction in residual energy against the remaining
    # mean squared residual and the coordinate resolution. The search
    # penalty is a heuristic. Refuse unresolved ties between sets of
    # corners.
    p=0
    gain=0.0
    for j in 1:3
        cost=max(base-best[j],0.0)
        if best[j]-gain > max(floor,(j-p)*4log(n)*cost/(n-size(A,2)-j))
            p,gain=j,best[j]
        end
    end
    p==0 && return Int[]
    gain-second[p]>TIE*gain || return nothing
    return [target[p][i]+1 for i in 1:p]
end

# A group of close slope changes may be an excursion of a single
# sample, or of the two ends of a short interval. Test the alternative
# with those heights left free, while retaining every possible hinge
# location. Require an equally sparse or simpler fit supported to
# coordinate precision by every other point.
function leave_out(x,y,A,selected,step,unit,E,burst)
    sortstep=sort(step)
    pitch=sortstep[cld(length(step),2)]
    n=length(x)
    omitted=copy(burst)
    for k in 2:n-2
        # A burst can split an interval into more than two pieces.
        # Two adjacent short spacings are poor estimates of local pitch.
        # Test the omitted heights against all the other stations.
        E.settings.uneven*step[k] <= ALLOWANCE*pitch+2unit*E.settings.uneven || continue
        omitted[k:k+1].=true
    end
    if length(selected)==3 && last(selected)-first(selected)==2
        k=selected[2]
        omitted[k]=true
    end
    group=findall(omitted)
    # Keep at least two residual degrees of freedom in the largest
    # model. At least two thirds of the heights must be available.
    1<=length(group)<=min(n-8,div(n,3)) || return nothing
    U=hcat(A,[Float64(i==j) for i in 1:n, j in group])
    pos=slope_changes(x,y,U,unit)
    isnothing(pos) && return nothing
    length(pos)<=length(selected) || return nothing
    length(pos)==length(selected) && pos==selected && return nothing
    B=U
    for k in pos
        B=hcat(B,max.(0.0,x.-x[k]))
    end
    cond(B)<1e6 || return nothing
    c=B\y
    maximum(abs,B*c-y)<=4unit || return nothing
    err=c[4:size(U,2)]
    maximum(abs,err)<pitch/E.settings.uneven || return nothing
    h=copy(y)
    h[group].-=err
    return h,pos
end

# Collapse a short cluster to one observation only for a competing
# profile. Reject chains that wander more than one short interval.
# The caller can use this fit only if every proposed change of slope
# lands on an original, unmerged station.
function grouped_measurements(x,y,unit,uneven)
    step=diff(x)
    scale=upper_median(copy(step))
    scale>16unit || return nothing
    length_step=hypot.(step,diff(y))
    close=length_step .< scale/uneven
    any(close) || return nothing
    groups=UnitRange{Int}[]
    i=1
    for j in eachindex(close)
        close[j] && continue
        push!(groups,i:j);i=j+1
    end
    push!(groups,i:length(x))
    length(groups)>=9 || return nothing
    all(g->sum(view(length_step,first(g):last(g)-1))<scale/uneven,groups) || return nothing
    u=[sum(view(x,g))/length(g) for g in groups]
    v=[sum(view(y,g))/length(g) for g in groups]
    return u,v,groups
end

# An isolated hinge has a single impulse in the differences of
# consecutive secant slopes. A quadratic contributes its coefficient
# times the sum of the two spacings. Remove the median coefficient and
# retain only peaks well above both their neighbors and a robust
# estimate of the noise. The midpoint median changes sign on reversal.
function separated_peaks(x,y,unit; noise_only=false)
    n=length(x)
    step=diff(x)
    s=diff(y)./step
    d=diff(s)
    w=step[1:end-1]+step[2:end]
    ks=sort(d./w)
    curvature=(ks[(n-1)÷2]+ks[n÷2])/2
    peak=abs.(d.-curvature*w)
    # Standard error multiplier for one difference of secants.
    r=1 ./step
    scale=sqrt.(r[1:end-1].^2+r[2:end].^2+(r[1:end-1]+r[2:end]).^2)
    # 1 / Phi^-1(3/4) converts the normal median absolute deviation
    # to a standard deviation. The result is a scale estimate only.
    noise=max(unit,1.4826upper_median(peak./scale))
    noise_only && return noise
    indices=Int[]
    for j in 2:n-3
        if peak[j]>max(SIMILAR*noise*scale[j],2*max(peak[j-1],peak[j+1]))
            push!(indices,j+1)
        end
    end
    return indices
end

# A hinge on top of a gradual bend should fit better than a rounded
# transition preserving both distant straight slopes. Replace max(0,t)
# inside |t|<r by (r+t)^2/(4r), tangent at both ends. Leave order and
# all the other hinge positions fixed, re-fit every coefficient.
function rounded_cost(A,x,y,ids,pitch)
    B=copy(A)
    width=2pitch
    for (j,i) in ids, h in eachindex(x)
        delta=max(0.,width-abs(x[h]-x[i]))
        B[h,j+3]+=delta^2/(4width)
    end
    cond(B)<1e6 || return NaN
    z=B\y
    return sum(abs2,B*z-y)
end

# Independent, local slope differences from lines and one-sided
# quadratics. The factors are the extrapolation distances of the two
# quadratic derivatives, expressed in units of their secant spans.
function concentrated_turn(x,y,i,g)
    3<=i<=length(x)-2 || return false
    d(j) = (y[j+1]-y[j])/(x[j+1]-x[j]) - (y[j]-y[j-1])/(x[j]-x[j-1])
    first=d(i)
    q=first-d(i-1)*(x[i]-x[i-1])/(x[i]-x[i-2]) -
              d(i+1)*(x[i+1]-x[i])/(x[i+2]-x[i])
    return abs(first-g)<abs(g)/2 && abs(q-g)<abs(g)/2
end

# Several changes of the same sign can approximate a single rounded
# bend. Treat the fitted slope changes as point masses of curvature
# in the graph coordinate. The uniform density on a centered interval
# of half-width r has variance r^2/3. Match the first two moments and
# compare this continuously differentiable alternative on all samples.
function spread_changes!(sharp,A,x,y,c,selected,pitch,limit)
    for a in 1:length(selected)-1, b in a+1:length(selected)
        j=a+3:b+3
        weights=c[j]
        minimum(weights)*maximum(weights)>0 || continue
        z=x[selected[a:b]]
        mass=sum(weights)
        middle=dot(weights,z)/mass
        radius=sqrt(3dot(weights,(z.-middle).^2)/mass)
        pitch/2<radius<4pitch || continue
        t=x.-middle
        H=max.(0.,t)+max.(0.,radius.-abs.(t)).^2/(4radius)
        M=hcat(A[:,1:a+2],H,A[:,b+4:end])
        if cond(M)<1e6 && sum(abs2,M*(M\y)-y)<limit
            sharp[a:b].=false
        end
    end
end

# Compare the total residual per effective degree of freedom by
# generalized cross-validation. Each searched hinge has a slope
# and a position. The score is a heuristic for selection.
function simple_bend(x,y,unit,ss,parameters)
    n=length(x)
    n>=2parameters || return false
    for p in (4,7)
        n>=2(p+1) || continue
        S=hcat(ones(n),x,x.^2,x.^3,x.^4)
        if p>4
            S=hcat(S,x.^5,x.^6,x.^7)
        end
        cond(S)<1e6 || continue
        loss=sum(abs2,S*(S\y)-y)
        loss/(n-p-1)^2<max(ss,n*unit^2)/(n-parameters)^2 && return true
    end
    return false
end

# Test two straight panels independently of the quadratic fit. A single
# hinge leaves all observations in place and can explain noisy scans
# better than a smooth bend without fitting several extra turns. Test
# the best location against a line, a quadratic and a rounded hinge.
function single_corner(x,y,unit,pitch,E,selected)
    n=length(x)
    A=hcat(ones(n),x)
    r=y-A*(A\y)
    h=abs.(x.-x[3:end-2]')/2
    h.-=A*(A\h)
    gain=vec((r'*h).^2 ./ sum(abs2,h;dims=1))
    v,i=findmax(gain)
    k=i+2
    isfinite(v) && v>n*unit^2 || return nothing
    sum(t->t>v*(1-TIE),gain)==1 || return nothing
    B=hcat(A,max.(0.,x.-x[k]))
    cond(B)<1e6 || return nothing
    c=B\y
    fit=B*c-y
    loss=sum(abs2,fit)
    noise=max(unit,sqrt(loss/(n-3)))
    noise<E.settings.straight*pitch/2 && maximum(abs,fit)<E.settings.straight*pitch || return nothing
    Q=hcat(A,x.^2)
    # Allow for an additional coefficient and the search over locations.
    min(v,sum(abs2,Q*(Q\y)-y)-loss)>3log(n)*noise^2 || return nothing
    R=copy(B)
    R[:,3].+=max.(0.,2pitch.-abs.(x.-x[k])).^2/(8pitch)
    cond(R)<1e6 && sum(abs2,R*(R\y)-y)+log(n)*noise^2>=loss || return nothing
    simple_bend(x,y,unit,loss,4) && return nothing
    # Do not move an existing isolated corner to another return in
    # its own cluster. Recompute the slopes at the retained location.
    near=[i for i in selected if abs(x[i]-x[k])<pitch/E.settings.uneven]
    if length(near)==1 && only(near)!=k
        k=only(near)
        B[:,3].=max.(0.,x.-x[k])
        cond(B)<1e6 || return nothing
        c=B\y
        maximum(abs,B*c-y)<E.settings.straight*pitch || return nothing
    end
    return k,abs(atan(c[2]+c[3])-atan(c[2]))
end

# A corner at one end of a close pair may appear at the other end if
# the two observations err in opposite directions. Fit two independent
# quadratics to four other returns on either side. Only reassign an
# existing nearby proposal if the predictions agree on a well separated
# intersection, the cluster lies near the branches, and one measured
# sample is distinctly closest to the intersection.
function localize_burst!(turn,x,y,groups,unit,straight)
    pitch=upper_median(diff(x))
    for g in groups
        i,j=first(g),last(g)
        j>i && i>=5 && j<=length(x)-4 || continue
        near=i-1:j+1
        local_only=isnan(turn[i])
        local_only || any(>(0.),view(turn,g)) || continue
        center=(x[i]+x[j])/2
        u=(x.-center)./pitch
        function branch(idx)
            A=hcat(ones(4),u[idx],u[idx].^2)
            # Interpolation weights for the next point on a uniform
            # grid have a sum of magnitudes below 16. Refuse
            # extrapolation with appreciably more amplification.
            cond(A)<1e6 && sum(abs,pinv(A)[1,:])<=16 || return nothing
            c=A\y[idx]
            maximum(abs,A*c-y[idx])<=4unit || return nothing
            return c
        end
        l=branch(i-4:i-1);r=branch(j+1:j+4)
        (isnothing(l)||isnothing(r)) && continue
        value(c,t)=c[1]+t*(c[2]+t*c[3])
        slope(c,t)=c[2]+2t*c[3]
        d=l-r
        gap=abs(u[i]-u[j])
        # The same quadratic can explain the two adjoining panels
        # to within rounding, even if a pair of displaced points
        # appears to contain a large turn.
        if all(t->abs(value(d,t))<=32unit,(-1.,0.,1.)) &&
           all(k->abs(y[k]-value(l,u[k]))<=straight*pitch,g)
            turn[local_only ? near : g].=0
            continue
        end
        abs(d[2])>max(4gap*abs(d[3]),32unit/max(gap,eps())) || continue
        z=-d[1]/d[2]
        abs(z)<gap || continue
        z-=value(d,z)/slope(d,z)
        abs(z)<gap && abs(value(d,z))<4unit || continue
        all(k->abs(y[k]-value(u[k]<z ? l : r,u[k]))<=straight*pitch,g) || continue
        h=(value(l,z)+value(r,z))/2
        distance=[hypot((u[k]-z)*pitch,y[k]-h) for k in g]
        order=sortperm(distance)
        distance[order[1]]+32unit*(1+pitch/abs(slope(d,z)))<distance[order[2]] || continue
        turn[near].=0
        turn[g[order[1]]]=abs(atan(slope(r,z),pitch)-atan(slope(l,z),pitch))
    end
    return turn
end

# A varying background may dominate the residual of the common
# quadratic. Two one-sided derivative estimates still have to agree
# on an unusually strong, isolated change in direction. Require regular
# neighbor spacing, and no competing change at the adjacent stations.
function local_peaks!(turn,x,y,unit,E)
    n=length(x)
    step=diff(x)
    minimum(step)>16unit || return
    slope=diff(y)./step
    for i in separated_peaks(x,y,unit)
        any(>(0.),view(turn,i-1:i+1)) && continue
        localsteps=view(step,i-2:i+1)
        maximum(localsteps)<=E.settings.uneven*minimum(localsteps) || continue
        g=slope[i]-slope[i-1]
        abs(g)>SIMILAR*E.settings.straight && concentrated_turn(x,y,i,g) || continue
        5<=i<=n-4 || continue
        other(i,j)=(y[j]-y[i])/(x[j]-x[i])
        a=other(i-2,i)
        b=other(i,i+2)
        l=a+(a-other(i-4,i-2))*(x[i]-x[i-2])/(x[i]-x[i-4])
        r=b-(other(i+2,i+4)-b)*(x[i+2]-x[i])/(x[i+4]-x[i])
        abs((r-l)-g)<abs(g)/SIMILAR || continue
        turn[i]=abs(atan(r)-atan(l))
    end
end

# An open, single-valued extrusion may admit a simpler wall than the
# one suggested by isolated facet turns. Fit a common quadratic bend
# with a sparse set of changes of slope. No mark follows from the fit.
function profile_window(P,axis,E,tol)
    n=length(P)
    9<=n<=E.settings.view_facets || return nothing
    chord=last(P)-first(P)
    width=norm(chord)
    width>100tol || return nothing
    u=chord/width
    v=cross(axis,u)
    mid=(last(P)+first(P))/2
    x=[dot(z-mid,u)/width for z in P]
    y=[dot(z-mid,v)/width for z in P]
    unit=tol/width
    combined=grouped_measurements(x,y,unit,E.settings.uneven)
    if !isnothing(combined)
        xs,ys,groups=combined
        compact=scan_profile(xs,ys,E,unit,BitVector(length(g)>1 for g in groups))
        if !isnothing(compact) && all(length(g)==1 || iszero(t) for (g,t) in zip(groups,compact))
            # Prefer individual measurements for an ordinary single
            # bend. A cluster can reverse the projected sample order.
            if count(>(0.),compact)>1 || minimum(diff(x))<=16unit
                turn=zeros(n)
                for (g,t) in zip(groups,compact)
                    turn[first(g)]=t
                end
                return turn
            end
        end
    end
    proposal=scan_profile(x,y,E,unit)
    if !isnothing(proposal)
        local_peaks!(proposal,x,y,unit,E)
    end
    if !isnothing(combined)
        # Even if the wider profile admits no common quadratic,
        # a short measured excursion may be bracketed by accurate
        # independent fits. Leave all other estimates untouched.
        if isnothing(proposal)
            minimum(diff(x))>16unit || return nothing
            proposal=fill(NaN,n)
            localize_burst!(proposal,x,y,combined[3],unit,E.settings.straight)
            return any(isfinite,proposal) ? proposal : nothing
        end
        localize_burst!(proposal,x,y,combined[3],unit,E.settings.straight)
    end
    return proposal
end

function scan_profile(x,y,E,unit,burst=falses(length(x)))
    n=length(x)
    step=diff(x)
    minimum(step)>16unit || return nothing
    # With a resolved reversal at every interior sample, an odd
    # number of stations can give a spurious majority curvature.
    # A quadratic plus hinges on alternate sites then interpolates
    # even a uniform zigzag. No two consecutive changes of slope
    # support the background bend. Retain the local ray rule.
    slopes = atan.(diff(y),step)
    turns = diff(slopes)
    uncertainty = 2atan(2unit,minimum(step)-2unit)
    if minimum(abs,turns)>max(uncertainty,E.settings.straight*maximum(abs,turns)) &&
       all(k->signbit(turns[k])!=signbit(turns[k-1]),2:length(turns))
        return nothing
    end
    A=hcat(ones(n),x,x.^2)
    pitch=upper_median(copy(step))
    allowance=E.settings.straight*pitch
    selected=separated_peaks(x,y,unit)
    if length(selected)<=3
        selected=slope_changes(x,y,A,unit)
        corrected=leave_out(x,y,A,something(selected,Int[]),step,unit,E,burst)
        isnothing(selected) && isnothing(corrected) && return nothing
        if !isnothing(corrected)
            y,selected=corrected
        end
    end
    A=hcat(A,max.(0.,x.-x[selected]'))
    cond(A)<1e6 || return nothing
    c=A\y
    residual=A*c-y
    # For several well-separated peaks, allow one bounded search for
    # overlooked corners only if the existing fit is poor. Keep enough
    # rows for the largest search and two residual degrees of freedom.
    if length(selected)>3 && n>=size(A,2)+5 && norm(residual)>sqrt(n)*allowance/2
        extra=slope_changes(x,y,A,unit)
        if !isnothing(extra) && !isempty(extra) &&
            all(i->all(j->abs(i-j)>1,selected),extra)
            selected=sort!(vcat(selected,extra))
            A=hcat(ones(n),x,x.^2,max.(0.,x.-x[selected]'))
            cond(A)<1e6 || return nothing
            c=A\y
            residual=A*c-y
        end
    end
    norm(residual)<=allowance*sqrt(n) && maximum(abs,residual)<=SIMILAR*allowance || return nothing
    ss=sum(abs2,residual)
    turn=zeros(n)
    noisy=ss>n*unit^2
    if noisy || minimum(step)<pitch/E.settings.uneven
        best=single_corner(x,y,unit,pitch,E,selected)
        if !isnothing(best)
            turn[first(best)]=last(best)
            return turn
        end
    end
    isempty(selected) && return turn
    sharp=trues(length(selected))
    # A rotated smooth quadratic need not be quadratic as a graph
    # over its own chord. Retain the smooth competitor even if a few
    # extra hinges bring the residual just below coordinate resolution.
    noise2=ss/(n-size(A,2))
    smooth=hcat(ones(n),x,x.^2,x.^3,x.^4,x.^5)
    if cond(smooth)<1e6 && sum(abs2,smooth*(smooth\y)-y)/(n-6)<max(unit^2,noise2)
        return turn
    end
    if noisy
        simple_bend(x,y,unit,ss,3+2length(selected)) && return turn
        # A rounded hinge with half-width 2h displaces the apex by
        # |g|h/2. Compare that signal and the fit improvement to the
        # residual scale with a log(n) allowance for location search.
        # Require the local secants to corroborate a marginal result.
        sensor=separated_peaks(x,y,unit;noise_only=true)
        penalty=log(n)*noise2
        gradual=rounded_cost(A,x,y,enumerate(selected),pitch)+penalty<ss
        for (j,k) in enumerate(selected)
            g=c[j+3]
            dx=pitch
            j>1 && (dx=min(dx,x[k]-x[selected[j-1]]))
            j<length(selected) && (dx=min(dx,x[selected[j+1]]-x[k]))
            clear=abs(g)*dx>4sqrt(log(n))*max(sqrt(noise2),sensor)
            pure=concentrated_turn(x,y,k,g)
            local_cost=rounded_cost(A,x,y,((j,k),),pitch)
            score=(local_cost-ss)/penalty
            sharp[j]=clear && ((pure && score>(gradual ? 1 : -1)) || (!gradual && score>SIMILAR))
        end
        spread_changes!(sharp,A,x,y,c,selected,pitch,ss+4penalty)
    end
    # Consecutive, same-sign changes a and b have the exact
    # same samples as a single change a+b inside their interval,
    # at the weighted mean of the two positions. The two stations
    # cannot locate the physical edge. Leave the local ray rule in
    # place instead of introducing two new rays.
    for j in 2:length(selected)
        if sharp[j] && sharp[j-1] && selected[j]==selected[j-1]+1 && c[j+2]*c[j+3]>0
            return nothing
        end
    end
    for (j,k) in enumerate(selected)
        sharp[j] || continue
        slope=c[2]+2x[k]*c[3]
        for (l,i) in enumerate(selected)
            i<k && (slope+=c[l+3])
        end
        turn[k]=abs(atan(slope+c[j+3])-atan(slope))
    end
    return turn
end

# Cover a long section with overlapping fits of the same size. Use
# both sets of window starts to make the result independent of the
# traversal direction. A sample near an artificial end has too few
# neighbors on one side. Require all supported interior estimates to
# agree on the presence and approximate size of the change in slope.
function supported_profile(P,axis,E,tol)
    n=length(P)
    # Never grow the cubic search or its dense Gram matrix with
    # a user-specified large neighborhood for the surface fits.
    w=min(E.settings.view_facets,Settings().view_facets)
    w>=9 || return nothing
    n<=w && return profile_window(P,axis,E,tol)
    step=div(w-1,3)
    forward=1:step:n-w+1
    starts=sort!(unique!(vcat(collect(forward),[n-w+2-i for i in forward])))
    low=fill(Inf,n)
    high=zeros(n)
    for first in starts
        last=first+w-1
        fit=profile_window(view(P,first:last),axis,E,tol)
        isnothing(fit) && continue
        for j in (first==1 ? 2 : 4):(last==n ? w-1 : w-3)
            # A local pair fit can leave the rest of this window
            # unestimated. Preserve finite evidence in overlapping fits.
            isfinite(fit[j]) || continue
            i=first+j-1
            low[i]=min(low[i],fit[j])
            high[i]=max(high[i],fit[j])
        end
    end
    answer=fill(NaN,n)
    for i in 2:n-1
        isfinite(low[i]) && high[i]-low[i]<=high[i]/SIMILAR || continue
        answer[i]=(low[i]+high[i])/2
    end
    return answer
end
