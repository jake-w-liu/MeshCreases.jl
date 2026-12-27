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
function leave_out(x,y,A,selected,step,unit,E)
    sortstep=sort(step)
    pitch=sortstep[cld(length(step),2)]
    n=length(x)
    omitted=falses(n)
    for k in 2:n-2
        # A short interval can split one ordinary interval in two.
        # Compare against the restored spacing on either side. Leave
        # room for coordinate error before testing the remaining points.
        local_pitch=min(step[k-1]+step[k],step[k+1]+step[k],pitch)
        E.settings.uneven*step[k] <= ALLOWANCE*local_pitch+2unit*E.settings.uneven || continue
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
    step=diff(x)
    unit=tol/width
    minimum(step)>16unit || return nothing
    A=hcat(ones(n),x,x.^2)
    selected=slope_changes(x,y,A,unit)
    corrected=leave_out(x,y,A,something(selected,Int[]),step,unit,E)
    isnothing(selected) && isnothing(corrected) && return nothing
    if !isnothing(corrected)
        y,selected=corrected
    end
    for k in selected
        A=hcat(A,max.(0.0,x.-x[k]))
    end
    cond(A)<1e6 || return nothing
    c=A\y
    residual=A*c-y
    allowance=E.settings.straight*upper_median(copy(step))
    norm(residual)<=allowance*sqrt(n) && maximum(abs,residual)<=SIMILAR*allowance || return nothing
    if !isempty(selected) && norm(residual)>unit*sqrt(n)
        smooth=hcat(ones(n),x,x.^2,x.^3,x.^4,x.^5)
        if cond(smooth)<1e6 && norm(smooth*(smooth\y)-y)<norm(residual)/SIMILAR
            return zeros(n)
        end
    end
    # Consecutive, same-sign changes a and b have the exact
    # same samples as a single change a+b inside their interval,
    # at the weighted mean of the two positions. The two stations
    # cannot locate the physical edge. Leave the local ray rule in
    # place instead of introducing two new rays.
    for j in 2:length(selected)
        if selected[j]==selected[j-1]+1 && c[j+2]*c[j+3]>0
            return nothing
        end
    end
    turn=zeros(n)
    for (j,k) in enumerate(selected)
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
