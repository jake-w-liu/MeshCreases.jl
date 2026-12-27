# A flexible implicit equation can make the residual artificially
# small by changing its normal derivative. Check the simpler height
# graph in the same chart. If a well-conditioned graph both misses
# the endpoints and leaves unexplained deviations near the line,
# keep the existing ray instead of adding a new one on a shoulder.
# In the opposite direction, a resolved graph at both endpoints
# can invalidate a proposed suppression on a thin curved sheet.
function graph_disagrees(B,w,count,tol,outer,excess)
    A=B[1:count,1:13]
    b=w[1:count]
    S=try
        svd(A)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return true
    end
    S.S[end]>1e-6*S.S[1] || return false
    c=S\b
    gap=abs(c[1])+0.5abs(c[2])
    err=norm(A*c-b)/sqrt(count)
    outer>0 && return gap>tol && err>tol
    gap<=tol && err<=tol/2 || return false
    function jump(y)
        slope=c[3]+y*c[5]+.25c[9]
        half=c[11]+y*c[12]
        return atan(slope-half)-atan(slope+half)
    end
    avg=(jump(-.5)+jump(.5))/2
    return .5<=avg/excess<=1.5
end

# The explicit height graph loses accuracy on a steep background.
# Estimate an implicit equation z = B(x,y,z)c on the surrounding
# samples. The central strip including both endpoints is held out.
# The terms odd in sign(x) allow different tangents on the two sides.
function outer_chart(E,e)
    frame = ridge_frame(E,e,10)
    isnothing(frame) && return 0.0
    ids,center,u,v,n,width,h = frame
    m = E.mesh
    B = Matrix{Float64}(undef,length(ids),27)
    w = Vector{Float64}(undef,length(ids))
    count = left = 0
    for k in ids
        d=m.points[k]-center
        x,y,z = dot(d,v)/h, dot(d,u)/width, dot(d,n)/h
        in_stencil(x,y) && abs(z)<=3+TIE || continue
        left += x<0
        count += 1
        s=sign(x)
        B[count,:] .= (1.,y,x,x*x,x*y,y*y-.25,x^3,x*x*y,x*y*y,y^3-.25y,
                       abs(x),abs(x)*y,s*(y*y-.25),s*z,x*z,y*z,z*z,s*y*z,s*x*x,s*x*z,s*z*z,
                       x*x*z,x*y*z,y*y*z,x*z*z,y*z*z,z*z*z)
        w[count]=z
    end
    count>=22 && min(left,count-left)>=9 || return 0.
    t=abs(E.excess[e])
    noise=E.resolution/h
    outer=patch_jump(E,e,B,w,count,left,t,noise)
    iszero(outer) && return 0.
    graph_disagrees(B,w,count,E.settings.straight*t,outer,E.excess[e]) && return 0.
    # A change of slope in the measured direction can be supported by
    # the wide fit. Require agreement at both distances before suppressing
    # a ray, or reversing the measured direction of the turn.
    outer>0 && E.excess[e]*m.turns[e]>0 && return outer
    keep = innerleft = 0
    for i in 1:count
        abs(B[i,3])<=3.125+TIE || continue
        keep+=1
        innerleft += B[i,3]<0
        if keep!=i
            B[keep,:] .= view(B,i,:)
            w[keep]=w[i]
        end
    end
    keep==count && return 0.
    near=patch_jump(E,e,B,w,keep,innerleft,t,noise)
    outer*near > 0 || return 0.
    return outer
end

function patch_jump(E,e,B,w,count,left,t,noise)
    count>=22 && min(left,count-left)>=9 || return 0.
    A=B[1:count,:]
    w=w[1:count]
    F=try
        svd(A)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return 0.
    end
    # Damped least squares keeps the implicit extension bounded on almost flat patches.
    kappa=max(1e-3,sqrt(count)*noise)
    G=F.V*Diagonal(F.S ./ (F.S.^2 .+ kappa^2))*F.U'
    c=G*w
    err=norm(A*c-w)/sqrt(count)
    gap=abs(c[1])+.5abs(c[2])
    gain=norm(G[1,:])+.5norm(G[2,:])
    tol=E.settings.straight*t
    isfinite(tol) && tol>0 && gain<80 || return 0.
    # At (0,±1/2,0), the one-sided derivatives are B_x c divided by
    # 1-B_z c. Reject vertical and ill-conditioned implicit charts.
    function jump(y)
        mean=c[3]+y*c[5]+.25c[9]
        half=c[11]+y*c[12]
        D=1-y*c[16]-.25c[24]
        J=c[14]+y*c[18]
        D-abs(J)>.5 || return NaN
        atan(mean-half,D+J)-atan(mean+half,D-J)
    end
    lo,hi=jump(-.5),jump(.5)
    isfinite(lo) && isfinite(hi) || return 0.
    avg = (lo+hi)/2
    if gap > tol + 4max(err,noise*gain) && err < tol
        # A bad endpoint prediction does not refute a corner when
        # the outer slopes themselves support the measured excess.
        .5<=avg/E.excess[e]<=1.5 && return 0.
        # A lack of samples on the adjacent panel can move the
        # extrapolated endpoint to the next physical corner. Require
        # separate evidence of a bend beneath the measured turn.
        abs(E.excess[e]-E.mesh.turns[e])>max(tol,SIMILAR*E.errors[e]) || return 0.
        return -1.
    end
    if gap+max(err,noise*gain)<=tol && err<=tol/2 && abs(lo-hi)<=abs(avg)/2 &&
       0.5t<=abs(avg)<=1.5t && signbit(avg)==signbit(E.excess[e])
        return abs(avg)
    end
    return 0.
end


function exterior_ridges(E,fit,other,joint,q,a,sections)
    m=E.mesh
    n=length(m.edges)
    eligible=falses(n)
    ends=Dict{Int,Vector{Int}}()
    for (e,(i,j)) in enumerate(m.edges)
        is_inner(m,e) && !E.flat[e] && !joint[e] && !other[e] &&
            !q.smooth[e] && !a.elliptic[e] && !isfinite(a.radial[e]) &&
            !isfinite(sections[e]) && fit[e] in (:unresolved,:possible) || continue
        t=abs(E.excess[e])
        t>max(SIMILAR*E.errors[e], E.settings.certain*E.roundoff[e]) || continue
        abs(m.turns[e]) < E.settings.steepest_turn/2 || continue
        eligible[e]=true
        for p in (i,j)
            push!(get!(Vector{Int},ends,p),e)
        end
    end
    # Build mutually unambiguous near-straight continuations first.
    result=zeros(Int8,n)
    next=zeros(Int,2,n)
    function direction(e,i)
        v,w=m.edges[e]
        return normalize(m.points[i==v ? w : v]-m.points[i])
    end
    limit=cos(E.settings.steepest_turn/3)
    for (i,edges) in ends
        for e in edges
            j=m.edges[e][1]==i ? 1 : 2
            for g in edges
                e!=g || continue
                dot(direction(e,i),direction(g,i)) < -limit || continue
                abs(E.excess[e]-E.excess[g]) <= max(abs(E.excess[e]),abs(E.excess[g]))/2 || continue
                next[j,e] = iszero(next[j,e]) ? g : -1
            end
        end
    end
    tested=fill(NaN,n)
    function estimate(e)
        isnan(tested[e]) && (tested[e]=outer_chart(E,e))
        return tested[e]
    end
    for e in eachindex(eligible)
        eligible[e] || continue
        for k in 1:2
            g=next[k,e]
            g>e || continue
            next[m.edges[g][1]==m.edges[e][k] ? 1 : 2,g]==e || continue
            x=estimate(e); y=estimate(g)
            if x>0 && y>0 && abs(x-y)<=max(x,y)/3
                result[e]=result[g]=1
            elseif x<0 && y<0
                result[e]=result[g]=-1
            elseif min(x,y)==0 && max(x,y)>0
                # A short stencil can leave the implicit chart unresolved.
                # Require both explicit fits to locate a measured ridge
                # at both endpoints, and one supporting implicit fit.
                t=max(x,y)
                if all(h -> E.creases[h] && E.excess[h]*m.turns[h]>0 &&
                        abs(abs(E.excess[h])-t)<=t/3 &&
                        ridge_check(E,h)===:aligned,(e,g))
                    result[e]=result[g]=1
                end
            elseif max(x,y)==0
                # Consecutive explicit sections that miss both the line
                # and slope support a rounded shoulder. Require measurable
                # bending behind each turn and no positive implicit fit.
                if all(h -> !iszero(E.errors[h]) &&
                        abs(E.excess[h]-m.turns[h]) >
                            max(E.settings.straight*abs(E.excess[h]),SIMILAR*E.errors[h]) &&
                        ridge_check(E,h)===:offset,(e,g))
                    result[e]=result[g]=-1
                end
            end
        end
    end
    # A pair of short plane strips can occur inside a long sampled ridge.
    # Bridge one such gap only between two resolved continuations. Keep
    # its physical mark open and never chain one bridge into the next.
    for e in findall(other)
        is_inner(m,e) && !E.flat[e] && !joint[e] && !a.unsampled[e] &&
            !q.smooth[e] && !a.elliptic[e] && !isfinite(a.radial[e]) &&
            !isfinite(sections[e]) && fit[e]===:unresolved && E.creases[e] || continue
        t=abs(E.excess[e])
        t>max(SIMILAR*E.errors[e],E.settings.certain*E.roundoff[e]) || continue
        function anchored(i)
            haskey(ends,i) || return false
            return count(g -> result[g]>0 && dot(direction(e,i),direction(g,i)) < -limit &&
                        abs(E.excess[e]-E.excess[g])<=t/4,ends[i])==1
        end
        all(anchored,m.edges[e]) && ridge_check(E,e)===:aligned &&
            estimate(e)>0 && (result[e]=1)
    end
    # Revisit only unresolved sides, using the original continuation
    # graph so that accepting one new side cannot extend another.
    # Signed unit votes are the original fit. Magnitude two records
    # a second opinion which only matters if it changes the ray.
    contrast=fill(NaN,n)
    function correction(e)
        isnan(contrast[e]) && (contrast[e]=slope_contrast(E,e))
        return contrast[e]
    end
    for e in eachindex(eligible)
        eligible[e] && iszero(result[e]) && fit[e]===:unresolved || continue
        for k in 1:2
            g=next[k,e]
            g>0 && next[m.edges[g][1]==m.edges[e][k] ? 1 : 2,g]==e || continue
            x=correction(e)
            iszero(x) && continue
            y=correction(g)
            if x>0 && y>0 && abs(x-y)<=max(x,y)/3 && estimate(e)>=0 && estimate(g)>=0
                result[e]=2
            elseif x<0 && y<0 && estimate(e)<=0 && estimate(g)<=0
                result[e]=-2
            end
        end
    end
    return result
end
