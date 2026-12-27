# Compare equally supported patches through both ends of a proposed
# fold. In the transverse direction x the two models have the same
# smooth fourth-order background. The larger model adds a hinge with
# a changing angle, and allows the fold to bend between the endpoints.
# Zero means that the models do not separate.
function slope_contrast(E,e)
    frame=ridge_frame(E,e,12)
    isnothing(frame) && return 0.
    ids,center,u,v,n,width,h=frame
    m=E.mesh
    A=Matrix{Float64}(undef,length(ids),16)
    along=Vector{Float64}(undef,length(ids))
    w=Vector{Float64}(undef,length(ids))
    rows=left=right=0
    for k in ids
        k in m.edges[e] && continue
        d=m.points[k]-center
        x,y,z=dot(d,v)/h,dot(d,u)/width,dot(d,n)/h
        abs(x)<=4.25+TIE && abs(y)<=3.125+TIE && abs(z)<=2+TIE || continue
        left+=x < -0.5+TIE
        right+=x > 0.5-TIE
        rows+=1
        # In this frame the endpoints have coordinates (0, +/-1/2, 0).
        # Each term vanishes there. Only the two absolute-value terms
        # have distinct one-sided derivatives at the measured edge.
        r=y*y-.25
        A[rows,:].=(x,x*x,x*y,r,x^3,x*x*y,x*y*y,y*r,x^4,x^3*y,x*x*y*y,x*y^3,r*r,
                      abs(x),abs(x)*y,clamp(2x,-1.,1.)*r)
        w[rows]=z
        along[rows]=y
    end
    rows>=24 && min(left,right)>=9 || return 0.
    t=abs(E.excess[e])
    noise=E.resolution/h
    t>max(0.,E.settings.certain*noise) || return 0.
    outer=patch_fit(A[1:rows,:],w[1:rows])
    isnothing(outer) && return 0.
    inner=findall(x->abs(x)<=3.25+TIE,view(A,1:rows,1))
    length(inner)<rows || return 0.
    length(inner)>=22 && min(count(x->x < -0.5+TIE,view(A,inner,1)),
                             count(x->x > 0.5-TIE,view(A,inner,1)))>=8 || return 0.
    near=patch_fit(A[inner,:],w[inner])
    isnothing(near) && return 0.
    # A genuine jump should persist as the outermost samples are
    # withheld. Keep both estimates on the same physical scale.
    scale=E.settings.straight
    drift=abs(outer.mean-near.mean)
    sharp(p)=p.r+noise<=min(p.common/4,scale*t/2) &&
             p.gap<=abs(p.mean)/3 && 2/3<=p.mean/E.excess[e]<=1.5
    if drift+noise<=scale*t && sharp(outer) && sharp(near) &&
       near.r<=max(outer.r+noise,scale^2*t)
        # With only two spacings on each side, a quartic can
        # interpolate all five heights of a sampled hinge. If
        # shortening the fit tests only one wall, require the
        # wide fit to explain the bend to the straightness scale.
        lo,hi=extrema(view(A,1:rows,1))
        if min(-lo,hi)<=3.25+TIE &&
           outer.r>max(scale*outer.common,E.settings.certain*noise)
            return 0.
        end
        return abs(near.mean)
    end
    rounded=outer.r>max(scale*outer.common,E.settings.certain*noise) &&
        rounded_patch(A[1:rows,:],w[1:rows],outer,t,noise,E.settings)
    if rounded || (E.creases[e] && E.excess[e]*m.turns[e]>0 && drift>scale*t)
        vote=opposing_slope(A[1:rows,:],along[1:rows],w[1:rows],outer,near,
                            E.excess[e],noise,E.settings,rounded)
        # A competing fold makes the smooth interpretation uncertain.
        # Retain the existing choice even if the near slope is small.
        (rounded || !iszero(vote)) && return vote
    end
    # A changing estimate alone cannot rule out a fold. As for the
    # implicit chart, require evidence of a bend behind the turn.
    # Respect a wide fit consistent with the measured jump even if
    # the shorter stencil loses that jump on an anisotropic mesh.
    if drift>2scale*t && outer.r>max(2scale*outer.common,E.settings.certain*noise) &&
       outer.r+noise<t/4 && near.r+noise<2scale*t && abs(near.mean)<t/2 &&
       !(0.5<=outer.mean/E.excess[e]<=1.5) &&
       abs(m.turns[e]-E.excess[e])>max(scale*t,SIMILAR*E.errors[e])
        return -1.
    end
    return 0.
end

# A localized smooth bend need not resemble a polynomial across the
# whole patch. Fit the same endpoint-constrained background divided by
# q(x)=1+u*x+v*x^2. A positive minimum rules out poles, and the half
# width at twice the minimum must cover at least one sample interval.
function rounded_patch(A,w,outer,t,noise,settings)
    common=view(A,:,1:13)
    x=view(A,:,1)
    B=hcat(common,-w.*x,-w.*x.^2)
    q=ones(length(w))
    c=zeros(15)
    # Reweight the algebraic residual by 1/q to approximate the
    # vertical error. Always measure the final error in height.
    for _ in 1:3
        U=B./q
        scale=map(norm,eachcol(U))
        minimum(scale)>TIE || return false
        S=try
            svd(U./scale')
        catch err
            err isa LinearAlgebra.LAPACKException || rethrow()
            return false
        end
        S.S[end]>1e-5*S.S[1] || return false
        c.=(S\(w./q))./scale
        u,v=c[14],c[15]
        v>0 && u^2<4v || return false
        low=1-u^2/(4v)
        low>settings.straight && low>v+TIE && abs(u)<6v-TIE || return false
        q.=1 .+ x.*(u .+ v.*x)
    end
    err=norm((common*view(c,1:13))./q-w)/sqrt(length(w)-15)
    return err+noise<min(outer.r/2,2*settings.straight*t)
end

# Require independent columns before reading a slope from this fit.
# The first 13 terms are the constrained quartic height. Columns
# 14 and 15 allow different transverse slopes at the edge. Terms
# 17 to 21, if used, are zero in a strip around both endpoints.
function patch_fit(A,w)
    size(A,1)>size(A,2) && size(A,2) in (16,21) || return nothing
    all(isfinite,A) && all(isfinite,w) || return nothing
    scale=map(norm,eachcol(A))
    minimum(scale)>TIE || return nothing
    A=A./scale'
    S=try
        svd(A)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        return nothing
    end
    S.S[end]>1e-4*S.S[1] || return nothing
    c=S\w
    r=norm(A*c-w)/sqrt(length(w)-size(A,2))
    common=NaN
    if size(A,2)==16
        smooth=view(A,:,1:13)
        common=norm(smooth*(smooth\w)-w)/sqrt(length(w)-13)
    end
    c./=scale
    function jump(y)
        slope=c[1]+y*c[3]+.25(c[7]+y*c[12])
        half=c[14]+y*c[15]
        atan(slope-half)-atan(slope+half)
    end
    a,b=jump(-.5),jump(.5)
    mean=(a+b)/2
    gap=abs(a-b)
    return (;r,common,mean,gap,c)
end

# An opposing turn within the same patch biases a single slope
# estimate. Allow one displaced hinge as a nuisance term. The last
# three columns approximate a quadratic offset of its line. Require
# that the offset remains away from the tested side, that the fit
# improves and that the near estimate still supports the first fold.
function opposing_slope(A,y,w,outer,near,excess,noise,settings,rounded)
    t=abs(excess)
    if !rounded
        2/3<=near.mean/excess<=1.5 || return 0.
        near.gap<abs(near.mean)/4 && near.r+noise<2*settings.straight*t || return 0.
        1<outer.mean/near.mean<2 && outer.r>settings.certain*noise || return 0.
    end
    trials=Vector{Tuple{Float64,Float64}}()
    for side in (-1,1), offset in (1.5,1.75,2.,2.25,2.5)
        x=side .* view(A,:,1)
        u=x.-offset
        count(z->z>0.1+TIE,u)>=6 || continue
        count(z->.25+TIE<z<offset-.1-TIE,x)>=3 || continue
        ramp=max.(u,0.)
        step=clamp.(2u .+ .5,0.,1.)
        B=hcat(A,ramp,ramp.*y,step,step.*y,step.*y.^2)
        fit=patch_fit(B,w)
        isnothing(fit) && continue
        c=fit.c
        angle=fit.mean
        second=c[17]
        # Angular change at the central line is left slope minus
        # right slope. The off-center basis adds a right-minus-left
        # derivative. Opposing folds therefore have matching signs.
        lower=abs(second)-.5abs(c[18])
        plausible=lower>0 && angle*second>0 && 0.5abs(angle)<=abs(second)<=2abs(angle) &&
            abs(c[19])+.5abs(c[20])+.25abs(c[21])<=offset*lower/2 &&
            2/3<=angle/excess<=1.5 && fit.gap<=abs(angle)/4 &&
            abs(angle-near.mean)<=abs(angle)/4
        push!(trials,(fit.r,plausible ? abs(angle) : 0.))
    end
    isempty(trials) && return 0.
    best=minimum(first,trials)
    if rounded
        competing=any(p->last(p)>0 && first(p)<=outer.r/2,trials)
        return best>outer.r/4 && !competing ? -1. : 0.
    end
    best+noise<=min(outer.r/4,settings.straight*t/2) || return 0.
    low=Inf
    high=0.
    for (err,angle) in trials
        err<=ALLOWANCE*best+noise+TIE*t || continue
        low=min(low,angle)
        high=max(high,angle)
    end
    return low>0 && high-low<=low/4 ? (low+high)/2 : 0.
end
