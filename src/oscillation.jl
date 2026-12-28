# On a short strip, the radius may have a gradual oscillation behind
# several changes of slope of the same magnitude. Fit a quadratic, one
# sinusoid of unknown frequency and phase and one common slope change
# with either sign at each selected ring. Only the frequency is nonlinear.
# A candidate with kinks has seven real parameters regardless of the
# locations. The choice of locations is checked against all other sets.
function oscillation_fit(x,radius,base)
    Q=Matrix(qr(base).Q)
    # Every frequency uses the same background and the same scratch
    # vectors. Separate calls keep independent workspaces.
    weights=zeros(size(Q,2))
    function reject!(buffer)
        mul!(weights,Q',buffer)
        mul!(buffer,Q,weights,-1.,1.)
    end
    y=reject!(copy(radius))
    sine,cosine,phase=similar(y),similar(y),similar(y)
    function score(f)
        # The quadratic is already in the model. Subtract its terms
        # first so the nearly constant part need not be projected out.
        @. phase=f*x
        @. sine=sin(phase)-phase
        @. cosine=phase^2/2-2sin(phase/2)^2
        reject!(sine)
        reject!(cosine)
        norm(sine)>TIE || return Inf
        normalize!(sine)
        cosine.-=sine.*dot(cosine,sine)
        norm(cosine)>TIE || return Inf
        normalize!(cosine)
        left,right=dot(y,sine),dot(y,cosine)
        @. phase=y-sine*left-cosine*right
        return norm(phase)
    end
    # Include both ends and refine every minimum of the sampled curve.
    # The outer intervals guard against an optimum at a band limit.
    grid=range(pi/4,5pi/2,length=19)
    values=score.(grid)
    best,i=findmin(values)
    frequency=grid[i]
    ratio=(sqrt(5.)-1)/2
    for i in eachindex(grid)
        i>1 && values[i-1]<values[i] && continue
        i<length(grid) && values[i+1]<values[i] && continue
        a,b=grid[max(i-1,1)],grid[min(i+1,end)]
        c,d=b-ratio*(b-a),a+ratio*(b-a)
        u,v=score(c),score(d)
        while b-a>sqrt(eps())*b
            if u<v
                b,d,v=d,c,u
                c=b-ratio*(b-a)
                u=score(c)
            else
                a,c,u=c,d,v
                d=a+ratio*(b-a)
                v=score(d)
            end
        end
        if min(u,v)<best
            best,frequency=min(u,v),u<v ? c : d
        end
    end
    return best,frequency
end

# A small residual need not test the kink at all.
# On symmetric samples the five even values can all be interpolated.
# Withhold each interior ring together with its mirror by index. Keep
# the model only if each reduced linearization still distinguishes all
# seven parameters. The inverse row norms give the first-order change
# of slope and frequency per unit Euclidean change in the radii.
function supported_oscillation(x,A,c,f,noise)
    n=length(x)
    J=hcat(A,x.*(c[5]*view(A,:,6)-c[6]*view(A,:,5)))
    for i in 2:cld(n,2)
        W=J[[k for k in 1:n if k!=i && k!=n+1-i],:]
        scale=map(norm,eachcol(W))
        minimum(scale)>0 || return false
        F=svd(W./scale')
        F.S[end]>1e-5*F.S[1] || return false
        gain(j)=norm(F.Vt[:,j]./F.S)/scale[j]
        2noise*gain(4)<abs(c[4]) || return false
        noise*gain(7)<min(f-pi/2,2pi-f) || return false
    end
    return true
end

# A smooth shoulder can match a short strip to measurement accuracy.
# Use the same smooth competitors as for a sampled rectangular wall.
function rounded_strip(s,radius,limit,f)
    n=length(s)
    x=s .- .5
    grid=1 .+ (n-1).*s
    B=hcat(ones(n),x,x.^2)
    # Also retain the fitted smooth oscillation. Otherwise an odd
    # oscillation can conceal an even rounded shoulder.
    for A in (hcat(B,x.^3),hcat(B,sin.(f*x),cos.(f*x)))
        Q=Matrix(qr(A).Q)
        y=radius-Q*(Q'*radius)
        any(k->bend_residual(Q,y,2:n-1,grid,n,k)<=limit,1:6) && return true
    end
    return false
end

function oscillating_bend(s,radius,tol,settings)
    n=length(s)
    # Keep three residual degrees of freedom, including one after
    # withholding a pair of rings. With nine rings a smooth shoulder
    # spanning several samples can match the kinked law exactly.
    # From thirteen on the general polynomial fit has room for three
    # separate jumps as well as a sixth-degree background.
    10<=n<=min(12,settings.view_facets) || return nothing
    x=s .- .5
    B=hcat(ones(n),x,x.^2)
    noise=sqrt(n)*tol
    # If the smooth model is already adequate there is no reason
    # to introduce an extra parameter or search locations.
    smooth,_=oscillation_fit(x,radius,B)
    smooth>2noise || return nothing
    best=second=smooth
    chosen=nothing
    function offer(indices,signs)
        step=[sum(signs[j]*abs(v-x[i])/2 for (j,i) in enumerate(indices)) for v in x]
        A=hcat(B,step)
        e,f=oscillation_fit(x,radius,A)
        if e<best
            second,best=best,e
            chosen=(indices,A,f)
        elseif e<second
            second=e
        end
    end
    for i in 2:n-1
        offer((i,),(1,))
        for j in i+2:n-1, v in (-1,1)
            offer((i,j),(1,v))
            for k in j+2:n-1, w in (-1,1)
                offer((i,j,k),(1,v,w))
            end
        end
    end
    isnothing(chosen) && return nothing
    best<=2noise && second-best>max(2noise,SIMILAR*best) || return nothing
    at,A,f=chosen
    pi/2<f<2pi || return nothing
    smooth_competitor(s,radius,6,max(2noise,2best)) && return nothing
    A=hcat(A,sin.(f*x),cos.(f*x))
    cond(A)<1e4 || return nothing
    c=A\radius
    supported_oscillation(x,A,c,f,noise) || return nothing
    r=A*c
    maximum(abs,r-radius)<=2tol || return nothing
    abs(c[4])*minimum(diff(s))>settings.certain*tol || return nothing
    # Between sampled rings the slope changes contribute only
    # affine terms. Bound the sag below the endpoint chord.
    curvature=2abs(c[3])+f^2*hypot(c[5],c[6])
    minimum(r)>100tol+curvature*maximum(diff(s))^2/8 || return nothing
    rounded_strip(s,radius,max(2noise,2best),f) && return nothing
    # A positive rounded law within the same pointwise tolerance
    # explains every station. Falling through to local peaks here
    # can insert another fold supported by neither explanation.
    smooth_oscillation(x,radius,at,tol) && return Int[]
    return collect(at)
end

# A broad rounded fold may sit on a different wave. Holding its
# frequency at the optimum for a sharp fold can hide this alternative.
# Return height and derivatives in center and width for three smooth
# laws whose slope tends to +/-1 on either side of the transition.
function soft_corner(t,width,shape)
    if shape==1
        h=log(cosh(t))
        d=tanh(t)
    elseif shape==2
        h=sqrt(hypot(1.,t^2))
        d=(t/h)^3
    else
        h=hypot(1.,t)
        d=t/h
    end
    return width*h,-d,h-t*d
end

function shoulder_fit(x,y,shape,start,lower,upper,tol)
    n=length(x)
    function evaluate(p)
        z,w,f=p
        a=soft_corner.((x.-z)./w,w,shape)
        A=hcat(ones(n),x,x.^2,sin.(f*x),cos.(f*x),first.(a))
        F=qr(A)
        R=UpperTriangular(F.R)
        minimum(abs,diag(R))>1.e-9 || return nothing
        Q=Matrix(F.Q)
        c=R\(Q'*y)
        e=y-A*c
        return (;a,A,Q,R,c,e,loss=norm(e))
    end
    function supported(p,state)
        maximum(abs,state.e)<=2tol || return false
        # For the fourth root of 1+t^4 the second derivative is
        # 3t^2/(1+t^4)^(7/4), bounded by 3/2. Both other shapes
        # have second derivative at most one. Bound the sag over
        # each interval as in the piecewise fit.
        _,w,f=p
        c=state.c
        bound=2abs(c[3])+f^2*hypot(c[4],c[5])+1.5abs(c[6])/w
        return minimum(y)-2tol>100tol+bound*maximum(diff(x))^2/8
    end
    p=start
    state=evaluate(p)
    for _ in 1:24
        isnothing(state) && break
        (;a,A,Q,R,c,e,loss)=state
        supported(p,state) && return true
        # Differentiate the least-squares residual after projection.
        # If A' e=0, then the negative derivative of e is the sum of
        # (I-P) dA*c and A*(A'A)^(-1)*dA'*e.
        dz=getindex.(a,2)
        dw=getindex.(a,3)
        ds=x.*view(A,:,5)
        dc=-x.*view(A,:,4)
        D=hcat(c[6]*dz,c[6]*dw,c[4]*ds+c[5]*dc)
        H=zeros(6,3)
        H[6,1]=dot(dz,e)
        H[6,2]=dot(dw,e)
        H[4,3]=dot(ds,e)
        H[5,3]=dot(dc,e)
        J=D-Q*(Q'*D-(R'\H))
        step=qr(J,ColumnNorm())\e
        all(isfinite,step) || break
        improved=false
        for j in 0:7
            q=clamp.(p+SVector{3}(step)/2^j,lower,upper)
            v=evaluate(q)
            if !isnothing(v) && v.loss<loss
                supported(q,v) && return true
                p,state=q,v
                improved=true
                break
            end
        end
        improved || break
    end
    return false
end

function smooth_oscillation(x,y,at,tol)
    a=maximum(diff(x))
    lower=SVector(-.5,.75a,pi/2)
    upper=SVector(.5,.5,4pi)
    lower[2]<upper[2] || return false
    for k in at, shape in 1:3, f in (pi,2pi,3pi,4pi), width in (a,2a)
        start=SVector(x[k],min(.5,width),Float64(f))
        shoulder_fit(x,y,shape,start,lower,upper,tol) && return true
    end
    return false
end
