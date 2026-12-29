# Compare a common smooth sheet with a slope change and with smooth
# localized transitions. Use the same four amplitude functions along
# a trace for every proposed transverse shape. All heights, including
# those on the trace, enter both residuals.
function sheet_basis(v,d)
    P=ones(length(v),d+1)
    P[:,2].=vec(v)
    for k in 2:d, i in 1:length(v)
        P[i,k+1]=((2k-1)*v[i]*P[i,k]-(k-1)*P[i,k-1])/k
    end
    return P
end

# An even localized bend, a step, or a regularized absolute value.
# The last three alternatives have a flat center, a quadratic core,
# and compact support. An additive constant belongs to the background.
@inline function sheet_shape(t,k)
    k==1 && return hypot(1.,t)
    k==2 && return inv(1+t*t)
    k==3 && return tanh(t)
    k==4 && return t*tanh(t)
    k==5 && return exp(-t*t/2)
    k==6 && return abs(t)+log1p(exp(-2abs(t)))
    k==7 && return t*atan(t)
    k==8 && return sqrt(hypot(1.,t*t))
    k==9 && return abs(t)<1 ? (1+t*t)/2 : abs(t)
    # Lowest degree even polynomial with value one at zero and a
    # C² join to the zero function at the two support limits.
    return max(0.,1-t*t)^3
end

# If a bend lies in the background space, its projection contains
# only rounding error. A relative rank test on that remainder alone
# cannot detect this. For R from the projected QR require its inverse
# Frobenius norm to bound amplification at both scales. The leading
# blocks use the same reflectors in the single and joint fits.
function sheet_resolved(R,n,raw,work)
    total=0.
    inverse=0.
    for j in 1:n
        for i in j:-1:1
            v=Float64(i==j)
            for k in i+1:j
                v-=R[i,k]*work[k]
            end
            work[i]=v/R[i,i]
            inverse+=abs2(work[i])
            total+=abs2(R[i,j])
        end
    end
    return inverse*max(eps()*raw^2,1e-12total)<1
end

# Compare two nested least-squares fits. After the common background
# has been removed the columns are [bend, fold, height]. The tail of
# the last column of R gives both residuals without normal equations.
# Recheck the winning models by SVD, including their ranks and slopes.
const SHEET_WIDTH_BITS=18

function sheet_spectrum(d,L,Q,sharp,base,scale=norm(sharp))
    n=length(d)
    M=Matrix{Float64}(undef,n,9)
    N=view(M,:,1:4)
    T=Matrix{Float64}(undef,size(Q,2),4)
    tau=Vector{Float64}(undef,9)
    function trial(k,w)
        for i in 1:n
            a=w*sheet_shape(d[i]/w,k)
            for j in 1:4
                N[i,j]=a*L[i,j]
            end
        end
        raw=norm(N)
        mul!(T,transpose(Q),N)
        mul!(N,Q,T,-1.,1.)
        copyto!(view(M,:,5:8),sharp)
        copyto!(view(M,:,9),base)
        LinearAlgebra.LAPACK.geqrf!(M,tau)
        sheet_resolved(M,4,raw,tau) || return (Inf,Inf)
        both=sheet_resolved(M,8,hypot(raw,scale),tau)
        return norm(view(M,5:9,9)),both ? abs(M[9,9]) : Inf
    end
    limit=.45norm(base)
    best=(Inf,0,0.)
    joint=best
    for k in 1:10
        # A narrow pulse can have several local minima in its width.
        # Refine each bracket separately, including boundary minima.
        divisions=k in (5,8,9,10) ? 4 : 2
        widths=exp2.((-2divisions:3divisions÷2)./divisions)
        scores=[trial(k,w) for w in widths]
        for h in 1:2, i in eachindex(scores)
            e=scores[i][h]
            i>1 && scores[i-1][h]<=e && continue
            i<length(scores) && scores[i+1][h]<e && continue
            pair=(e,widths[i])
            if e<limit
                for l in (divisions==4 ? 3 : 2):SHEET_WIDTH_BITS
                    w=pair[2]
                    for v in (w*exp2(-2.0^(-l)),w*exp2(2.0^(-l)))
                        .25<=v<=sqrt(8.) && (pair=min(pair,(trial(k,v)[h],v)))
                    end
                end
            end
            if h==1
                best=min(best,(pair[1],k,pair[2]))
            else
                joint=min(joint,(pair[1],k,pair[2]))
            end
        end
    end
    return best,joint
end

function sheet_margin(fit,c,r,L,remove,slop)
    # Only four of the eight fitted coefficients give the jump.
    # Restrict the inverse to this cubic over the sampled interval.
    # Bernstein coefficients bound every value, including points
    # between rows. Bound each projected height error separately.
    a,b=extrema(view(L,:,2))
    terms(y)=[1.,y,(3y^2-1)/2,(5y^3-3y)/2]
    slope(y)=[0.,1.,3y,(15y^2-3)/2]
    A,B=terms(a),terms(b)
    budget=0.
    margin=Inf
    for v in (A,A+(b-a)/3*slope(a),B-(b-a)/3*slope(b),B)
        g=remove(fit.U*((view(fit.Vt,:,1:4)*v)./fit.S))
        bound=norm(g)*norm(r)+slop*sum(abs,g)
        budget=max(budget,bound)
        margin=min(margin,sign(c[1])*dot(v,view(c,1:4)))
    end
    return margin,budget
end

function sheet_test(x,D,Y,z,step,noise,span,trace)
    A=sheet_basis(x,6)
    V=Matrix{Float64}(undef,length(D),28)
    col=0
    for i in 1:7, j in 1:8-i
        col+=1
        @. V[:,col]=A[:,i]*Y[:,j]
    end
    outer=svd!(V)
    outer.S[end]>1e-5outer.S[1] || return nothing
    Q=outer.U
    remove(v)=v-Q*(Q'*v)
    base=remove(z)/step
    before=norm(base)
    floor=20sqrt(length(D))*noise/step
    before>floor || return nothing

    # In mesh steps the coefficient of |d| is half the slope jump.
    # A fillet can itself carry a sharp junction. Require both a smaller
    # residual and a stable, single-signed slope change over the trace.
    d=D/step
    L=view(Y,:,1:4)
    upper=vec(maximum(abs,L;dims=1))
    cusp=abs.(d).*L
    sharp=remove(cusp)
    function errors(M;check_slope=false)
        fit=svd(M)
        fit.S[end]>1e-6norm(M) || return (Inf,Inf,0.,0.,Inf)
        c=fit\base
        r=base-M*c
        # The SVD bounds the change of the coefficients under a
        # height perturbation. Use the actual longitudinal range.
        budget=norm(upper)*(norm(r)+floor)/fit.S[end]
        margin=abs(c[1])-sum(j->upper[j]*abs(c[j]),2:4)
        if check_slope && margin>0 && margin<=2budget && norm(r)<.05before
            margin,budget=sheet_margin(fit,c,r,L,remove,20noise/step)
        end
        return norm(r)/before,maximum(abs,r),c[1],margin,budget
    end
    h,g,a,jump,_=errors(sharp)

    # A bend confined between the two neighboring rows changes only
    # the height on the trace. If a hinge plus such a row displacement
    # fits to positional precision, the data cannot separate a short
    # transition from a different hinge. Do not break this tie by the
    # order in which nearly equal residuals occur.
    spike=zeros(length(d),4)
    spike[trace,:].=L[trace,:]
    residual=first(errors(hcat(sharp,remove(spike))))
    tolerance=sqrt(length(d))*noise/step
    tied=residual*before<=tolerance && h*before>SIMILAR*tolerance
    # Estimate a transverse scale from the boundary spans independently
    # of the measured ordinates. This accounts for a sheet that fans out.
    scaled=d./span
    simple,joint=sheet_spectrum(scaled,L,Q,sharp,base,norm(cusp))
    isfinite(simple[1]) && isfinite(joint[1]) || return nothing
    function bend(choice)
        _,k,w=choice
        return remove((w.*sheet_shape.(scaled./w,k)).*L)
    end
    s,m,_,_,_=errors(bend(simple))
    loss,peak,coef,lower,uncertainty=errors(hcat(sharp,bend(joint));check_slope=true)
    possible=lower>max(abs(a)/8,.05before/norm(view(sharp,:,1)))
    # A reduction smaller than the positional allowance does not
    # distinguish two profiles, even if the residual ratio is large.
    signal=possible && lower>2uncertainty &&
           SIMILAR*max(loss,tolerance/before)<min(h,s)
    width=simple[3]
    return (;h,g,jump,s,m,width,e=loss,f=peak,v=joint[3],j=coef,tied,signal,possible,precision=tolerance/before)
end

# Fit each end of the transverse rows by a line in the projected
# longitudinal coordinate. A positive span must hold at every vertex.
function sheet_span(x,y,Y)
    function ends(i)
        B=svd(sheet_basis(y[i,:],1))
        B.S[end]*500>B.S[1] || return nothing
        return B\x[i,:]
    end
    p=ends(1)
    q=ends(size(x,1))
    (isnothing(p) || isnothing(q)) && return nothing
    span=Y[:,1:2]*(q-p)
    minimum(span)*2>maximum(span)>0 || return nothing
    return span./(sum(span)/length(span))
end

# A varying transverse coordinate is essential on a warped sheet.
# Let x=c(y) be a prospective crease and fit the background in
# (x-c(y),y). Using x alone confounds in-plane bending of the sampled
# rows with normal curvature of the surface.
function sheet_axis!(out,control,m,index,noise)
    P=m.points[index]
    p,q=size(P)
    u=sum(P[end,:]-P[1,:])/q
    v=sum(P[:,end]-P[:,1])/p
    n=cross(u,v)
    norm(n)>.5norm(u)*norm(v) || return false
    n=normalize(n)
    h=norm(v)/2
    v=normalize(v)
    t=cross(v,n)
    radius=dot(t,u)/2
    min(h/q,radius/p)>100noise || return false
    P .-= Ref(sum(P)/length(P))
    x=dot.(Ref(t),P)./radius
    y=dot.(Ref(v),P)./h
    z=vec(dot.(Ref(n),P))./radius
    # Require the projection to keep the order of the samples and
    # all cells convex. Check both diagonals, whichever one was used.
    minimum(diff(x;dims=1))>TIE && minimum(diff(y;dims=2))>TIE || return false
    for j in 1:q-1,i in 1:p-1
        for k in i:i+1,l in j:j+1
            dx=x[i+1,l]-x[i,l]
            dy=y[k,j+1]-y[k,j]
            dx*dy-(y[i+1,l]-y[i,l])*(x[k,j+1]-x[k,j])>TIE || return false
        end
    end
    Y=sheet_basis(y,6)
    span=sheet_span(x,y,Y)
    isnothing(span) && return false
    for i in 5:p-4
        R=svd(sheet_basis(y[i,:],5))
        R.S[end]*500>R.S[1] || continue
        D=vec(x)-Y[:,1:6]*(R\x[i,:])
        d=reshape(D,p,q)
        minimum(diff(d;dims=1))>TIE || continue
        step=sum(d[i+1,:]-d[i-1,:])/(2q)
        maximum(abs,d[i,:])<.05step || continue
        for (coord,acc) in ((D,out),(vec(x),control))
            test=sheet_test(coord,D,Y,z,step,noise/radius,span,i:p:length(D))
            isnothing(test) && continue
            push!(acc,(;index,i,test...))
        end
    end
    return true
end

function preferred_sheet(fits)
    (isempty(fits) || any(r->r.tied,fits)) && return nothing
    sort!(fits,by=r->r.h)
    ridge=first(fits)
    bend=argmin(r->r.s,fits)
    # Reject competing locations for a fold. A smooth proposal must
    # fit at least three times as closely as the best sharp model.
    pair=argmin(r->r.e,fits)
    # A residual already below the coordinate allowance cannot
    # justify suppressing nearby rays with an added rounded component.
    # Where the simpler explanations tie, keep the previous votes.
    if ridge.h<=ridge.precision
        bend.s>SIMILAR*bend.precision && ridge.jump>0 &&
            all(r->r===ridge || r.h>SIMILAR*r.precision,fits) || return nothing
        return :sharp,ridge,0.
    end
    if pair.e<.05 && pair.f<.05^2 &&
       (SIMILAR*pair.e<min(ridge.h,bend.s) || pair.e<=pair.precision && bend.s<=pair.precision) &&
       pair.possible && all(r->r===pair || r.e>SIMILAR*pair.e,fits)
        clear=pair.signal && SIMILAR*max(pair.e,pair.precision)<min(ridge.h,bend.s)
        return (clear ? :mixed : :uncertain),pair,pair.v
    elseif ridge.h<.05 && ridge.g<.05^2 && ridge.h<2bend.s && ridge.jump>0 &&
       (length(fits)==1 || fits[2].h>SIMILAR*ridge.h)
        return :sharp,ridge,0.
    elseif bend.s<.05 && bend.m<.05^2 && SIMILAR*bend.s<ridge.h
        return :rounded,bend,bend.width
    end
    return nothing
end

function warped_choice(m,index,noise)
    a=NamedTuple[]
    b=NamedTuple[]
    for I in (index,permutedims(index))
        sheet_axis!(a,b,m,I,noise) || return nothing
    end
    h,k=preferred_sheet(a),preferred_sheet(b)
    isnothing(h) && return nothing
    isnothing(k) && return nothing
    # A row warp can absorb a true slope change. Compare exactly
    # the same traces in the original projected coordinates, too.
    first(h)==first(k) || return nothing
    p,q=h[2],k[2]
    p.index===q.index && p.i==q.i || return nothing
    if first(h) in (:mixed,:uncertain)
        p.j*q.j>0 || return nothing
        max(abs(p.j),abs(q.j))<SIMILAR*min(abs(p.j),abs(q.j)) || return nothing
    end
    # A broad bend can hide a fold on the same row. If a single
    # fold has a consistent sign and explains more residual energy
    # than it leaves, retain the local choice there unless a smooth
    # fit accounts for the signal to coordinate and search precision.
    # The surrounding rows can still benefit from the fit.
    disputed(r)=r.jump>0 && r.h^2<.5 &&
                 r.s>SIMILAR*max(r.precision,exp2(-SHEET_WIDTH_BITS))
    tag=first(h)
    if tag==:rounded && (disputed(p) || disputed(q))
        tag=:uncertain
    end
    return tag,p.index,p.i,min(last(h),last(k))
end

function warped_votes!(votes,E,fit;unit=0.)
    m=E.mesh
    index=warped_grid(m)
    isnothing(index) && return
    result=try
        # The working frame may be much finer than the original
        # coordinates. Each of the three stored components can have
        # lost half a spacing before the common offset was removed.
        noise=max(E.resolution,(sqrt(3)/2)*unit)
        warped_choice(m,index,noise)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        nothing
    end
    isnothing(result) && return
    ridge,I,k,w=result
    loc=Dict(I[i,j]=>i for i in axes(I,1), j in axes(I,2))
    for (e,(u,v)) in enumerate(m.edges)
        is_inner(m,e) && fit[e] in (:unresolved,:possible,:flat,:quadric) || continue
        abs(m.turns[e])+TIE<E.settings.steepest_turn || continue
        a,b=loc[u],loc[v]
        if a==b==k && ridge!=:rounded
            ridge!=:uncertain && (votes[e]=3)
        elseif ridge!=:sharp && max(abs(a-k),abs(b-k))<=1+2w
            votes[e]=-3
        end
    end
end
