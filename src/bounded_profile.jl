module RadialCertificates

using LinearAlgebra
using ..MeshCreases: input_float

const Rat = Rational{BigInt}
const S = big(10)^36
const V = Int128(10)^24
const Y = Int128(10)^10
const N = 22
const BIN = [binomial(j,k) for k in 0:N, j in 0:N]

struct Breaks
    at::Vector{Int}
    signs::Vector{Int}  # empty for independent jumps
end

function variants(n,equal,limit=3)
    cases=[Breaks(Int[],Int[])]
    function append_breaks(at)
        if equal
            m=length(at)-1
            for bits in 0:((1<<m)-1)
                push!(cases,Breaks(at,[1;[isodd(bits>>j) ? -1 : 1 for j in 0:m-1]]))
            end
        else
            push!(cases,Breaks(at,Int[]))
        end
    end
    limit==0 && return cases
    for i in 2:n-1
        append_breaks([i])
        limit==1 && continue
        for j in i+2:n-1
            append_breaks([i,j])
            limit==2 && continue
            for k in j+2:n-1
                append_breaks([i,j,k])
            end
        end
    end
    cases
end

function basis(t,m)
    x=t.-t[1]
    B=hcat(ones(eltype(t),length(t)),x,x.^2)
    isempty(m.at) && return B
    H=max.(zero(eltype(t)),x.-x[m.at]')
    return hcat(B,isempty(m.signs) ? H : H*m.signs)
end

# Put u = frequency^2/40. Expand each row cofactor of [B cos sin]
# along the last two columns. Each term is a signed determinant of B
# times sin(frequency * distance). Since B contains 1,t,t^2, subtracting
# those Taylor columns leaves a factor frequency^7. This identity also
# makes all three lower odd powers cancel exactly. The normalized limit
# at zero still annihilates B.
function kernel(t)
    n=length(t)
    C=zeros(BigInt,N+1,n,n)
    for k in 0:N
        den=S^(6+2k)*factorial(big(7+2k))
        w=(-1)^(3+k)*big(40)^k
        for b in 2:n, a in 1:b-1
            C[k+1,a,b]=fld(w*(t[b]-t[a])^(7+2k),den)
        end
    end
    C
end

# Integer coefficients in the degree-N Bernstein basis, scaled by
# V. The absolute error of a normalized cofactor on 0<=u<=1 is
# <=48/V. At most six columns enter the small determinants. A product
# of their entries has magnitude <=3 and changes by <=100/S under site
# rounding (the signed sum has at most three terms). The normalized
# sine tail after order five is <=1/7!, Lipschitz in distance by 1/6!.
# Its series through order 52 leaves <=40^23/53!. Across <=28 pairs,
# the aggregate bound before the last 23 floors is less than 1/V:
# 28*(2160*(40^23/53!+23/S+2/(S*6!))+72000/(S*7!)) < 1/V.
# The Bernstein conversion adds at most 23/V. The sum of the
# absolute coefficients is <= 28*2160*(9/4)/7! + 48/V < 28:
# successive terms in the sine bound have ratio at most 5/9.
# All binomial factors are < 2^20. For <=9 rows and |y|, error <=Y,
# doubled signed test values are < 4*9*29*V*Y < 2^124.
function evaluator(t,C,m)
    L=basis(t,m)
    p=size(L,2)
    den=div(S^(p+1),V)
    D=Dict{Int,BigInt}()
    M=Dict{Int,Vector{Int128}}()
    function minor(ids)
        count_ones(ids)==1 && return big(1)
        get!(D,ids) do
            k=count_ones(ids)
            value=big(0)
            j=0
            for i in eachindex(t)
                bit=1<<(i-1)
                iszero(ids&bit) && continue
                j+=1
                value+=(-1)^(j+k)*L[i,k]*minor(ids-bit)
            end
            value
        end
    end
    function cofactor(ids)
        get!(M,ids) do
            v=zeros(BigInt,N+1)
            I=findall(i->!iszero(ids&(1<<(i-1))),eachindex(t))
            for i in 1:p+1, j in i+1:p+2
                a,b=I[i],I[j]
                coeff=(-1)^(i+j+1)*minor(ids-(1<<(a-1))-(1<<(b-1)))
                iszero(coeff) && continue
                for k in eachindex(v)
                    v[k]+=coeff*C[k,a,b]
                end
            end
            # Convert directly from power to Bernstein form.
            c=Int128.(fld.(v,den))
            [sum(fld(c[k]*BIN[k,j],BIN[k,N+1]) for k in 1:j) for j in 1:N+1]
        end
    end
    cofactor,p+3
end

# A positive lower bound excludes the entire frequency interval.
# Subdivide by de Casteljau. Each average rounds down.
# The last uncertain cells remain possible.
function prune!(live,v,lo,hi)
    any(@view live[lo:hi]) || return
    maximum(v)>0 || return
    if minimum(v)>0
        live[lo:hi].=false
    elseif lo<hi
        a,b=similar(v),similar(v)
        for k in 0:N
            a[k+1]=v[1]
            b[N+1-k]=v[N+1-k]
            for j in 1:N-k
                v[j]=(v[j]+v[j+1])>>1
            end
        end
        mid=(lo+hi)÷2
        prune!(live,a,lo,mid)
        prune!(live,b,mid+1,hi)
    end
    nothing
end

# A feasible fit has |v'y| <= allowance * sum(abs,v) for every
# vector of alternating cofactors v. Bernstein weights are nonnegative
# and sum to one, so coefficientwise absolute values give an upper
# bound on each |v_i|. No division by a determinant, including at
# a change of rank.
function excluded(t,C,y,allowance,m)
    cofactor,k=evaluator(t,C,m)
    n=length(t)
    live=trues(256)
    # Try blocks spanning both ends first. Every tested block supplies
    # a necessary condition, including a block that omits a hinge.
    outer=1+(1<<(n-1))
    for span in (true,false), mask in 1:((1<<n)-1)
        count_ones(mask)==k && ((mask&outer)==outer)==span || continue
        a=zeros(Int128,N+1)
        b=zeros(Int128,N+1)
        j=0
        for i in eachindex(t)
            bit=1<<(i-1)
            iszero(mask&bit) && continue
            v=cofactor(mask-bit)
            yi=(-1)^j*y[i]
            e=48*(abs(yi)+allowance)
            for l in eachindex(v)
                a[l]+=yi*v[l]
                b[l]+=allowance*abs(v[l])+e
            end
            j+=1
        end
        prune!(live,a-b,1,length(live))
        prune!(live,-a-b,1,length(live))
        any(live) || return true
    end
    false
end

# Validate one explicit profile against every supplied radius, in
# exact rational arithmetic. The centered argument has square <=10.
# The Taylor remainder through degree 39 is bounded by 10^20/40!.
function trig(t)
    a,b=one(t),t
    c,d=a,b
    for j in 2:2:38
        c*= -t*t/((j-1)*j)
        d*= -t*t/(j*(j+1))
        a+=c
        b+=d
    end
    a,b
end

function certify(t,y,err,scale,m,frequency,coefficients)
    all(isfinite,coefficients) && isfinite(frequency) || return nothing
    f=Rat(frequency)
    f>=0 && f*f<=40 || return nothing
    a,b,c,u,v=Rat.(coefficients[1:5])
    q=Rat.(coefficients[6:end])
    jumps=isempty(m.signs) ? q : m.signs.*only(q)
    noise=(abs(u)+abs(v))*big(10)^20/factorial(big(40))
    noise<=err || return nothing
    K=2abs(c)+f^2*(abs(u)+abs(v))
    low=one(f)+maximum(y)
    worst=zero(f)
    for (i,s) in enumerate(t)
        value=a+s*(b+s*c)
        if !iszero(noise)
            cs,sn=trig(f*(s-1//2))
            value+=u*cs+v*sn
        end
        for (index,step) in zip(m.at,jumps)
            value+=step*max(zero(f),s-t[index])
        end
        residual=abs(value-y[i])+noise
        residual<=err || return nothing
        low=min(low,value-noise)
        worst=max(worst,residual)
    end
    # Between samples, all hinge terms are affine. The second
    # derivative bound limits the departure from each endpoint chord.
    low-=K*maximum(diff(t))^2/8
    low>0 || return nothing
    keep=findall(!iszero,jumps)
    return (;at=m.at[keep],jumps=scale.*jumps[keep],frequency=f,
            quadratic=(scale*a,scale*b,scale*c),cosine=scale*u,sine=scale*v,
            residual=scale*worst,minimum_radius=scale*low)
end

# Floating point locates a compatible example only. A failed search
# never rejects a hypothesis. Minimize the residual from projection
# over a grid and refine each local minimum.
function propose(X,r,m)
    A=basis(X,m)
    function trial(f)
        z=f.*(X.-.5)
        B=iszero(f) ? A : hcat(A,cos.(z),sin.(z))
        c=B\r
        v=iszero(f) ? [c[1:3];0.;0.;c[4:end]] : [c[1:3];c[end-1:end];c[4:end-2]]
        return (norm(B*c-r),f,v)
    end
    grid=range(0.,prevfloat(sqrt(40.)),length=17)
    fits=trial.(grid)
    best=argmin(first,fits)
    a=(3-sqrt(5.))/2
    for i in eachindex(fits)
        i>1 && fits[i-1][1]<fits[i][1] && continue
        i<length(fits) && fits[i+1][1]<fits[i][1] && continue
        u,v=grid[max(1,i-1)],grid[min(i+1,end)]
        l=trial(u+a*(v-u))
        h=trial(v-a*(v-u))
        while v-u>1.e-11
            if l[1]<h[1]
                v=h[2]
                h=l
                l=trial(u+a*(v-u))
            else
                u=l[2]
                l=h
                h=trial(v-a*(v-u))
            end
        end
        best=argmin(first,(best,l,h))
    end
    return best,fits
end

# If the least-squares projection misses one sample, try a minimax
# fit at the same frequency. A full-rank block of p+1 rows gives a
# left null vector whose signs suggest the active residuals. Only an
# independently certified example counts, even at a rank deficiency.
function centered_witness(t,y,err,scale,m,x,r)
    best,grid=propose(x,r,m)
    limit=input_float(err)
    for (loss,f,c) in (best,grid...)
        loss<=sqrt(length(t))*limit+1.e-11 || continue
        w=certify(t,y,err,scale,m,f,c)
        !isnothing(w) && return w
        z=f.*(x.-.5)
        A=basis(x,m)
        iszero(f) || (A=hcat(A,cos.(z),sin.(z)))
        n,p=size(A)
        for mask in 1:((1<<n)-1)
            count_ones(mask)==p+1 || continue
            I=findall(i->!iszero(mask&(1<<(i-1))),1:n)
            D=A[I,:]
            F=svd(D;full=true)
            F.S[end]>sqrt(eps())*F.S[1] || continue
            u=F.U[:,end]
            target=r[I]
            rhs=target-sign.(u)*(dot(u,target)/sum(abs,u))
            b=F\rhs
            maximum(abs,A*b-r)<=limit+1.e-11 || continue
            v=iszero(f) ? [b[1:3];0.;0.;b[4:end]] : [b[1:3];b[end-1:end];b[4:end-2]]
            w=certify(t,y,err,scale,m,f,v)
            !isnothing(w) && return w
        end
    end
    nothing
end

# Proposed fits only. Work on a dyadic grid and use exact integer
# exchanges to avoid losing the last digits to normal equations.
# Only certify, called on the original data, can accept a fit.
const GRID = big(1)<<144

# Express the current rows in the new basis replacing row k by v.
# R has common denominator d. The determinant update is fraction-free.
function exchange!(R,d,k,v)
    for j in axes(R,2)
        j==k && continue
        for i in axes(R,1)
            R[i,j]=div(R[i,j]*v[k]-R[i,k]*v[j],d)
        end
    end
    v[k]
end

# Minimize max |A*c-y| in grid units. For an active observation with
# residual sign h, its constraint is h*A[i,:]*c+E >= h*y[i].
# R/d maps active right hand sides to predictions, scaled coefficients
# and the maximum residual E. Its last row gives the dual weights.
function minimax(A,y)
    n,p=size(A)
    n>p || return nothing
    I=Int[]
    # First interpolate on any p independent observations.
    # A sign flip keeps each new denominator positive.
    R=zeros(BigInt,n+p+1,p+1)
    R[1:n,1:p]=A
    for i in 1:p
        R[n+i,i]=GRID
    end
    d=big(1)
    for k in 1:p
        j=argmax(abs.(R[1:n,k]))
        iszero(R[j,k]) && return nothing
        R[j,k]<0 && (R[:,k].*=-1)
        d=exchange!(R,d,k,R[j,:])
        push!(I,j)
    end
    # Complete the basis with one further observation. Choose signs
    # from its dependence on the first p rows so that the dual weights
    # are nonnegative. A row with zero weight can take either sign.
    j=first(i for i in 1:n if i ∉ I)
    a=R[j,1:p]
    h=d*y[j]<dot(a,y[I]) ? -1 : 1
    signs=[v*h>0 ? -1 : 1 for v in a]
    for i in 1:p
        R[:,i].*=signs[i]
        R[:,end].-=R[:,i]
    end
    R[end,end]=d
    d=exchange!(R,d,p+1,h*R[j,:]+R[end,:])
    push!(I,j)
    push!(signs,h)
    # Most violated constraint enters. The dual ratio test keeps
    # weights nonnegative. A stalled exchange only loses a proposal.
    for _ in 1:4n
        z=R*(signs.*y[I])
        r=d*y-z[1:n]
        j=argmax(abs.(r))
        if abs(r[j])<=z[end]
            c=Rat[round(BigInt,u//d)//GRID for u in z[n+1:n+p]]
            return (;c,loss=z[end]//(d*GRID),at=I,weights=signs.*R[end,:])
        end
        h=r[j]>0 ? 1 : -1
        v=h*R[j,:]+R[end,:]
        k=0
        for i in eachindex(v)
            v[i]>0 || continue
            if k==0 || R[end,i]*v[k]<R[end,k]*v[i]
                k=i
            end
        end
        k==0 && return nothing
        d=exchange!(R,d,k,v)
        I[k],signs[k]=j,h
    end
    nothing
end

# Angle is already in grid units. Terms beyond degree 47 are not
# needed to locate a proposal. The acceptance bounds are separate.
function grid_trig(x)
    u=div(-x*x,GRID)
    c=a=GRID
    s=b=x
    for j in 2:2:46
        c=div(c*u,GRID*(j-1)*j)
        s=div(s*u,GRID*j*(j+1))
        a+=c
        b+=s
    end
    a,b
end

function refined_witness(t,y,err,scale,m)
    A=round.(BigInt,basis(t,m).*GRID)
    s=A[:,2].-(GRID>>1)
    all(>(0),diff(s)) || return nothing
    r=round.(BigInt,y.*GRID)
    function trial(w)
        wave=[grid_trig(div(w*x,GRID)) for x in s]
        B=iszero(w) ? A : hcat(A,first.(wave),last.(wave))
        fit=minimax(B,r)
        isnothing(fit) && return nothing,0
        c=fit.c
        u,v=iszero(w) ? (zero(Rat),zero(Rat)) : (c[end-1],c[end])
        a=[c[1:3];u;v;iszero(w) ? c[4:end] : c[4:end-2]]
        if fit.loss<=err+1//GRID
            ex=certify(t,y,err,scale,m,w//GRID,a)
            !isnothing(ex) && return ex,0
        end
        # A signed dual sum of sample derivatives suggests the
        # direction of decreasing minimax error, including near a
        # change of active rows. It never rules out a frequency.
        z=sum(b*s[i]*(u*wave[i][2]-v*wave[i][1])
              for (i,b) in zip(fit.at,fit.weights))
        nothing,sign(z)
    end
    # The polynomial subfamily covers zero frequency. Sample the
    # positive band separately. Bisect where the signed slope goes
    # from negative to positive. The search need not be complete.
    w,_=trial(big(0))
    !isnothing(w) && return w
    top=isqrt(40*GRID^2)
    right=top
    dir=0
    for k in 8:-1:0
        left=iszero(k) ? GRID>>12 : (k*top)>>3
        w,slope=trial(left)
        !isnothing(w) && return w
        if slope<0 && dir>0
            lo,hi=left,right
            for _ in 1:88
                mid=(lo+hi)>>1
                w,grad=trial(mid)
                !isnothing(w) && return w
                iszero(grad) && break
                grad<0 ? (lo=mid) : (hi=mid)
            end
        end
        right,dir=left,slope
    end
    nothing
end

# The input values are exact stored numbers. Normalize the height
# and radius separately before making small outward enlargements.
function number(x)
    x isa Union{Integer,Rational,Float16,Float32,Float64} && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("use finite integer, rational or binary floating inputs"))
    Rat(x)
end

function analyze(heights,radius,allowance,mode,limit)
    limit isa Integer && !(limit isa Bool) && 0<=limit<=3 ||
        throw(ArgumentError("max_jumps must be an integer from 0 to 3"))
    heights isa AbstractVector && radius isa AbstractVector ||
        throw(ArgumentError("supply vectors of stations and radii"))
    n=length(heights)
    n==length(radius) && 9<=n<=12 || throw(ArgumentError("supply 9 to 12 paired stations and radii"))
    mode===:equal || mode===:free || throw(ArgumentError("choose :equal or :free jumps"))
    t=Rat[number(s) for s in heights]
    y=Rat[number(r) for r in radius]
    e=number(allowance)
    e>=0 && minimum(y)>0 || throw(ArgumentError("require positive radii and nonnegative error"))
    all(>(0),diff(t)) || throw(ArgumentError("station heights must be strictly increasing"))
    t=(t.-t[1])./(t[end]-t[1])
    scale=maximum(y)
    y=y./scale
    err=e/scale
    x=input_float.(t)
    r=input_float.(y)
    # A positive constant fits whenever the radius intervals overlap.
    # Otherwise err<1/2 in normalized units, as used in the overflow bound.
    if 1-minimum(y)<=2err
        value=(minimum(y)+1)/2
        w=certify(t,y,err,scale,Breaks(Int[],Int[]),0,[value;0;0;0;0])
        isnothing(w) && error("constant profile did not verify")
        return (;status=:compatible,required=Int[],witness=w)
    end
    options=variants(n,mode===:equal,Int(limit))
    # Rounding each measured radius down costs at most one additional
    # grid unit. This only loosens exclusions. Witness checks always
    # use the exact supplied heights, radii and error.
    q=BigInt[floor(BigInt,S*s) for s in t]
    u=Int128[floor(Int128,Y*a) for a in y]
    budget=1+ceil(Int128,Y*err)
    C=kernel(q)
    remaining=Breaks[]
    found=nothing
    needed=collect(2:n-1)
    for m in options
        # Once the intersection is empty, this procedure can neither
        # require a location nor exclude every configuration. A checked
        # example is still mandatory before reporting compatibility.
        isempty(needed) && break
        !isnothing(found) && all(in(m.at),needed) && continue
        if !isempty(m.at)
            excluded(q,C,u,budget,m) && continue
        end
        if isnothing(found)
            if iszero(err)
                # Independent columns: a vanishing second divided
                # difference away from every knot fixes the quadratic
                # coefficient, and each hinge then fixes its own jump.
                B=basis(t,m)
                c=(B'*B)\(B'*y)
                found=certify(t,y,err,scale,m,0,[c[1:3];0;0;c[4:end]])
            elseif all(>(0),diff(x))
                found=try
                    centered_witness(t,y,err,scale,m,x,r)
                catch ex
                    ex isa Union{LinearAlgebra.LAPACKException,LinearAlgebra.SingularException} || rethrow()
                    nothing
                end
            end
            if !isnothing(found)
                intersect!(needed,found.at)
                continue
            end
            isempty(m.at) && excluded(q,C,u,budget,m) && continue
        end
        push!(remaining,m)
        intersect!(needed,m.at)
    end
    # Preserve every result of the original search. Only if it
    # would abstain, revisit configurations not already excluded.
    if isnothing(found) && !iszero(err)
        for m in remaining
            found=refined_witness(t,y,err,scale,m)
            isnothing(found) && continue
            intersect!(needed,found.at)
            break
        end
    end
    status=isnothing(found) ? (isempty(remaining) ? :incompatible : :unresolved) : :compatible
    return (;status,required=isnothing(found) ? Int[] : needed,witness=found)
end
end

"""
    bounded_profile(heights, radii; radial_error, jumps, max_jumps=3)

For an independently known family of short radial sweeps, test which
interior stations require a change in radial derivative. Supply 9 to 12
strictly increasing station heights and positive radii. The inputs may
be integers, rationals, Float16, Float32 or Float64. The heights are
exact. Include conversion, position, registration and any interpolation
errors in the absolute error allowance on **each radius**. A noise
standard deviation alone is insufficient.

In normalized height s from zero to one, assume a quadratic plus one
sinusoid, frequency f in radians per strip with 0 ≤ f² ≤ 40. Permit up to
three jumps in derivative at interior samples, separated by an unaffected
sample. If the design gives a tighter upper bound on their number,
supply that integer as `max_jumps`. It may range from zero to three.
Set jumps to :equal for a common absolute jump with either sign,
or :free for separate magnitudes. No other transitions are allowed. The
radius must stay positive. A smooth continuation outside this family
can produce identical samples. This test supplies no automatic mesh mark.

The returned fields are status, required and witness. Status :compatible
gives a checked example and a conservative vector of required one-based
station indices. These are positions in the supplied vectors. The example
has quadratic
a+b*s+c*s^2, cosine and sine at f*(s-1/2), plus each jump times the
positive part of s-s[at]. The residual is an upper bound and
minimum_radius is a positive lower bound. The example need not be unique.
Only the required indices have survived exclusion of every competing
configuration without that index. All others are undetermined.

Status :incompatible excludes the entire family. Status :unresolved
means neither a checked example nor complete exclusion was obtained.
In both cases witness is nothing and required is empty. Finite frequency
subdivision and rounded exclusion bounds can lose information. Exact
examples at zero error are sought only in the piecewise polynomial
subfamily. The search can stop when no station remains required.

Require gradual underflow. A thread that flushes subnormals to zero
raises an ArgumentError before conversion.
"""
function bounded_profile(heights,radii; radial_error, jumps, max_jumps=3)
    standard_subnormals()
    RadialCertificates.analyze(heights,radii,radial_error,jumps,max_jumps)
end
