"""
    ray_variation(contributions, selected; variable=nothing, component_error=0)

Find the largest possible change to one complex signal when any subset
of the variable ray choices can switch. Each entry of `contributions`
is the contribution **when present**, including its phase. Supply a
Boolean vector `selected` for the current mask. By default allow every
choice to change. A Boolean vector `variable` can fix individual entries
by setting them to false. Vector positions are counted from one.

Return `squared`, the exact maximum squared magnitude of the change,
a maximizing `mask`, and its nominal `change` (alternative minus current).
By default the sum is exact. If rounding or other errors affect the
**change**, give an independent upper bound `component_error` on each
of its real and imaginary errors, valid for every alternative. Then
`squared` maximizes over that entire square as well as the masks.
The returned `change` uses the supplied contributions without that error.
The inputs may have finite integer, rational, Float16, Float32 or Float64
components. The result treats the stored numbers as exact.

Each contribution must be fixed independently of all other choices.
For a station switched as one unit, sum its terms first and use one
entry. Additional constraints among choices can make the bound loose.
If changing a choice changes the reflection, visibility or diffraction
coefficients of other rays, this bound does not apply. It measures
sensitivity to the mask alone. It gives no bound on the error of the
physical model or on the error in supplied contributions.

Require gradual underflow. A thread that flushes subnormals to zero
raises an ArgumentError before conversion.
"""
function ray_variation(contributions, selected; variable=nothing, component_error=0)
    standard_subnormals()
    contributions isa AbstractVector || throw(ArgumentError("supply a vector of ray contributions"))
    n=length(contributions)
    function check(flags)
        flags isa AbstractVector{Bool} && length(flags)==n ||
            throw(ArgumentError("expected a Boolean vector of length $n"))
        Base.require_one_based_indexing(flags)
    end
    Base.require_one_based_indexing(contributions)
    check(selected)
    isnothing(variable) || check(variable)
    mask=BitVector(selected)
    function value(x)
        x isa Union{Integer,Rational,Float16,Float32,Float64} && !(x isa Bool) && isfinite(x) ||
            throw(ArgumentError("expected finite integer, rational or binary floating components"))
        return Rational{BigInt}(x)
    end
    # Translate the subset sums to a polygon whose generators all
    # point into the upper half-plane, with positive horizontal ties.
    error=value(component_error)
    error>=0 || throw(ArgumentError("component_error must be nonnegative"))
    scale=denominator(error)
    u=Tuple{Rational{BigInt},Rational{BigInt},Int}[]
    for i in eachindex(contributions)
        z=contributions[i]
        z isa Union{Real,Complex} || throw(ArgumentError("expected real or complex ray contributions"))
        # Julia represents the imaginary unit im as Complex{Bool}.
        z isa Complex{Bool} && (z=Complex{Int}(z))
        x,y=value(real(z)),value(imag(z))
        isnothing(variable) || variable[i] || continue
        iszero(x) && iszero(y) && continue
        scale=lcm(scale,denominator(x),denominator(y))
        push!(u,(x,y,i))
    end
    x=y=big(0)
    sides=Tuple{BigInt,BigInt,Int}[]
    lift(a)=numerator(a)*div(scale,denominator(a))
    for (a,b,i) in u
        dx,dy=lift(a),lift(b)
        if mask[i]
            dx,dy=-dx,-dy
        end
        if dy<0 || (iszero(dy) && dx<0)
            x+=dx
            y+=dy
            mask[i]=!mask[i]
            dx,dy=-dx,-dy
        end
        push!(sides,(dx,dy,i))
    end
    # Sweep the supporting direction through a full turn. Parallel
    # steps can be visited separately. Each intermediate point is
    # still an attainable choice. A maximum of the squared norm is
    # attained at a vertex. Record a step index to avoid repeated
    # copies of the entire mask.
    sort!(sides;lt=(a,b)->a[1]*b[2]>a[2]*b[1])
    e=lift(error)
    score(a,b)=(abs(a)+e)^2+(abs(b)+e)^2
    best=score(x,y)
    bx,by=x,y
    stop=step=0
    for sign in (1,-1), (dx,dy,_) in sides
        x+=sign*dx
        y+=sign*dy
        step+=1
        squared=score(x,y)
        if squared>best
            best,bx,by,stop=squared,x,y,step
        end
    end
    for k in 1:stop
        i=sides[mod1(k,length(sides))][3]
        mask[i]=!mask[i]
    end
    return (;squared=best//(scale*scale),mask,change=complex(bx//scale,by//scale))
end
