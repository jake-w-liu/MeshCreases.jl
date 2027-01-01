# On a twisted fold the two transverse slopes can exchange order.
# Fit |x| (a + b*t)/2, with t between -1 and 1 on the path. A
# neighboring fold can have a constant jump. Fit it too, but only
# propose a new ray when the fitted jump changes sign.

# The transverse distance must vanish on every measured fold
# vertex, even if the line curves in the projected coordinate system.
# Interpolate in station order and continue each end at its last
# observed transverse offset outside the measured interval.
function track_distance(c)
    (;x,s) = c.data
    ids = s[first(c.line)]<s[last(c.line)] ? c.line : reverse(c.line)
    along = s[ids]
    function offset(v)
        j = searchsortedfirst(along,v)
        j>length(ids) && return x[last(ids)]
        (j==1 || v==along[j]) && return x[ids[j]]
        t = (v-along[j-1])/(along[j]-along[j-1])
        return (1-t)*x[ids[j-1]]+t*x[ids[j]]
    end
    return merge(c,(data=merge(c.data,(x=x-offset.(s),)),))
end

function twist_modes(charts,n)
    H = zeros(n,2length(charts))
    ts = Vector{Float64}[]
    for (j,c) in enumerate(charts)
        (;s,x,h) = c.data
        a,b = extrema(view(s,c.line))
        t = (2 .* s .- (a+b))./(b-a)
        push!(ts,t)
        H[:,2j-1] .= (h/2).*abs.(x)
        H[:,2j] .= view(H,:,2j-1).*t
    end
    return H,ts
end

# Residualize each pair against the smooth part and all paths
# already selected. In a rectangular grid the full system may
# be singular even if a single complete crease fits exactly.
function twist_fit(B,H,z,margin)
    n,m = length(z),size(H,2)÷2
    active = Int[]
    A = B
    while length(active)<m
        p = size(A,2)
        # Bound work before each new fit, including after a tie.
        (n>=p+5 && n*max(16,m)*(1+length(active))^2<=1<<20) || return nothing
        d = fit_scales(A,4)
        minimum(d)>0 && all(isfinite,d) || return nothing
        q = qr(A./d')
        s = svdvals(q.R)
        last(s)>TIE*first(s) || return nothing
        Y = q.Q' * hcat(z,H)
        residual = view(Y,p+1:n,1)
        cost = sum(abs2,residual)
        cost>n*TIE^2 || break
        scores = zeros(m)
        for i in 1:m
            i in active && continue
            u,v = view(Y,p+1:n,2i),view(Y,p+1:n,2i+1)
            a,b = norm(u),norm(v)
            a>TIE*norm(view(H,:,2i-1)) && b>TIE*norm(view(H,:,2i)) || continue
            u ./= a
            v .-= dot(u,v).*u
            h = norm(v)
            h>2TIE*b || continue
            scores[i] = dot(u,residual)^2 + (dot(v,residual)/h)^2
        end
        best = maximum(scores)
        best>n*TIE^2 + 2margin^2*max(0.,cost-best)/(n-p-2) || break
        append!(active,findall(>=(best*(1-sqrt(TIE))),scores))
        n*max(16,m)*length(active)^2<=1<<20 || return nothing
        A = hcat(B,H[:,[k for i in active for k in (2i-1,2i)]])
    end
    isempty(active) && return nothing
    return active,A
end

# Formal scatter for any one linear combination of coefficients.
# Use it for screening model changes, never as a field error bound.
function twist_scatter(fit,n,terms...)
    e = zeros(length(fit.d))
    for (k,x) in terms
        e[k] = x/fit.d[k]
    end
    return fit.resid*norm(fit.R'\e)/sqrt(n-length(e))
end

function reversal(fit,n,j,margin)
    a,b = fit.coef[j],fit.coef[j+1]
    abs(a)<abs(b) && abs(a)+abs(b)<.5 || return false
    return all((-1.,1.)) do t
        s = twist_scatter(fit,n,(j,1.),(j+1,t))
        abs(a+b*t)>margin*max(s,TIE)
    end
end

# A gap at the zero of a linear jump can look like a single twist.
# Compare a cubic jump on the same path. Test extrema of its
# difference from the affine estimate, including interior extrema.
function cubic_support(A,z,j,t,fit,fixed_sign=false)
    x = view(A,:,j)
    high = regression(hcat(A,x.*t.^2,x.*t.^3),z,fit.degree)
    isnothing(high) && return false
    n = length(z)
    fit.resid^2<=(1+8/(n-length(high.coef)))*high.resid^2+n*TIE^2 && return true
    u,v = fit.coef[j],fit.coef[j+1]
    a,b = high.coef[j]-u,high.coef[j+1]-v
    c,d = high.coef[end-1],high.coef[end]
    # On a single-signed trace the smaller endpoint controls
    # whether the jump can disappear. A twist crosses zero.
    scale = fixed_sign ? abs(u)-abs(v) : abs(u)+abs(v)
    close(t) = abs(a+t*(b+t*(c+t*d)))<scale/3
    close(-1.) && close(1.) || return false
    disc = c*c-3b*d
    disc>0 || return true
    q = -c-copysign(sqrt(disc),c)
    return (abs(q)>=3abs(d) || close(q/(3d))) && (abs(b)>=abs(q) || close(b/q))
end

# Test for a local loss of jump on windows along the path. A window
# contributes the restriction of the two fitted terms to its bins.
# Remove the component explained by every column of the full fit
# before measuring the improvement from reducing that contribution.
function unbroken_twist(A,z,j,t,line,fit,m)
    n,p = size(A)
    stations = sort(t[line])
    cuts = (stations[1:end-1]+stations[2:end])/2
    # A point halfway between stations gets its own bin. Rounding it
    # toward either station would depend on traversal direction.
    bins = 2length(stations)-1
    Q = Matrix(qr(A./fit.d').Q)
    sums = zeros(p+2,bins+1)
    r = z-A*fit.coef
    for i in 1:n
        b = searchsortedfirst(cuts,t[i])
        left = b>1 && t[i]-cuts[b-1]<=TIE
        right = b<=length(cuts) && cuts[b]-t[i]<=TIE
        left && right && return false
        k = 2b + Int(right) - Int(left)
        v = A[i,j]*fit.coef[j]+A[i,j+1]*fit.coef[j+1]
        sums[1,k] += v*r[i]
        sums[2,k] += v*v
        for l in 1:p
            sums[2+l,k] += v*Q[i,l]
        end
    end
    cumsum!(sums,sums;dims=2)
    threshold = 2log(2n*m*bins)*fit.resid^2/(n-p)+n*TIE^2
    tested = false
    width = 1
    while width<=bins
        for start in 1:bins-width+1
            stop = start+width
            dotr = sums[1,stop]-sums[1,start]
            mag = sums[2,stop]-sums[2,start]
            energy = mag-sum(l->(sums[l,stop]-sums[l,start])^2,3:p+2)
            energy>TIE*mag || continue
            tested = true
            -3dotr>energy && dotr^2>threshold*energy && return false
        end
        width *= 2
    end
    return tested
end

# A smooth graph can meet the sharp profile at the center and
# match its height, slope and curvature at either shoulder. Use
# the half-width reaching the median neighbor on both sides.
function contact_width(topology,c)
    (;x,h) = c.data
    m = topology.m
    left,right = Float64[],Float64[]
    for (i,j) in zip(c.line,Iterators.drop(c.line,1))
        edge = topology.index[minmax(i,j)]
        # A fan bounded by a chord of a curved path can put a
        # third path vertex opposite this edge. After centering it
        # supplies no transverse sample on either side.
        a,b = map(f -> sum(m.facets[f])-i-j,m.neighbors[edge])
        c.data.outside[a] && c.data.outside[b] || return nothing
        u,v = minmax(x[a],x[b])
        u<0<v || return nothing
        push!(left,-h*u)
        push!(right,h*v)
    end
    function middle(v)
        sort!(v)
        n = length(v)
        return (v[(n+1)÷2]+v[1+n÷2])/2
    end
    return max(middle(left),middle(right))
end

function beats_twist_bends(A,z,j,col,t,c,fit,topology)
    n,p = size(A)
    a,b = fit.coef[j],fit.coef[j+1]
    (;outside,x,h) = c.data
    slack = sqrt(n)*TIE
    # Allow a lift of either sign proportional to the local jump.
    lift = zeros(n)
    for k in c.line
        lift[k] = h*(a+b*t[k])
    end
    alt = regression(hcat(A,lift),z,fit.degree)
    isnothing(alt) && return false
    abs(last(alt.coef))<=2twist_scatter(alt,n,(p+1,1.))+TIE || return false
    test = copy(A)
    for width in (.5,1.,2.)
        test[:,j] .= h.*shoulder.(x,width)
        test[:,j+1] .= view(test,:,j).*t
        test[:,col] .= view(test,:,j).*x
        smooth = regression(test,z,fit.degree)
        !isnothing(smooth) && smooth.resid+slack>fit.resid || return false
    end
    # Compare a contact splice with a fold. Both vanish exactly on
    # the path, so small displacements of its vertices favor neither.
    w = contact_width(topology,c)
    isnothing(w) && return false
    for k in 1:n
        q = abs(h*x[k])/w
        r = q*q
        y = q>=1 ? A[k,j] : w*r*(15+r*(-10+3r))/16
        test[k,j] = outside[k] ? y : 0.
        test[k,j+1] = test[k,j]*t[k]
        test[k,col] = test[k,j]*x[k]
    end
    smooth = regression(test,z,fit.degree)
    isnothing(smooth) && return false
    return fit.resid+slack<smooth.resid
end

# A fold with one fixed transverse shift has an intercept step
# proportional to its jump. At the reversal both must vanish.
# Include motion of the fitted zero t = -u/v in the linearized
# scatter of the step r+s*t. No division by the jump at the zero.
function meeting_at_reversal(fit,j,h,n)
    u,v = fit.coef[j],fit.coef[j+1]
    abs(u)<abs(v) || return false
    r,s = fit.coef[end-1],fit.coef[end]
    for e in (-1.,1.)
        4abs(r+e*s)<h*abs(u+e*v) || return false
    end
    p = length(fit.coef)
    t,g = -u/v,-s/v
    scatter = twist_scatter(fit,n,(j,g),(j+1,g*t),(p-1,1.),(p,t))
    return abs(r+s*t)<=2scatter+TIE
end

function follows_twist(A,z,j,col,t,c,fit,topology,m)
    (;h,x,outside) = c.data
    a,b = fit.coef[j],fit.coef[j+1]
    fit.resid<sqrt(length(z))*h*abs(b) || return false
    # Omit every path vertex. Independent intercepts on both sides
    # let the extrapolated faces intersect away from the measured line.
    side = sign.(x[outside])
    branches = regression(hcat(A[outside,:],side,side.*t[outside]),z[outside],fit.degree)
    isnothing(branches) && return false
    u,v = branches.coef[j],branches.coef[j+1]
    abs(a-u)+abs(b-v)<(abs(b)-abs(a))/3 || return false
    meeting_at_reversal(branches,j,h,count(outside)) || return false
    return cubic_support(A,z,j,t,fit) &&
           beats_twist_bends(A,z,j,col,t,c,fit,topology) &&
           unbroken_twist(A,z,j,t,c.line,fit,m)
end

function twisting_paths(X,topology,charts,rounded)
    result = BitSet[]
    m,n = length(charts),length(X)
    (m>0 && n*max(16,m)<=1<<16) || return result
    charts = track_distance.(charts)
    x,y,z = ntuple(j->[p[j] for p in X],3)
    B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
    H,ts = twist_modes(charts,n)
    margin = sqrt(2log(2n*m))
    picked = twist_fit(B,H,z,margin)
    isnothing(picked) && return result
    active,D = picked
    fit = regression(D,z,4)
    isnothing(fit) && return result
    ids = [j for j in eachindex(active) if reversal(fit,n,size(B,2)+2j-1,margin)]
    isempty(ids) && return result
    # Include fifth- and sixth-order bending before interpreting
    # a reversal. Smooth saddle terms can otherwise imitate a fold.
    # Shearing t into t + k*x adds a multiple of x*abs(x).
    # That term is continuously differentiable across the line.
    # Omitting it can produce a spurious intercept step on a real fold.
    C = [view(H,:,2i-1).*charts[i].data.x for i in active]
    powers = [x.^i .* y.^(d-i) for d in 5:6 for i in 0:d]
    low = size(B,2)
    A = hcat(B,powers...,view(D,:,low+1:size(D,2)),C...)
    high = regression(A,z,6)
    isnothing(high) && return result
    for k in ids
        i = active[k]
        base = low+2k-1
        j = base+length(powers)
        reversal(high,n,j,margin) || continue
        a,b = high.coef[j],high.coef[j+1]
        abs(a-fit.coef[base])+abs(b-fit.coef[base+1])<(abs(b)-abs(a))/3 || continue
        c = charts[i]
        col = size(A,2)-length(active)+k
        follows_twist(A,z,j,col,ts[i],c,high,topology,m) || continue
        line = BitSet()
        mark_path!(line,topology,c.line)
        any(path->!isdisjoint(path,line),rounded) || push!(result,line)
    end
    return result
end

# For a shallow curved path, measure departures from a parabola
# fitted to its vertices. The shear x -> x - q(s) preserves area
# and side. Bound the slope over the whole sheet, extrapolation
# included. Use the original Cartesian coordinates for the wall.
function bend!(x,s,line,span)
    span>TIE || return false
    maximum(abs,view(x,line))*(length(line)-1)>=.05span || return false
    t = s[line]/span
    fit = regression(hcat(ones(length(line)),t,t.^2),x[line])
    isnothing(fit) && return false
    a,b,c = fit.coef
    slope(y) = (b+2c*y/span)/span
    all(y -> abs(slope(y))<1,extrema(s)) || return false
    for i in eachindex(s)
        v = s[i]/span
        x[i] -= a+v*(b+c*v)
    end
    # track_distance interpolates the residual linearly. Check
    # both one-sided derivatives at every interior station.
    for (i,j) in zip(line,Iterators.drop(line,1))
        shift = (x[j]-x[i])/(s[j]-s[i])
        abs(slope(s[i])+shift)<1 && abs(slope(s[j])+shift)<1 || return false
    end
    return true
end

# The intersection of the extrapolated walls must remain near the
# sampled path. Omit all path vertices and allow a transverse
# step that varies along the path.
function meets_curve(A,z,j,t,c,fit)
    (;outside,h,x) = c.data
    side = sign.(x[outside])
    alt = regression(hcat(A[outside,:],side,side.*t[outside]),z[outside],fit.degree)
    isnothing(alt) && return false
    a,b = fit.coef[j],fit.coef[j+1]
    u,v = alt.coef[j],alt.coef[j+1]
    abs(a-u)+abs(b-v)<(abs(a)-abs(b))/3 || return false
    p = size(A,2)
    d = h*(minimum(abs,x[outside])/2-TIE)
    d>0 || return false
    # The two extrapolations differ by a quadratic in transverse
    # position y. Linearizing at zero can invent an intersection.
    # Require opposite signs on the two sides throughout the path.
    # At fixed y, the signed height difference minus the scatter
    # is concave in station r, so its minimum occurs at an end.
    for r in (-1.,1.), y in (-d,d)
        step = alt.coef[p+1]+r*alt.coef[p+2]
        gap = y*(u+r*v+alt.coef[p]*y/h)+2step
        sigma = twist_scatter(alt,count(outside),(j,y),(j+1,r*y),(p,y*y/h),(p+1,2.),(p+2,2r))
        sign(a)*sign(y)*gap>2sigma+TIE || return false
    end
    return true
end

function follows_curve(B,z,c,topology,m)
    n = length(z)
    H,ts = twist_modes((c,),n)
    t = only(ts)
    D = hcat(H,view(H,:,1).*c.data.x)
    A = hcat(B,D)
    fit = regression(A,z,6)
    isnothing(fit) && return false
    j = size(B,2)+1
    a,b = fit.coef[j],fit.coef[j+1]
    jump = abs(a)-abs(b)
    abs(a)+abs(b)<.5 && jump>0 && fit.resid<sqrt(n)*c.data.h*jump || return false
    margin = sqrt(2log(2n*m))
    for r in (-1.,1.)
        abs(a+b*r)>margin*max(TIE,twist_scatter(fit,n,(j,1.),(j+1,r))) || return false
    end
    low = regression(hcat(view(B,:,1:15),D),z,4)
    isnothing(low) && return false
    abs(a-low.coef[16])+abs(b-low.coef[17])<jump/3 || return false
    return meets_curve(A,z,j,t,c,fit) && cubic_support(A,z,j,t,fit,true) &&
           unbroken_twist(A,z,j,t,c.line,fit,m) &&
           beats_twist_bends(A,z,j,size(A,2),t,c,fit,topology)
end

function curved_paths(E,X,topology,candidates,rounded)
    result = Vector{Int}[]
    m,n = length(candidates),length(X)
    m>0 && n*max(16,m)<=1<<16 || return result
    B = z = nothing
    for line in candidates
        track = [topology.index[minmax(i,j)] for (i,j) in zip(line,Iterators.drop(line,1))]
        all(k -> fitted_fold(E,k),track) || continue
        all(k -> signbit(E.excess[k])==signbit(E.excess[first(track)]),track) || continue
        any(path->!isdisjoint(path,track),rounded) && continue
        data = local_chart(X,topology,line,true)
        isnothing(data) && continue
        c = track_distance((;line,data))
        if isnothing(B)
            x,y,z = ntuple(k->[p[k] for p in X],3)
            B = hcat([x.^i .* y.^(d-i) for d in 0:6 for i in 0:d]...)
        end
        follows_curve(B,z,c,topology,m) && push!(result,track)
    end
    return result
end

# A trace can end before the boundary. Fill only internal holes,
# with two consecutive rays on each side. Test against the original
# mask so that one restored segment cannot support another.
function interior_rays!(ray,input,track)
    selected = ray[input[track]]
    i = 1
    while i<=length(track)
        if selected[i]
            i += 1
            continue
        end
        start = i
        while i<=length(track) && !selected[i]
            i += 1
        end
        if start>=3 && i<length(track) &&
           selected[start-2] && selected[i+1]
            for k in start:i-1
                ray[input[track[k]]] = true
            end
        end
    end
end
