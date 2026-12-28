# An oval body can close at two poles without flat caps.
# A regular elliptic section has a unique center and a unique symmetric
# positive radius matrix R. Points x on it satisfy |R⁻¹(x-c)| = 1.
# Use that representation to remove changes of sample angle completely.
function ellipse_section(P,axis,u,v,tol,limit)
    fit = SurfaceModels.ellipse_model(P,axis,tol)
    isnothing(fit) && return nothing
    o,a,b,r,H,l = fit
    c = -(H\l)
    center = o+r*(c[1]*a+c[2]*b)
    U = @SMatrix [dot(u,a) dot(u,b); dot(v,a) dot(v,b)]
    x = [Vec2(dot(p-center,u),dot(p-center,v)) for p in P]
    Q = U*H*U'
    value = sum(p->dot(p,Q*p),x)/length(x)
    iszero(value) && return nothing
    B = value*inv(Q)
    # Positive square root of B by the Cayley-Hamilton identity.
    det(B)>0 && tr(B)>0 || return nothing
    g = sqrt(det(B))
    R = (B+g*I)/sqrt(tr(B)+2g)
    rinv = inv(R)
    norm(rinv)*tol < 0.01 || return nothing
    angle = 0.
    errors = 0.
    y = [rinv*p for p in x]
    for (i,p) in enumerate(y)
        q = y[mod1(i+1,length(y))]
        step = atan(p[1]*q[2]-p[2]*q[1],dot(p,q))
        TIE < step < limit-TIE || return nothing
        angle += step
        errors = max(errors,norm(x[i]-R*normalize(p)))
    end
    abs(angle-2pi)<TIE && errors<=tol || return nothing
    radius = Vec3(R[1,1],sqrt(2.)*R[1,2],R[2,2])
    return (;center,radius,errors)
end

# Each column of the fit represents one coordinate of the center
# or a component of the symmetric radius matrix. A section at fractional
# height s shrinks to either tip as sqrt(s*(1-s)). Analyze the smooth
# variation left after removing this factor.
function dome_design(s,h)
    A = hcat(ones(length(s)),s,s.^2)
    isnothing(h) && return A
    u = max.(s .- h,0.)
    return hcat(A,u,u.^2)
end

function dome_fit(s,Z,R,taper,h)
    A = dome_design(s,h)
    B = A[2:end-1,:].*taper
    wellposed(X) = (d=svdvals(X); d[end] > sqrt(eps())*d[1])
    wellposed(A) && wellposed(B) || return nothing
    c = A\Z
    b = B\R
    level = max(loft_residual(A*c-Z),loft_residual(B*b-R))
    return (; level, c, b)
end

# Quadratic Bernstein controls for each interval must all stay inside
# the cone of positive definite radius matrices, including at the tips.
function dome_regular(b,h,tol)
    stops = isnothing(h) ? (0.,1.) : (0.,h,1.)
    function positive(q)
        x,y,z = q
        return min(x,z)>tol && (x-tol)*(z-tol) > y^2/2
    end
    for (i,j) in zip(stops,Iterators.drop(stops,1))
        W = dome_design([i,(i+j)/2,j],h)*b
        p,v,q = eachrow(W)
        positive(p) && positive(q) && positive(2v-(p+q)/2) || return false
    end
    return true
end

# On a piecewise quadratic law the second divided differences of
# triples on either side of the break are constant, possibly with
# different values. Two consecutive changes straddle the break.
function dome_breaks(s,Z,R,taper)
    t = s[2:end-1]
    Y = hcat(Z[2:end-1,:],R./taper)
    first = diff(Y;dims=1)./diff(t)
    second = diff(first;dims=1)./(t[3:end]-t[1:end-2])
    diffnorm = [norm(a) for a in eachrow(diff(second;dims=1))]
    j = argmax(diffnorm)
    return max(3,j):min(length(t)-2,j+3)
end

function dome_shoulder(s,Z,R,tol,noise)
    t = s[2:end-1]
    taper = 2sqrt.(t.*(1 .- t))
    smooth = dome_fit(s,Z,R,taper,nothing)
    isnothing(smooth) && return nothing
    if smooth.level <= 4noise
        return dome_regular(smooth.b,nothing,tol) ? 0 : nothing
    end
    # Compare the maximum residual with a smooth law of equal size.
    # Ambiguous station choices give no vote.
    A = hcat((s.^k for k in 0:4)...)
    B = A[2:end-1,:].*taper
    base = max(loft_residual(A*(A\Z)-Z),loft_residual(B*(B\R)-R))
    result = nothing
    for k in dome_breaks(s,Z,R,taper)
        h = t[k]
        fit = dome_fit(s,Z,R,taper,h)
        isnothing(fit) && continue
        fit.level <= tol && 4max(fit.level,noise) < base || continue
        dome_regular(fit.b,h,tol) || continue
        isnothing(result) || return nothing
        # The fourth coefficient measures the slope change. A
        # change of curvature alone does not produce a crease.
        L = dome_design(s,h)
        U = L[2:end-1,:].*taper
        e = [0.,0.,0.,1.,0.]
        uncertainty = max(noise,fit.level)
        shift = norm(fit.c[4,:])/sum(abs,L'\e)
        stretch = norm(fit.b[4,:])/sum(abs,U'\e)
        result = max(shift,stretch)>uncertainty ? k : 0
    end
    return result
end

function domed_turns!(turn,E,planes,unit)
    m = E.mesh
    all(p -> p[2]>0,m.neighbors) || return
    rows = fan_stations(E,planes; poles=true)
    isnothing(rows) && return
    rings,labels,z,axis,adj,tol = rows
    X = m.points
    poles = findall(i -> labels[i]==0 && !isempty(adj[i]),eachindex(X))
    length(poles) == 2 || return
    sort!(poles;by=i->dot(X[i],axis))
    # Each pole must close the adjacent ring. A swapped pair also
    # passes the station and height checks but cuts across the shell.
    all(i -> labels[i]==1,adj[first(poles)]) || return
    all(i -> labels[i]==length(z),adj[last(poles)]) || return
    lo,hi = X[poles]
    heights = [dot(axis,lo);z;dot(axis,hi)]
    minimum(diff(heights))>100tol || return
    s = (heights .- heights[1])/(heights[end]-heights[1])
    ref = abs(axis[1]) < 0.75 ? Vec3(1,0,0) : Vec3(0,1,0)
    u = normalize(cross(axis,ref))
    v = cross(axis,u)
    project(p) = SurfaceModels.project(p,axis)
    Z = zeros(length(s),3)
    R = zeros(length(z),3)
    Z[1,:] .= project(lo)
    Z[end,:] .= project(hi)
    noise = max(128eps(E.size),4unit)
    for (j,ring) in enumerate(rings)
        section = ellipse_section(project.(X[ring]),axis,u,v,6tol,E.settings.steepest_turn)
        isnothing(section) && return
        Z[j+1,:] .= section.center
        R[j,:] .= section.radius
        noise = max(noise,section.errors,maximum(i->abs(dot(axis,X[i])-z[j]),ring))
    end
    noise <= tol || return
    shoulder = dome_shoulder(s,Z,R,tol,noise)
    if isnothing(shoulder)
        t = s[2:end-1]
        if isolated_section(s,Z,R,2sqrt.(t.*(1 .- t)),tol,noise)
            fill!(turn,SLIDING_TURN)
            return nothing
        end
        return ring_choices!(turn,E,labels,length(rings))
    end
    estimate = shoulder == 0 ? 0. : dome_angle(s,Z,R,shoulder,heights[end]-heights[1],tol)
    for (e,(a,b)) in enumerate(m.edges)
        change = shoulder>0 && labels[a]==labels[b]==shoulder
        turn[e] = change ? PARTIAL_TURN : SLIDING_TURN
    end
    return OvalShell(estimate,Vector{Tuple{Int,Float64}}[])
end

# Estimate the two velocities without using the ring under test.
# Each side must support its own quadratic, including a prediction
# of the omitted section. The rows of the pseudoinverse propagate a
# common error in the measured ordinates to the fitted derivatives.
function independent_velocities(s,Y,h,subset,tol)
    t = s[subset] .- h
    length(t)>=4 || return nothing
    A = hcat(ones(length(t)),t,t.^2)
    d = svdvals(A)
    d[end] > sqrt(eps())*d[1] || return nothing
    C = A\Y[subset,:]
    loft_residual(A*C-Y[subset,:]) <= tol || return nothing
    velocity = [0.,1.,0.]
    return (; prediction=C[1,:], slope=C[2,:], error=tol*sum(abs,A'\velocity))
end

function radius_matrix(v)
    x,y,z = v
    return @SMatrix [x y/sqrt(2.) ; y/sqrt(2.) z]
end

# For unit u in circular coordinates the transverse normal is
# R⁻¹u / |R⁻¹u|. A definite symmetric part of R⁻¹ΔR' supplies
# one sign around the entire ring. Account for the center motion.
function dome_angle(s,Z,R,k,height,tol)
    t = s[2:end-1]
    5 <= k <= length(t)-4 || return 0.
    taper = 2sqrt.(t.*(1 .- t))
    h,q = t[k],taper[k]
    Y = R./taper
    radius = radius_matrix(Y[k,:])
    ir = inv(radius)
    zr = Z[2:end-1,:]
    uncertainty = 0.
    slopes = Vec3[]
    motions = Vec3[]
    for side in (1:k-1,k+1:length(t))
        z = independent_velocities(t,zr,h,side,tol)
        r = independent_velocities(t,Y,h,side,tol/minimum(taper[side]))
        (isnothing(z) || isnothing(r)) && return 0.
        norm(z.prediction-zr[k,:]) <= 4tol || return 0.
        q*norm(r.prediction-Y[k,:]) <= 4tol || return 0.
        push!(slopes,Vec3(z.slope))
        push!(motions,Vec3(r.slope))
        uncertainty += z.error+q*r.error
    end
    D = ir*radius_matrix(motions[2]-motions[1])
    J = (D+D')/2
    det(J)>0 || return 0.
    # Use Frobenius norms for conservative bounds on operator norms.
    minimum_jump = q/(norm(inv(J))*norm(ir)) - norm(slopes[2]-slopes[1])
    minimum_jump > 2uncertainty || return 0.
    derivative = 2(1-2h)/q
    largest = maximum(norm(slopes[i])+norm(derivative*radius+q*radius_matrix(motions[i]))
                      for i in 1:2)
    # atan' is bounded below on the entire slope interval.
    return (minimum_jump-uncertainty)/height / (1+((largest+uncertainty)/height)^2)
end
