# A straight line in the design plane need not look straight in
# the principal plane of the mesh. On the graph it lies in a plane
# containing the height direction. Estimate that direction from all
# paths with measurable curvature. In a pencil of parallel planes
# use the admissible direction closest to the mesh normal.
function height_axis(X,charts,ids)
    Z = zeros(3,3)
    for i in ids
        line = charts[i].line
        center = sum(k -> X[k],line)/length(line)
        V = [X[k][d]-center[d] for k in line,d in 1:3]
        fit = svd(V)
        fit.S[2]<sqrt(TIE)*fit.S[1] && continue
        fit.S[3]<TIE*sqrt(length(line)) || return nothing
        w = fit.Vt[3,:]
        Z .+= w*w'
    end
    e = eigen(Symmetric(Z))
    a,b,c = e.values
    c>0 && a<TIE*c || return nothing
    if b<TIE*c
        v = e.vectors[:,3]
        q = SVector(0.,0.,1.)-v[3]*SVector{3,Float64}(v)
        norm(q)>TIE || return nothing
        axis = normalize(q)
    else
        v = e.vectors[:,1]
        axis = sign(v[3])*SVector{3,Float64}(v)
    end
    return axis[3]>cos(.05) ? axis : nothing
end

# Fit the off-row vertices only. A centered quartic shoulder of
# half-width w and slope change J raises the held-out row by 3Jw/16.
# The width must fit between the row and the first sample on either
# side. At a crossing the lifts add. A varying lift on one path may
# explain other rows, but cannot by itself remove a ray.
function held_out_rows(X,charts,ids)
    axis = height_axis(X,charts,ids)
    isnothing(axis) && return nothing
    q = axis+SVector(0.,0.,1.)
    # Reflection taking the chosen axis to the third coordinate.
    Y = [p-q*(dot(q,p)/q[3]) for p in X]
    x,y,z = ntuple(j -> [v[j] for v in Y],3)
    B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
    m,n = length(ids),length(X)
    D = Matrix{Float64}(undef,n,m)
    count = zeros(Int,n)
    for (i,j) in pairs(ids)
        (;line,data) = charts[j]
        center = sum(k -> Y[k],line)/length(line)
        V = [Y[k][d]-center[d] for k in line,d in 1:2]
        across = svd(V).Vt[2,:]
        d = view(D,:,i)
        d .= across[1].*(x.-center[1]) .+ across[2].*(y.-center[2])
        maximum(abs,view(d,line))<TIE || return nothing
        dot(d,data.x)<0 && (d .*= -1)
        all(k -> !data.outside[k] || sign(d[k])==sign(data.x[k]),eachindex(d)) || return nothing
        d[line] .= 0.
        count[line] .+= 1
    end
    train = iszero.(count)
    A = hcat(B,abs.(D)/2)
    fit = regression(A[train,:],z[train],4)
    !isnothing(fit) && fit.resid<TIE || return nothing
    # In the fixed projected chart, a per-vertex height change TIE
    # has Euclidean norm at most radius on the training points.
    # Propagate it through the scaled QR fit to each held-out height
    # and to the slope used to bound the width.
    weights = fit.R'\Diagonal(inv.(fit.d))
    radius = sqrt(sum(train))*TIE
    err = z-A*fit.coef
    lo,hi = zeros(n),zeros(n)
    rounded = Int[]
    for (i,j) in pairs(ids)
        (;line,data) = charts[j]
        jump = fit.coef[size(B,2)+i]
        TIE<abs(jump)<.5 || return nothing
        bound = 3abs(jump)*minimum(abs,view(D,data.outside,i))/16
        inner = filter(k -> count[k]==1,line)
        length(inner)>=5 || return nothing
        a,b = extrema(view(data.s,inner))
        a<0<b || return nothing
        lift = sign(jump).*err[inner]
        bottom,top = extrema(lift)
        bottom> -TIE && top<bound-TIE || return nothing
        top<TIE && continue
        h = sum(lift)/length(inner)
        if bottom>TIE && max(h-bottom,top-h)<TIE
            k = size(B,2)+i
            allowance = TIE+radius*maximum(t -> norm(weights*view(A,t,:)),inner)
            lower = abs(jump)-radius*norm(view(weights,:,k))
            bottom>allowance && top+allowance<3lower*minimum(abs,view(D,data.outside,i))/16 || return nothing
            push!(rounded,j)
            lo[line] .+= sign(jump)*h
            hi[line] .+= sign(jump)*h
        elseif top-bottom>2TIE
            for (t,k) in pairs(line)
                if count[k]==1
                    lo[k] += err[k]
                    hi[k] += err[k]
                else
                    1<t<length(line) || return nothing
                    u,v = line[t-1],line[t+1]
                    count[u]==count[v]==1 || return nothing
                    lo[k] += min(err[u],err[v])
                    hi[k] += max(err[u],err[v])
                end
            end
        else
            return nothing
        end
    end
    all(k -> lo[k]-TIE<=err[k]<=hi[k]+TIE,eachindex(z)) || return nothing
    return rounded
end

# Screen the change of slope and the displacement of the center
# together. A wide shoulder can excite an adjacent path. If the
# full model fails, admit only a unique one-row reduction.
function joint_shoulders(X,charts,B,z)
    n,m = length(z),length(charts)
    (m>=2 && n*max(16,m)<=1<<16) || return Int[]
    H = zeros(n,2m)
    for (i,c) in pairs(charts)
        H[:,2i-1] .= abs.(c.data.x).*(c.data.h/2)
        H[c.line,2i-1] .= 0.
        H[c.line,2i] .= 1.
    end
    fit = twist_fit(B,H,z,sqrt(2log(2n*m)))
    isnothing(fit) && return Int[]
    ids = first(fit)
    k = length(ids)
    k>=2 || return Int[]
    found = held_out_rows(X,charts,ids)
    !isnothing(found) && return found
    (k>=3 && n*max(16,m)*k^3<=1<<20) || return Int[]
    for i in ids
        trial = held_out_rows(X,charts,filter(!=(i),ids))
        isnothing(trial) && continue
        isnothing(found) || return Int[]
        found = trial
    end
    return isnothing(found) ? Int[] : found
end

# The residual is a norm over all vertices used for fitting. Check
# the original positions before centering removes their common offset.
# Scale the roundoff estimate into the working frame before taking
# its norm so a change of units cannot overflow the position norm.
function binary64_radius(points,power)
    step = maximum(points) do p
        hypot(ldexp(p[1],power-53),ldexp(p[2],power-53),ldexp(p[3],power-53))
    end
    # Each subnormal coordinate contributes at most half a grid step.
    floor = ldexp(eps(0.),power-1)
    return hypot(step,sqrt(3.)*floor)
end

# Refine ray choices only after all competitors for the physical
# labels have been evaluated. A complete sharp track or a curved
# trace takes precedence over this additional fit.
function add_shoulders!(rounded,X,charts,topology,line,twists,curves,original,radius)
    n,m = length(X),length(charts)
    (m>=2 && n*max(16,m)<=1<<16) || return
    sqrt(n)*binary64_radius(original...) < TIE*radius || return
    x,y,z = ntuple(j -> [v[j] for v in X],3)
    B = hcat([x.^i .* y.^(j-i) for j in 0:4 for i in 0:j]...)
    for i in joint_shoulders(X,charts,B,z)
        path = BitSet()
        mark_path!(path,topology,charts[i].line)
        isdisjoint(path,line) || continue
        all(t -> isdisjoint(t,path),twists) || continue
        all(t -> isdisjoint(t,path),curves) || continue
        all(t -> isdisjoint(t,path),rounded) || continue
        push!(rounded,path)
    end
end
