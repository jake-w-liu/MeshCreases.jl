# Each vertex follows a quadratic Bezier curve on one interval.
# Positive oriented angles and one winding imply a simple star-shaped
# polygon. The centroid is just a witness. Hold it fixed when the
# vertices move by tol. Then |det(a,b)| can change by at most
# tol*(|a|+|b|)+tol^2. Elevate this quadratic bound to degree four.
function loft_star(P,axis,tol)
    wedge(a,b)=dot(axis,cross(a,b))
    a,b,c=last(P)
    sign0=copysign(1.,wedge(a,first(P)[1]))
    winding=0.0
    for (u,v,w) in P
        A=SVector(wedge(a,u),(wedge(a,v)+wedge(b,u))/2,
                  (wedge(a,w)+4wedge(b,v)+wedge(c,u))/6,
                  (wedge(b,w)+wedge(c,v))/2,wedge(c,w))
        x,y,z=norm(a)+norm(u),norm(b)+norm(v),norm(c)+norm(w)
        bound=SVector(x,(x+y)/2,(x+4y+z)/6,(y+z)/2,z)
        positive_loft_area(sign0*A-tol*bound .- tol^2) || return false
        winding+=atan(sign0*A[1],dot(a,u))
        a,b,c=u,v,w
    end
    # The winding is an integer multiple of 2pi and cannot change
    # during the motion or any allowed perturbation.
    return pi<winding<3pi
end

# Use the closest endpoint-to-segment vector at mid-interval as a
# candidate separating axis. Test the three synchronized Bernstein
# coefficients of all four endpoint differences along it. If this
# direction is too restrictive, bisect both segments at the same time.
function loft_disjoint(a,b,c,d,gap,budget,depth=30)
    budget[]-=1
    budget[]>=0 || return false
    mid(q)=(q[1]+2q[2]+q[3])/4
    function offset(p,q,x)
        e=q-p
        m=dot(e,e)
        return m>0 ? (p-x)+clamp(dot(x-p,e)/m,0.,1.)*e : p-x
    end
    u,v,w,z=mid(a),mid(b),mid(c),mid(d)
    best=argmin(x->dot(x,x),(offset(u,v,w),offset(u,v,z),-offset(w,z,u),-offset(w,z,v)))
    distance=norm(best)
    distance>gap || return false
    g=best/distance
    apart(x,y,p,q)=min(dot(g,x),dot(g,y))-max(dot(g,p),dot(g,q))>gap
    apart(u,v,w,z) || return false
    all(j->apart(a[j],b[j],c[j],d[j]),1:3) && return true
    depth>0 || return false
    left(q,m)=(q[1],(q[1]+q[2])/2,m)
    right(q,m)=(m,(q[2]+q[3])/2,q[3])
    return loft_disjoint(left(a,u),left(b,v),left(c,w),left(d,z),gap,budget,depth-1) &&
           loft_disjoint(right(a,u),right(b,v),right(c,w),right(d,z),gap,budget,depth-1)
end

# A concave ring need not admit the centroid as a witness. Search
# overlapping swept boxes of its edges, with bounded work even if
# every box overlaps. An unresolved separation withholds this model.
function loft_simple_pairs(P,tol)
    n=length(P)
    # Group contiguous arcs, so neighboring samples on a long straight
    # side stay together whatever the coordinate frame or axis ties.
    base=nextpow(2,n)
    boxes=Vector{PanelBox}(undef,2base-1)
    for i in 1:n
        a,b,c=P[i]
        u,v,w=P[mod1(i+1,n)]
        boxes[base+i-1]=PanelBox(min.(a,b,c,u,v,w) .- tol,max.(a,b,c,u,v,w) .+ tol)
    end
    emptybox=PanelBox(Vec3(Inf,Inf,Inf),Vec3(-Inf,-Inf,-Inf))
    for i in base+n:2base-1
        boxes[i]=emptybox
    end
    for i in base-1:-1:1
        boxes[i]=enclose(boxes[2i],boxes[2i+1])
    end
    stack=Int[]
    budget=Ref(4096+128n)
    for i in 1:n-2
        push!(stack,1)
        while !isempty(stack)
            budget[]-=1
            budget[]>=0 || return false
            node=pop!(stack)
            overlaps(boxes[base+i-1],boxes[node]) || continue
            if node<base
                push!(stack,2node,2node+1)
                continue
            end
            j=node-base+1
            j>i+1 && !(i==1 && j==n) || continue
            loft_disjoint(P[i],P[i+1],P[j],P[mod1(j+1,n)],2tol,budget) || return false
        end
    end
    # For n>=4 an overlap of adjacent edges also puts an outer
    # endpoint on a nonadjacent side, which the same search excludes.
    return true
end

# A rotating frame preserves all in-plane distances at each station.
# Project the fitted polynomial first. Subtracting a common trajectory
# keeps a large translation out of the swept boxes and orientation tests.
function simple_loft(s,C,k,axis,tol)
    n=size(C,2)÷3
    n>=4 && size(C,2)==3n && length(s)>=2 && tol>=0 || return false
    (k==0 || 1<k<length(s)) && size(C,1)>=(k>0 ? 4 : 3) || return false
    a=normalize(axis)
    all(isfinite,a) || return false
    # Normalize before differencing. Reserve a roundoff margin for
    # projection, subdivision and the orientation polynomials.
    scale=maximum(abs,C)
    isfinite(scale) && scale>0 || return false
    pad=tol/scale+128eps()
    isfinite(pad) || return false
    P=Vector{NTuple{3,Vec3}}(undef,n)
    for l in 1:length(s)-1
        lo,hi=s[l],s[l+1]
        0<=lo<hi<=1 || return false
        for i in 1:n
            function coeff(j)
                v=Vec3(ntuple(h->C[j,3i-3+h]/scale-C[j,h]/scale,3))
                return v-dot(v,a)*a
            end
            x,y,z=coeff(1),coeff(2),coeff(3)
            if k>0 && l>=k
                jump=coeff(4)
                x-=s[k]*jump
                y+=jump
            end
            u=x+lo*(y+lo*z)
            w=x+hi*(y+hi*z)
            P[i]=(u,(u+w-(hi-lo)^2*z)/2,w)
        end
        center=ntuple(j->sum(p->p[j],P)/n,3)
        for i in eachindex(P)
            P[i]=ntuple(j->P[i][j]-center[j],3)
        end
        loft_star(P,a,pad) || loft_simple_pairs(P,pad) || return false
    end
    return true
end
