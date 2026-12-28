# A noisy, thin triangle in a polar fan can turn sharply even on a
# flat disk. Test a competing model with independent position errors
# of comparable size in and out of the plane. Only unresolved guesses
# between rings compete with it. Keep the rim and every ring intact.
function measured_disks!(varying,E,fit)
    m=E.mesh
    X=m.points
    length(X)>18 && all(t->t[2]>0,m.neighbors) || return
    adj=[Int[] for _ in X]
    for (i,j) in m.edges
        push!(adj[i],j)
        push!(adj[j],i)
    end
    hubs=findall(t->length(t)>=9,adj)
    length(hubs)==2 || return
    u,v=hubs
    level=fill(-1,length(X))
    level[u]=0
    q=[u]
    for i in q
        for j in adj[i]
            level[j]<0 || continue
            level[j]=level[i]+1
            push!(q,j)
        end
    end
    length(q)==length(X) && level[v]>=4 || return
    # The reverse distance must give exactly the same partition.
    L=level[v]
    rows=[Int[] for _ in 1:L-1]
    for i in eachindex(X)
        i in hubs && continue
        k=level[i]
        0<k<L && any(j->level[j]==k+1,adj[i]) &&
            count(j->level[j]==k,adj[i])==2 || return
        push!(rows[k],i)
    end
    all(r->length(r)>=9,rows) || return
    centers=[sum(i->X[i],r)/length(r) for r in rows]
    d=last(centers)-first(centers)
    norm(d)>E.resolution || return
    axis=normalize(d)
    left=measured_disk(E,u,rows,level,axis)
    right=measured_disk(E,v,reverse(rows),L .- level,-axis)
    # Weak angular relief repeated at both ends can be detectable in
    # combination. The two phases are allowed to differ. Use the 99th
    # percentiles of chi-square with four and two degrees of freedom
    # as veto scales only: scatter is estimated, and modes can overlap.
    if !isnothing(left) && !isnothing(right)
        all(t->sum(t)<13.277,zip(left.score,right.score)) || return
    end
    a=!isnothing(left) && maximum(left.score)<9.2104 ? left.rim : 0
    b=!isnothing(right) && maximum(right.score)<9.2104 ? right.rim : 0
    max(a,b)>0 || return
    for (e,(i,j)) in enumerate(m.edges)
        lo,hi=minmax(level[i],level[j])
        if lo<hi && (hi<=a || lo>=L-b) && fit[e]===:unresolved
            varying[e]=true
        end
    end
end

function measured_disk(E,hub,rows,level,axis)
    m=E.mesh
    X=m.points
    # Identify the rim by a switch from outward to axial travel.
    o=sum(i->X[i],first(rows))/length(first(rows))
    rim=0
    r=z=0.
    for (k,row) in enumerate(rows)
        a=sum(i->norm(cross(axis,X[i]-o)),row)/length(row)
        b=sum(i->dot(axis,X[i]-o),row)/length(row)
        if b-z>2abs(a-r)
            rim=k-1
            break
        end
        a-r>2abs(b-z) || return
        r,z=a,b
    end
    rim>=2 && length(rows[rim])<=256 || return
    ids=findall(<=(rim),level)
    n=length(ids)
    c=sum(i->X[i],ids)/n
    C=sum(i->(X[i]-c)*(X[i]-c)',ids)
    s,V=eigen(Symmetric(Matrix(C)))
    4s[2]>s[3]>0 && 4s[1]<s[2] || return
    normal=Vec3(V[:,1])
    abs(dot(normal,axis))>0.99 || return
    dot(normal,axis)<0 && (normal=-normal)
    h=[dot(normal,x-c) for x in X]
    sigma=sqrt(sum(i->h[i]^2,ids)/n)
    sigma>4max(E.resolution,sqrt(eps())*E.size) || return
    all(i->level[i]<=rim ? abs(h[i])<3sigma : h[i]>4sigma,eachindex(X)) || return
    # Cross-check the scale against radial scatter on distinct rings.
    radius(i)=norm(cross(normal,X[i]-c))
    radius(hub)<4sigma || return
    scatter=0.
    r=0.
    for k in 1:rim
        row=rows[k]
        a=sum(radius,row)/length(row)
        a-r>8sigma && abs(sum(i->h[i],row))<3sigma*sqrt(length(row)) || return
        scatter+=sum(i->(radius(i)-a)^2,row)
        r=a
    end
    0.5sigma^2<scatter/(n-1)<2sigma^2 || return
    # Reject flips, repeated covers and coherent height changes.
    pos=neg=0
    for t in m.facets
        all(i->level[i]<=rim,t) || continue
        area=dot(normal,area_vector(X,t))
        abs(area)>eps()*E.size^2 || return
        area>0 ? (pos+=1) : (neg+=1)
    end
    min(pos,neg)==0 && max(pos,neg)==2(n-1)-length(rows[rim]) || return
    circumference=NTuple{2,Int}[]
    around=across=0.
    for (i,j) in m.edges
        max(level[i],level[j])<=rim || continue
        if level[i]==level[j]
            level[i]==rim && push!(circumference,(i,j))
            around+=h[i]*h[j]
        else
            across+=h[i]*h[j]
        end
    end
    ring=SurfaceModels.simplecycle(circumference)
    length(ring)==length(rows[rim]) || return
    sweep=0.
    for (i,j) in zip(ring,circshift(ring,1))
        a,b=cross(normal,X[i]-c),cross(normal,X[j]-c)
        step=atan(dot(normal,cross(a,b)),dot(a,b))
        (iszero(sweep) || step*sweep>0) || return
        sweep+=step
    end
    abs(abs(sweep)-2pi)<sqrt(eps()) || return
    abs(around)<3sigma^2*sqrt(n-1) && abs(across)<3sigma^2*sqrt(pos+neg) || return
    # A fold along a spoke can change height in proportion to radius.
    # Measure that alternative at every resolved angular frequency.
    # The constant and first harmonic were fitted by the plane. Skip
    # the pole, which has no azimuth, and decline ill-conditioned fits.
    u=normalize(cross(normal,X[first(ring)]-c))
    v=cross(normal,u)
    samples=filter(!=(hub),ids)
    z=[complex(dot(X[i]-c,u),dot(X[i]-c,v)) for i in samples]
    all(t->abs(t)>sigma,z) || return
    phase=z./abs.(z)
    score=Float64[]
    for _ in 2:length(ring)÷2
        z .*= phase
        xx=xy=yy=rx=ry=0.
        for (j,i) in enumerate(samples)
            a,b=reim(z[j])
            xx+=a*a
            xy+=a*b
            yy+=b*b
            rx+=h[i]*a
            ry+=h[i]*b
        end
        det=xx*yy-xy*xy
        det>sqrt(eps())*(xx+yy)^2 || return
        push!(score,(yy*rx^2-2xy*rx*ry+xx*ry^2)/(det*sigma^2))
    end
    return (;rim,score)
end
