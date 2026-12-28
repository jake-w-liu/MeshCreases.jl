@testset "Whole rows with unequal spacings and crossing folds" begin
    x=[-1.,-.89,-.74,-.54,-.37,-.31,-.18,.09,.16,.3,.67,.84,1.]
    y=[-.87,-.59,-.17,0.,.22,.6,.91]
    m,n=length(x),length(y)
    k=8
    R=(@SMatrix [2. -2. 1.;1. 2. 2.;-2. -1. 2.])/3
    for shape in (:quartic,:fold,:slope,:cross,:small,:wave,:rounded,:varying)
        F=NTuple{3,Int}[]
        X=SVector{3,Float64}[]
        # In-plane coordinates have a nonsingular linear map. A
        # nonzero jump of either partial derivative changes the
        # tangent plane. The smooth profiles have continuous partials.
        along=shape in (:fold,:slope,:cross,:small)
        across=shape in (:cross,:small)
        for (j,v) in enumerate(y), (i,u) in enumerate(x)
            d=u-x[k]
            z=.117u^2-.061v^2+.028u*v+.018u^3+.043u^4
            if along
                z+=(shape==:slope ? .024*(1-.52v) : -.021)*abs(d)
                shape==:slope && (z+=.013u*v^2)
            elseif shape==:wave
                z+=.022cos(3.71u+.5)
            elseif shape in (:rounded,:varying)
                z+=.024hypot(d,.057)*(shape==:rounded ? 1. : 1-.52v)
            end
            across && (z+=abs(v)*(shape==:small ? 1e-5 : .019))
            push!(X,SVector(u+.29v,v,z))
            (i==1 || j==1) && continue
            t=length(X)-m-1
            a,b,c=t+1,t+m,t+m+1
            append!(F,isodd(i+j) ? ((t,a,b),(a,c,b)) : ((t,a,c),(t,c,b)))
        end
        for (P,T) in ((X,F),([R*p .+ SVector(8192.,-12.,1.) for p in X],reverse(F)),
                      ([Float64.(Float32.(R*p)) for p in X],[(c,b,a) for (a,b,c) in F]))
            a=MeshAnalysis(P,T)
            E=only(a.groups).profile.base
            @test !isnothing(MC.height_lattice(E;graded=true))
            for w in (.12,3.)
                s=decide(a,w)
                folds=BitVector((along && mod1(i,m)==mod1(j,m)==k) ||
                                (across && cld(i,m)==cld(j,m)==4) for (i,j) in s.edges)
                @test count(folds)==along*(n-1)+across*(m-1)
                target=folds .| (s.kind .=== :boundary)
                @test s.ray==target
                @test !any(s.decision[.!target] .=== :crease)
                @test !any(s.decision[target] .=== :seam)
            end
        end
        # Removing an interior cell invalidates the full-grid fit.
        cut=2*(2*(m-1)+4)
        hole=deleteat!(copy(F),cut-1:cut)
        g=only(MeshAnalysis(X,hole).groups)
        @test isnothing(MC.height_lattice(g.profile.base;graded=true))
    end
end

@testset "Folds that end at a junction" begin
    # max(u,0)*max(v,0) has an L-shaped crease. Replacing
    # max(u,0) with abs(u) extends one arm through the junction.
    for (m,n) in ((7,11),(13,15)), side in (-1,1), through in (false,true)
        grid(k)=[x*(.57+.43x^2) for x in range(-1.,1.,length=k)]
        x,y=grid(m),grid(n)
        X=SVector{3,Float64}[]
        F=NTuple{3,Int}[]
        for (j,v) in enumerate(y), (i,u) in enumerate(x)
            h=through ? abs(u) : max(0.,side*u)
            z=.088u^2-.025v^2+.022u*v+.027h*max(0.,side*v)
            push!(X,SVector(u+.17v,v,z))
            (i==1 || j==1) && continue
            k=length(X)-m-1
            append!(F,((k,k+1,k+m),(k+m,k+1,k+m+1)))
        end
        function crease(i,j)
            a,b=mod1(i,m),mod1(j,m)
            c,d=cld(i,m),cld(j,m)
            return (x[a]==x[b]==0 && max(side*y[c],side*y[d])>0) ||
                   (y[c]==y[d]==0 && (through || max(side*x[a],side*x[b])>0))
        end
        for (P,T) in ((X,F),([SVector(p[3]-512.,p[2],p[1]) for p in X],reverse.(reverse(F))),
                      ([Float64.(Float32.(p)) for p in X],F))
            a=MeshAnalysis(P,T)
            for w in (.09,2.)
                s=decide(a,w)
                active=BitVector(crease(i,j) for (i,j) in s.edges)
                @test count(active)==(n-1)÷2+(through ? m-1 : (m-1)÷2)
                target=active .| (s.kind .=== :boundary)
                @test s.ray==target
                @test all(j->s.decision[j]===:undecided ||
                           (s.decision[j]===:crease)==target[j],eachindex(target))
            end
        end
    end
end

@testset "Whole-row support and the limits of a junction" begin
    x=[-1.,-.7,-.25,.08,.27,.65,1.]
    y=range(-1.,1.,length=13)
    X=[(u+1)*3+1 for u in x, v in y]
    Y=[(v+1)*6+1 for u in x, v in y]
    sheet(f)=[.02u^2+.01u*v+.05v^2+f(v)*abs(u-x[4]) for u in x, v in y]
    args=(X,Y,1e-6,3e-7,20.)
    @test MC.graded_hinge(sheet(v->.03),args...)==4
    @test MC.graded_hinge(sheet(v->0.),args...)==0
    Z=sheet(v->.03max(0.,v))
    @test isnothing(MC.graded_hinge(Z,args...))
    @test MC.ending_folds(Z,args...)==(4,7,(false,true),(true,true))
    @test isnothing(MC.ending_folds(sheet(v->.03v),args...))
    @test isnothing(MC.ending_folds(sheet(v->.03max(v,0.)^2),args...))
    Z[4,8]+=.001
    @test isnothing(MC.ending_folds(Z,args...))
end

@testset "Averaging rounded rows must preserve a shallow fold" begin
    # Five radii on a symmetric grid allow a quartic and a smooth
    # bump to interpolate a rounded mean almost exactly. The true
    # tangent jump is 2d in the x partial, uniformly in y.
    U=random_rotation(Xoshiro(7303))
    for d in (0.,.005,.014,-.014,.033), n in (5,8), T in (Float32,Float64)
        h(u,v)=d*abs(u)+.12u*v+.07v^2
        body=sheet(h,[-1.,0.,1.],(4,4),n)
        X=[Point(T.(p)) for p in body.points]
        for (P,w) in ((X,.12),([1.237*(U*p)+Point(5e3,-1e4,7e3) for p in X],1.237*.12))
            s=analyze_edges(P,body.triangles,w)
            target=BitVector(s.kind[e]===:boundary ||
                             (!iszero(d) && X[i][1]==X[j][1]==0)
                             for (e,(i,j)) in enumerate(s.edges))
            @test count(target)==16+2n+(!iszero(d))*n
            @test s.ray==target
            @test all(i->s.decision[i]===:undecided ||
                       (s.decision[i]===:crease)==target[i],eachindex(target))
        end
    end
end
