@testset "Sampled elliptical shells" begin
    function polar_shell(level,abc,jump,pose)
        X = [MC.Vec3(p) for p in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))]
        T = [(i,j,k) for i in 1:2 for j in 3:4 for k in 5:6]
        for _ in 1:level
            mid = Dict{Tuple{Int,Int},Int}()
            halfway(i,j) = get!(mid,minmax(i,j)) do
                push!(X,normalize(X[i]+X[j]))
                length(X)
            end
            S = NTuple{3,Int}[]
            for (i,j,k) in T
                a,b,c=halfway(i,j),halfway(j,k),halfway(k,i)
                append!(S,((i,a,c),(a,j,b),(c,b,k),(a,b,c)))
            end
            T=S
        end
        equator = iszero.(first.(X))
        A = [MC.Vec3(abc).*p*(1+jump*abs(p[1])) for p in X]
        if pose!=0
            pose==2 && (A=MC.Vec3.(map(p->Float32.(p),A)))
            A = [MC.Vec3(-2p[1]-p[2]+2p[3],2p[1]-2p[2]+p[3],p[1]+2p[2]+2p[3])/3 + MC.Vec3(4,-4,1) for p in A]
            T = [(j,i,k) for (i,j,k) in reverse(T)]
        end
        return A,T,equator
    end

    # The map u -> D*u*(1+a*abs(u[1])) preserves orientation on
    # each half of the sphere. The derivative jump is 2a*D*u
    # across u[1]=0. This vector is transverse to the tangent plane.
    for (n,abc) in ((2,(1.,.95,.8)),(3,(.75,.24,1.)),(3,(1.,.85,.3))),
            jump in (0.,.05), pose in 0:2
        X,T,eq=polar_shell(n,abc,jump,pose)
        a=MeshAnalysis(X,T)
        @test only(a.groups).ellipsoid == iszero(jump)
        for w in (.125,1.25)
            d=decide(a,w)
            target=BitVector(!iszero(jump) && eq[i] && eq[j] for (i,j) in d.edges)
            @test count(target)==(jump==0 ? 0 : 4*2^n)
            @test d.ray==target
            @test all(d.decision[i]===:undecided || (d.decision[i]===:crease)==target[i]
                      for i in eachindex(target))
        end
    end
    # The normals change fastest near the ends of the longest axis.
    X,T,_=polar_shell(4,(1.,.5,.12),0.,1)
    a=MeshAnalysis(X,T)
    @test only(a.groups).ellipsoid
    @test !any(decide(a,.125).ray)
    @test !any(decide(a,1.25).ray)
    @test !only(MeshAnalysis(X,T[1:end-1]).groups).ellipsoid
    # Here there is no supported local quadratic fit. The squared
    # transverse radius is exactly (1-z²)(1+a|z|) in the axial
    # coordinate z. Its slopes are -a and a at the equator.
    for slope in (-.03,.05)
        X,T,eq=polar_shell(2,(1.,1.,1.),0.,0)
        for i in eachindex(X)
            x,y,z=X[i]
            t=sqrt(1+slope*abs(x))
            X[i]=MC.Vec3(x,t*.9y,t*.65z)
        end
        a=MeshAnalysis(X,T)
        for w in (.125,1.25)
            d=decide(a,w)
            @test d.ray==BitVector(eq[i]&&eq[j] for (i,j) in d.edges)
        end
    end
    # A very coarse shell can turn by more than
    # sixty degrees. At the higher limit the folds at the
    # equator still have to survive.
    for jump in (0.,.05)
        X,T,eq=polar_shell(2,(1.,.5,.12),jump,0)
        @test !only(MeshAnalysis(X,T).groups).ellipsoid
        a=MeshAnalysis(X,T;settings=Settings(steepest_turn=2pi/3))
        for w in (.125,1.25)
            h=decide(a,w)
            @test h.ray==BitVector(!iszero(jump)&&eq[i]&&eq[j] for (i,j) in h.edges)
        end
    end
    # Distinct smooth shoulders converge to the folded model but
    # have no derivative jump. A 1e-7 transition is much narrower
    # than the gap between sample rows.
    for (level,width) in ((2,1e-7),(2,1e-4),(3,.05)), power in (1.,.5)
        X,T,eq=polar_shell(level,(1.,1.,1.),0.,0)
        for i in eachindex(X)
            x,y,z=X[i]
            s=(1+.05*(hypot(x,width)-width))^power
            X[i]=MC.Vec3(s*x,.9s*y,.65s*z)
        end
        a=MeshAnalysis(X,T)
        @test !any(only(a.groups).corners)
        for w in (.125,1.25)
            d=decide(a,w)
            @test !any(d.ray)
            @test !any(==(:crease),d.decision)
        end
    end
end

@testset "Closed ellipsoid coverage and exclusions" begin
    V=MC.Vec3
    function closedrings(size,φ,b,c; slip=false)
        X=V[V(1.,0.,0.)];F=NTuple{3,Int}[]
        for j in 1:length(φ)-2, i in 0:size-1
            t=slip && j==5 && i==2 ? φ[5]+.025*(φ[6]-φ[5]) : φ[1+j]
            q=2pi*(i+.5isodd(j))/size
            push!(X,V(cos(t),b*sin(t)*cos(q),c*sin(t)*sin(q)))
        end
        push!(X,V(-1.,0.,0.))
        ind(j,i)=2+(j-1)*size+mod(i,size)
        r=length(φ)-2
        for i in 0:size-1
            push!(F,(1,ind(1,i),ind(1,i+1)),(length(X),ind(r,i+1),ind(r,i)))
        end
        for j in 1:r-1,i in 0:size-1
            a,d,h,k=ind(j,i),ind(j,i+1),ind(j+1,i),ind(j+1,i+1)
            if iseven(j)
                push!(F,(a,h,d),(d,h,k))
            else
                push!(F,(a,h,k),(a,k,d))
            end
        end
        return X,F
    end
    function chosen(E; guess=:quadric,joint=false,sections=NaN)
        n=length(E.mesh.edges)
        return MC.sampled_ellipsoid(E,fill(guess,n),fill(joint,n),fill(sections,n))
    end
    X,F=closedrings(17,range(0,pi;length=11),.88,.56;slip=true)
    K=Evidence(X,F)
    @test chosen(K)
    @test !chosen(K;guess=:possible)
    @test !chosen(K;joint=true)
    @test !chosen(K;sections=0.)
    @test !chosen(Evidence(X,F[2:end]))
    @test !chosen(Evidence(X,F;settings=Settings(steepest_turn=.6)))
    # All measured ring positions lie on one ellipsoid but only two
    # heights are present. A second quadratic also fits, x^2 = 1/4.
    n=15
    U=[V(x,cospi(2i/n),sinpi(2i/n)) for x in (-.5,.5) for i in 1:n]
    T=NTuple{3,Int}[]
    for i in 1:n
        k=mod1(i+1,n)
        push!(T,(i,k,k+n),(i,k+n,i+n))
    end
    for i in 2:n-1
        push!(T,(1,i+1,i),(n+1,n+i,n+i+1))
    end
    R=Evidence(U,T;settings=Settings(steepest_turn=pi))
    @test maximum(abs,R.mesh.turns)<pi
    @test !chosen(R)
    @test !chosen(R;guess=:unresolved)
    b=.014
    v=[0.,.55b,1.65b,3.8b,.45,.77,1.04,1.34]
    Y,G=closedrings(14,vcat(v,pi/2,pi .- reverse(v)),b,.85b)
    for (P,H) in ((Y,G),(reverse([V(-2x+2y+z,-x-2y+2z,2x+y+2z)/3+V(3,-8,2) for (x,y,z) in Y]),
                         [(length(Y)+1-k,length(Y)+1-j,length(Y)+1-i) for (i,j,k) in reverse(G)]))
        e=Evidence(P,H)
        @test chosen(e;guess=:unresolved)
        @test !chosen(e;guess=:flat)
        @test !chosen(e;guess=:jump)
    end
    Y[45]+=V(0,.0001,0.)
    @test !chosen(Evidence(Y,G);guess=:unresolved)
end
