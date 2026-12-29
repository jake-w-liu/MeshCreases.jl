@testset "A changing section with persistent flat strips" begin
    # Sweep the straight chords between neighboring samples. The same
    # vertices admit a smooth Fourier curve, but every fourth sample
    # lies inside an exact flat strip for the full length of this body.
    levels=(0.,.084,.195,.314,.469,.558,.719,.837,1.)
    for h in (4,5,6,7,8), layout in (:mixed,:forward,:back,:independent), mirror in (false,true)
        n=4h
        rng=Xoshiro(382h+1)
        m=length(levels)
        id(i,j)=1+mod(i,n)+n*(j-1)
        D(k)=1-cospi(2k/n)
        function section(i,s)
            u=cispi(2i/n)
            b=.005*(s-.45)
            a=-(D(1)+b*D(h+1))/D(h-1)
            return u+a*conj(u)^(h-1)+b*u^(h+1)
        end
        X=Point[]
        F=NTuple{3,Int}[]
        for s in levels,i in 0:n-1
            v=section(i,s)
            push!(X,Point(real(v),imag(v),3.19s))
        end
        # The two adjacent chords vary affinely with height. Their
        # signed determinant is quadratic. Check all three Bernstein
        # controls so the true longitudinal folds persist between rows.
        for i in 0:n-1
            u,v=(section(i,s)-section(i-1,s) for s in (0.,1.))
            p,q=(section(i+1,s)-section(i,s) for s in (0.,1.))
            turns=(imag(conj(u)*p),imag(conj(u)*q+conj(v)*p)/2,imag(conj(v)*q))
            if i%4==0
                @test maximum(abs,turns)<1e-13
            else
                @test minimum(turns)>1e-6
            end
        end
        for j in 1:m-1,i in 0:n-1
            a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            forward=layout===:independent ? rand(rng,Bool) :
                    layout===:mixed ? iseven(i+j) : layout===:forward
            append!(F,forward ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        for j in (1,m)
            push!(X,Point(0,0,3.19levels[j]))
            for i in 0:n-1
                a,b=id(i,j),id(i+1,j)
                push!(F,j==1 ? (length(X),b,a) : (length(X),a,b))
            end
        end
        if mirror
            X=[Point(2+x[3],4-x[2],1-x[1]) for x in X]
            F=[(a,c,b) for (a,b,c) in reverse(F)]
        end
        A=MeshAnalysis(X,F)
        for wave in (.09,1.4)
            r=decide(A,wave)
            expected=falses(length(r.edges))
            for (e,(a,b)) in enumerate(r.edges)
                j,i=divrem(a-1,n)
                l,k=divrem(b-1,n)
                rim=j==l && j in (0,m-1)
                fold=max(j,l)<m && i==k && i%4!=0
                expected[e]=rim || fold
            end
            @test count(expected)==2n+3h*(m-1)
            @test r.ray==expected
            @test all(e->r.decision[e]==:undecided || (r.decision[e]==:crease)==expected[e],
                      eachindex(expected))
        end
    end
end

@testset "A straight sample on each of two chords" begin
    # Isolate the longitudinal edges of a polygonal sweep. The two
    # midpoints are subdivisions. Two parallel subdivisions alone
    # give no independent transverse support.
    function longitudinal(mode)
        z=[0.,.21,.39,.65,.8,1.]
        shape=mode===:parallel ? ((0,0),(1,0),(2,0),(2,2),(1,2),(0,2)) :
                                 ((0,0),(1,0),(2,0),(2,1),(2,2),(0,2))
        X=Point[]
        for t in z, (x,y) in shape
            # The reversed shape contracts to a point between rings.
            scale=mode===:reverse ? 1-2t : 1+.2t
            shift=mode===:curved ? t*(1-t) : t
            push!(X,Point(scale*x+shift,scale*y,t))
        end
        n=length(shape)
        ids=[collect(n*(j-1)+1:n*j) for j in eachindex(z)]
        edges=[(i,i+n) for i in 1:length(X)-n]
        mid=BitVector(mod1(i,n) in (2,4) for i in eachindex(edges))
        if mode===:parallel
            mid.=map(i->mod1(i,n) in (2,5),eachindex(edges))
        end
        index=repeat(1:n,length(z))
        labels=repeat(1:length(z);inner=n)
        E=(mesh=(points=X,edges=edges),flat=mid)
        rows=(rings=ids,z=z,labels=labels,axis=Point(0,0,1))
        flat=BitSet()
        corners=falses(length(edges))
        MC.flat_chord_tracks!(flat,corners,E,rows,index,1e-11)
        @test flat==BitSet(findall(mid))
        return corners,mid
    end
    turns,subdivisions=longitudinal(:linear)
    @test turns == .!subdivisions
    for mode in (:parallel,:curved,:reverse)
        @test !any(first(longitudinal(mode)))
    end
end

@testset "Two registrations of the same cross section" begin
    # The second ring includes shear, nonuniform scaling and translation.
    # Reversing the sweep exchanges the roles of the two noisy rings.
    function changed(shape,delta,back,rotate)
        tol=1e-6
        P=Point[Point(x,y,0) for (x,y) in shape]
        Q=[Point(.8x+.44y+1,.2x+1.7y-2,2) for (x,y,_) in P]
        Q[2]+=Point(0,delta,0)
        for k in eachindex(P)
            P[k]+=Point(sin(k),cos(k),0)*(.8tol)
            Q[k]+=Point(cos(k),-sin(k),0)*(.8tol)
        end
        R=rotate ? (@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3 : I
        n=length(P)
        rings=[1:n,n+1:2n]
        back && reverse!(rings)
        E=(mesh=(points=[R*x for x in vcat(P,Q)],),)
        rows=(;rings,axis=R*Point(0,0,back ? -1 : 1))
        return MC.changes_section(E,rows,tol)
    end
    shape=[(1.,0.),(.4,1.),(-.6,.8),(-1.,-.2),(-.5,-.9),(.7,-.7)]
    line=[(Float64(i),1e-8*i^2) for i in 1:7]
    for back in (false,true),rotate in (false,true)
        @test !changed(shape,0.,back,rotate)
        @test changed(shape,.007,back,rotate)
        @test !changed(line,.007,back,rotate)
    end
end
