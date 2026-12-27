@testset "A changing section with persistent flat strips" begin
    # Sweep the straight chords between neighboring samples. The same
    # vertices admit a smooth Fourier curve, but every fourth sample
    # lies inside an exact flat strip for the full length of this body.
    levels=(0.,.084,.195,.314,.469,.558,.719,.837,1.)
    for h in (5,6)
        n=4h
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
            append!(F,iseven(i+j) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        for j in (1,m)
            push!(X,Point(0,0,3.19levels[j]))
            for i in 0:n-1
                a,b=id(i,j),id(i+1,j)
                push!(F,j==1 ? (length(X),b,a) : (length(X),a,b))
            end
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
