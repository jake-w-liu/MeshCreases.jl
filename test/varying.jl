@testset "Regular sections with changing shape" begin
    # In the transverse plane w(u)=u+g*conj(u)^3 is one-to-one for
    # 3|g|<1. At equality the derivative vanishes at the real poles.
    n=24
    function certificate(g; spin=0., order=3, passes=8, skew=1., rotate=false,
                         start=0, backward=false, perturb=0., tol=1e-7)
        ring(j)=circshift(collect((j-1)*n+1:j*n),start)
        rows=[ring(j) for j in eachindex(g)]
        axis=Point(0,0,1)
        basis=rotate ? x->Point(x[3],x[1],x[2]) : identity
        X=Point[]
        for (j,c) in enumerate(g), i in 1:n
            u=cispi(2i/n)
            z=(u+c*conj(u)^order)*cis(j*spin)
            p=Point(real(z)+.51j,skew*imag(z),j)
            push!(X,basis(p))
        end
        X[2]+=basis(Point(perturb,0,0))
        if backward
            rows=reverse(reverse.(rows))
            axis=-axis
        end
        E=(;mesh=(;points=X),settings=Settings(;passes))
        MC.varying_sections(E,(;rings=rows,axis=basis(axis)),tol)
    end
    g=[-.08,.01,.10,.18]
    for rotate in (false,true), backward in (false,true), start in (0,7)
        @test certificate(g;spin=.15,rotate,backward,start)
        @test !certificate(g;spin=pi,rotate,backward,start) # collapses between rows
        @test !certificate([.12,1/3,.1];rotate,backward,start)
    end
    @test certificate(g;passes=3)
    @test !certificate(g;passes=2)
    @test certificate(g;perturb=1e-8)
    @test !certificate(g;perturb=1e-4)
    @test !certificate(g;skew=1e-6)
    @test !certificate(g;skew=-1.)
    @test !certificate(g;order=9)
    @test !certificate(g/4;order=9)
    @test certificate(g/4;order=9,passes=9)
    @test certificate(g/4;order=4,skew=.11)
    @test !certificate(g;order=9,passes=9) # fails regularity
    @test !certificate([0.,.4,0.])
end

@testset "Hinged and smooth motion with identical low moments" begin
    # The two cross sections have equal centroids, covariance and polygon
    # area at each station. Only one changes velocity there. At the hinge
    # the normal velocity jump has the same sign at both ends of each chord.
    n=16
    z=[0.,.041,.115,.186,.291,.377,.453,.551,.686,.750,.835,.928,1.]
    k=9
    center(s)=Point(.09s^2-.12s,.08s-.07s^2,3.61s)
    idx(i,j)=mod(i,n)+1+n*(j-1)
    row(i)=div(i-1,n)+1
    R=(@SMatrix [2. -1. 2.; 2. 2. -1.; -1. 2. 2.])/3
    for hinge in (false,true), flip in (false,true), spin in (0.,.91)
        points=Point[]
        faces=NTuple{3,Int}[]
        for s in z,i in 0:n-1
            u=cispi((2i+.125)/n)
            d=s-z[k]
            w=u+.061*(hinge ? abs(d) : d)*conj(u)^3
            v=complex(.81real(w)+.08imag(w),-.04real(w)+.63imag(w))*cis(s*spin)
            push!(points,center(s)+Point(real(v),imag(v),0))
        end
        for j in 1:length(z)-1,i in 0:n-1
            a,b,c,d=idx(i,j),idx(i+1,j),idx(i+1,j+1),idx(i,j+1)
            append!(faces,xor(flip,iseven(i+j)) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        for j in (1,length(z))
            push!(points,center(z[j]))
            for i in 0:n-1
                a,b=idx(i,j),idx(i+1,j)
                push!(faces,j==1 ? (length(points),b,a) : (length(points),a,b))
            end
        end
        if flip
            points=[R*p+Point(.3,-.2,.4) for p in points]
            faces=reverse([(b,a,c) for (a,b,c) in faces])
        end
        a=MeshAnalysis(points,faces)
        varying=only(a.groups).varying
        @test any(varying)
        saved=copy(varying)
        for wave in (.13,2.1)
            s=decide(a,wave)
            onring(j)=[row(x)==row(y)==j for (x,y) in s.edges]
            expected=onring(1) .| onring(length(z)) .| (hinge .& onring(k))
            @test count(expected)==(2+hinge)*n
            @test s.ray==expected
            @test all(i->s.decision[i] in (:undecided,expected[i] ? :crease : :seam),eachindex(expected))
            # The smooth member can have correctly marked seams at k.
            # The hinge is a ray hypothesis only. No existing physical
            # decision may change on either member.
            if hinge
                @test all(==(:undecided),s.decision[onring(k)])
            else
                @test !any(==(:crease),s.decision[onring(k)])
            end
            fill!(varying,false)
            baseline=decide(a,wave)
            varying.=saved
            @test baseline.decision==s.decision
            @test all(baseline.ray[expected])
        end
    end
end
