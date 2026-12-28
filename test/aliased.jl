# At 16 samples the two velocities agree because u^11=u^-5 on the grid.
# On the smooth wall the velocity jump is tangential. On the other wall
# det(T,J)=-.0232sin(8θ)(cos(2θ)+.2cos(3θ)), nonzero on every open arc
# except for isolated zeros. Both sections have speed at least
# 1-.2-.058*6.2, so the fold cannot be dismissed as a singular surface.
@testset "Tangential samples can hide an entire ring of folds" begin
    levels=(-1.,-.88,-.713,-.54,-.348,-.197,0.,.171,.358,.542,.687,.86,1.)
    function strip(n,fold,drift=0.;stations=levels,bend=0.)
        X=Point[]
        for z in stations,i in 0:n-1
            u=cispi(2i/n)
            j=im*(u^6+conj(u)^4+.2*(conj(u)^5+u))/2
            v=im*(u+.2u^6)*real(u^5)
            if n==16
                @assert abs(v-j)<5e-15
                v=j
            end
            q=(1+drift*z)*(u+u^6/30)+.058abs(z)*(fold ? j : v)
            q+=bend*(abs(z)-z^2)*(u+.2u^6)
            push!(X,Point(real(q),imag(q),z))
        end
        F=NTuple{3,Int}[]
        k(i,l)=1+mod(i,n)+n*(l-1)
        for l in 1:length(stations)-1,i in 0:n-1
            a,b=k(i,l),k(i+1,l)
            append!(F,iseven(i+l) ? ((a,b,b+n),(a,b+n,a+n)) : ((a,b,a+n),(b,b+n,a+n)))
        end
        for l in (1,length(stations))
            push!(X,Point(0,0,stations[l]))
            for i in 0:n-1
                a,b=k(i,l),k(i+1,l)
                push!(F,l==1 ? (length(X),b,a) : (length(X),a,b))
            end
        end
        return X,F
    end
    @test strip(16,false)==strip(16,true)
    for (n,fold,passes) in ((16,true,8),(17,false,8),(17,true,8),
                            (26,true,8),(26,false,8),(26,true,11),(26,false,11))
        X,F=strip(n,fold)
        analysis=MeshAnalysis(X,F;settings=Settings(;passes))
        for w in (.119,1.91)
            d=decide(analysis,w)
            middle=[cld(a,n)==cld(b,n)==7 for (a,b) in d.edges]
            @test count(middle)==n
            if n==16
                @test all(==(:undecided),d.decision[middle])
            else
                @test all(==(fold),d.ray[middle])
                @test all(x->x in (:undecided,fold ? :crease : :seam),d.decision[middle])
            end
        end
    end

    # A common radial drift precludes the purely tangential sweep.
    # The interior test should still withhold the physical label.
    X,F=strip(16,true,.071)
    a=MeshAnalysis(X,F)
    d=decide(a,.119)
    middle=[cld(i,16)==cld(j,16)==7 for (i,j) in d.edges]
    @test count(middle)==16
    @test all(==(:undecided),d.decision[middle])

    # Some stations are clustered near each end. A normal displacement
    # can be small at every sample even though its one-sided derivative
    # jumps by twice the coefficient times the central speed.
    n=26
    for gap in (.0016,.1), bend in (0.,.00016,.001)
        stations=[sign(j)*(1-gap*(6-abs(j))) for j=-6:6]
        X,F=strip(n,false;stations,bend)
        A=MeshAnalysis(X,F)
        for w in (.119,1.91)
            s=decide(A,w)
            middle=[cld(i,n)==cld(j,n)==7 for (i,j) in s.edges]
            @test count(middle)==n
            @test all(==(!iszero(bend)),s.ray[middle])
            @test all(==(:undecided),s.decision[middle])
        end
    end

    # The analytic velocity jump is parallel to the central tangent
    # at zero bend. At positive bend its normal projection is
    # 2*bend*abs(u+.2u^6), positive around the entire section.
    # Check every side. A curvature estimate on a narrow triangle
    # used to create a false chain along a generator of the sweep.
    R=(@SMatrix [1. 2. 2.;2. 1. -2.;-2. 2. -1.])/3
    for (n,d,gap) in ((24,8,.0016),(26,11,.0016),(37,11,.0016),
                      (26,8,.01),(32,8,.02)), bend in (0.,5e-5,.00033,.001)
        stations=[sign(j)*(1-gap*(6-abs(j))) for j=-6:6]
        X,F=strip(n,false;stations,bend)
        Y=[Point(Float32.(R*x+Point(.125,.20,-.25))) for x in X]
        A=MeshAnalysis(Y,reverse(F);settings=Settings(passes=d))
        for w in (.119,1.91)
            s=decide(A,w)
            target=map(s.edges) do (i,j)
                l=cld(i,n)
                l==cld(j,n) && (l in (1,13) || l==7 && bend>0)
            end
            @test count(target)==(2+(bend>0))*n
            @test s.ray==target
            @test all(i->s.decision[i]===:undecided ||
                          (s.decision[i]===:crease)==target[i],eachindex(target))
        end
    end
end

@testset "Divided differences on unequal intervals" begin
    # A bounded perturbation of a quadratic cannot exclude that
    # curvature. A sharp slope change or two separated ones can.
    s=[0.,.0008,.0016,.0024,.5,.9976,.9984,.9992,1.]
    tol=2e-6
    function locate(Y)
        V=diff(Y;dims=1)./diff(s)
        B=diff(V;dims=1)./(s[3:end]-s[1:end-2])
        return MC.shared_triple(s,B,tol)
    end
    for sign in (-1,1)
        Y=hcat(s,s.^2,sign*.9tol*(-1.).^(1:9))
        @test locate(Y)==0
        Y[:,2].+=sign*.25max.(s.-.5,0.)
        @test locate(Y)==4
        # Two remote jumps cannot both be attributed to the
        # single central triple.
        Z=copy(Y)
        Z[:,2].+=sign*.5max.(s.-s[3],0.)
        @test locate(Z)==0
    end
end
