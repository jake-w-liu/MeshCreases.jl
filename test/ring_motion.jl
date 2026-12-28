@testset "A transverse jump can cancel in the mean" begin
    # The normal changes on each open arc for shear, stretch
    # and translation. Each jump can vanish at isolated points.
    # Pure spin is tangential. Its samples admit a smooth fit.
    n,m,k=22,10,4
    t(j)=j/m*(.86+.14*j/m)
    center(s)=Point(.014s^2,-.023s+.035s^2,2.72s)
    for role in (:shear,:stretch,:shift,:spin,:smooth), pose in (false,true)
        X,F=test_loft(n,m,0.)
        for j in 0:m, i in 0:n-1
            s=t(j)
            h=.0008*(s-t(k))
            q=max(0.,h)
            u,v=cospi(2i/n),sinpi(2i/n)
            du,dv=role===:shear ? (2q*v,0.) :
                  role===:stretch ? (q*u,-q*v) :
                  role===:shift ? (q,0.) :
                  role===:spin ? (-q*v,q*u) : (h*u,-h*v)
            X[1+i+j*n]=center(s)+Point(.73*(u+du)+.072*(v+dv),.055*(u+du)+.52*(v+dv),0.)
        end
        X[end-1],X[end]=center(0.),center(1.)
        if pose
            R=(@SMatrix [1. 2. 2.;2. 1. -2.;-2. 2. -1.])/3
            X=[Point(Float32.(R*x+Point(.125,.20,-.25))) for x in X]
            reverse!(F)
        end
        a=MeshAnalysis(X,F)
        for w in (.09,1.7)
            s=decide(a,w)
            target=map(s.edges) do (u,v)
                l=div(u-1,n)
                l==div(v-1,n) && (l in (0,m) || l==k && role in (:shear,:stretch,:shift))
            end
            @test s.ray==target
            @test all(i->s.decision[i]===:undecided ||
                          (s.decision[i]===:crease)==target[i],eachindex(target))
        end
    end
end

@testset "A change in angular sampling on a stationary cylinder" begin
    # The radial ripple is smooth and strictly convex, with n periods.
    # Rotating an n-sample lattice makes its radius appear to change
    # at every point at once. Compare a real change without rotation.
    n,m,k=16,12,5
    t(j)=let z=j/m; z+.1z*(z-1) end
    for omega in (.01,.014), rotate in (false,true)
        X,F=test_loft(n,m,0.)
        for j in 0:m, i in 0:n-1
            p=omega*max(0.,t(j)-t(k))
            a=2pi*i/n+(rotate ? p : 0.)
            r=1+.72/n*(rotate ? sin(n*a)/n : p)
            X[1+i+j*n]=Point(.9r*cos(a),.71r*sin(a),1.8*t(j))
        end
        X[end-1],X[end]=Point(0,0,0),Point(0,0,1.8)
        s=decide(MeshAnalysis(X,F),.081)
        target=map(s.edges) do (u,v)
            l=div(u-1,n)
            l==div(v-1,n) && (l in (0,m) || l==k && !rotate)
        end
        @test count(target)==n*(2+!rotate)
        @test s.ray==target
        @test all(i->s.decision[i]===:undecided ||
                      (s.decision[i]===:crease)==target[i],eachindex(target))
    end
end

@testset "Station spacing can understate uncertainty at a fold" begin
    # Two clusters at the ends, with just the hinge inside.
    # On these stations, max(0,x), x=s-1/2, is within .0092
    # of x/2+x^2+.0092, even though least squares has a larger
    # maximum residual. A wide gap gives a misleading local scale.
    s=[0.,.02,.04,.5,.96,.98,1.]
    x=s.-.5
    @test 104maximum(abs,max.(0.,x) .- (x./2 .+ x.^2 .+ .0092))<1
    n=16
    for ratio in (104.,125.)
        X,F=test_loft(n,6,0.)
        for j in eachindex(s), i in 0:n-1
            r=1+ratio*2.336e-6*max(0.,x[j])
            X[(j-1)*n+i+1]=Point(r*cospi(2i/n),r*sinpi(2i/n),2s[j])
        end
        X[end-1]=Point(0,0,0)
        X[end]=Point(0,0,2)
        g=only(MeshAnalysis(X,F).groups)
        E=g.profile.base
        tol=max(4E.resolution,sqrt(eps())*E.size)
        rows=MC.loft_rows(E,MC.SurfaceModels.plates(E),tol)
        m=MC.matched_loft(E,rows,tol)
        @test m.k==4
        @test 112tol<m.jump_error<113tol
        expected=ratio==104 ? :unknown : :transverse
        @test MC.ring_motion(E,rows,m,tol,m.jump_error)===expected
        # The radial profile normally runs before the general loft.
        # Exercise the latter directly to isolate its uncertainty.
        turn=fill(NaN,length(g.sections))
        v=falses(length(turn))
        MC.loft_turns!(turn,E,MC.SurfaceModels.plates(E),copy(v),copy(v),copy(v))
        @test count(==(MC.UNCERTAIN_TURN),turn)==(ratio==104 ? n : 0)
        @test count(>(0.),turn)==(ratio==104 ? 0 : n)
    end
end

@testset "Two short groups near the caps" begin
    # Pack three samples near each end. The sharp profile is
    # continuous at x=0. All other profiles have a continuous slope.
    s=[0.,.02,.04,.5,.96,.98,1.]
    for n in (16,29), law in (:sharp,:cubic,:tangent,:cylinder)
        X,F=test_loft(n,6,0.)
        for j in eachindex(s), i in 0:n-1
            x=2s[j]-1
            r=1+(law===:sharp ? .00017max(0.,x) : law===:cubic ? .001x^3 :
                 law===:tangent ? .06max(0.,x)^2 : 0.)
            X[(j-1)*n+i+1]=Point(r*cospi(2i/n),r*sinpi(2i/n),x+1)
        end
        X[end-1]=Point(0,0,0)
        X[end]=Point(0,0,2)
        for Y in (X,[Point(Float32.(v)) for v in X])
            a=decide(MeshAnalysis(Y,F),.1)
            truth=map(a.edges) do (i,j)
                l=div(i-1,n)
                l==div(j-1,n) && (l in (0,6) || l==3 && law===:sharp)
            end
            @test a.ray==truth
            @test all(i->a.decision[i]===:undecided ||
                          (a.decision[i]===:crease)==truth[i],eachindex(truth))
        end
    end
end
