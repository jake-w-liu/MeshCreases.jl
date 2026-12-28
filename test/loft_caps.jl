@testset "An elliptical tube with a break in one radius" begin
    # At z=zc the slope of x changes by slope*cos(t). Project it
    # against the normal of the ellipse. The jump is proportional
    # to cos(t)^2, so every arc contains a crease for nonzero slope.
    # A chord centered on a pole can still have two coplanar faces.
    for (n,m,k,phase) in ((28,12,6,0.),(42,14,7,0.),(55,16,10,.37)),
        slope in (-.13,0.,.035)
        X,F=test_loft(n,m,0.;twist=0.)
        zc=3k/m
        for j in 0:m, i in 0:n-1
            z=3j/m
            a=.83+slope*max(0.,z-zc)
            t=2(i+phase)/n
            X[1+j*n+i]=Point(z,a*cospi(t),.61sinpi(t))
        end
        X[end]=Point(3.,0.,0.)
        for pose in (false,true)
            if pose
                R=@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.]
                X=[Point(Float32.(R*p/3 .+ .25)) for p in X]
                reverse!(F)
            end
            a=MeshAnalysis(X,F)
            g=only(a.groups)
            E=g.profile.base
            tol=max(4E.resolution,sqrt(eps())*E.size)
            planes=MC.SurfaceModels.plates(E)
            if !pose && n==28
                # An expanding second half extends outside the
                # supporting planes of the straight first half.
                pairs=MC.SurfaceModels.cap_pairs(E,planes,tol)
                @test length(pairs)==(slope>0 ? 1 : 1+n÷2)
            end
            rows=MC.loft_rows(E,planes,tol)
            @test length(rows.rings)==m+1
            @test count(isfinite,g.sections)==(m-1)*n
            for wave in (.067,.82)
                s=decide(a,wave)
                target=map(s.edges) do (u,v)
                    l=div(u-1,n)
                    l==div(v-1,n) && (l==0 || l==m || l==k && slope!=0)
                end
                @test count(target)==n*(2+!iszero(slope))
                @test s.ray==target
                @test all(i->s.decision[i]===:undecided ||
                            (s.decision[i]===:crease)==target[i],eachindex(target))
            end
        end
    end
end
