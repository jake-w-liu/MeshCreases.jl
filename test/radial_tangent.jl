@testset "Circular joins between irregular samples" begin
    function curved_bands(n,k,l,d,tilt,bow,pose,rows)
        X = MC.Vec3[]
        T = NTuple{3,Int}[]
        # The two arcs are parametrized by signed distance before the
        # smooth quartic perturbation. Their tangent angles at the join
        # are tilt and tilt+d. The end rings bound planar caps.
        for j in -rows:rows, i in 1:n
            t = j/rows
            s = .52*(t+.23*t*(1-abs(t))*sinpi(2.3i+.19j))
            theta=tilt+(s<0 ? 0. : d)
            a=s<0 ? k : l
            h=theta+a*s/2
            r=1 + s*sinc(a*s/(2pi))*sin(h) + bow*s^4
            z=s*sinc(a*s/(2pi))*cos(h)
            push!(X, MC.Vec3(r*cospi(2i/n),r*sinpi(2i/n),z))
        end
        push!(X,MC.Vec3(0,0,first(X)[3]),MC.Vec3(0,0,last(X)[3]))
        pos(i,j)=j*n+mod1(i,n)
        for j in 0:2rows-1, i in 1:n
            a,b,c,f=pos(i,j),pos(i+1,j),pos(i+1,j+1),pos(i,j+1)
            if isodd(i+j)
                push!(T,(a,b,c),(a,c,f))
            else
                push!(T,(a,b,f),(b,c,f))
            end
        end
        for i in 1:n
            push!(T,(length(X)-1,pos(i+1,0),pos(i,0)),(length(X),pos(i,2rows),pos(i+1,2rows)))
        end
        if pose!=0
            pose==2 && (X = MC.Vec3.(map(p->Float32.(p),X)))
            X = [MC.Vec3(-2p[1]-p[2]+2p[3],2p[1]-2p[2]+p[3],p[1]+2p[2]+2p[3])/3 + MC.Vec3(7,-2,3) for p in X]
            T = [(a,c,b) for (a,b,c) in reverse(T)]
        end
        return X,T
    end

    # Both tangent directions are defined by the generating arcs. The
    # quartic perturbation and its derivative vanish at the shared ring.
    for (k,l) in ((0.,.6),(.9,-.8)), d in (0.,.016,-.05), bow in (0.,.04), pose in 0:2
        n,rows=17,8
        X,T=curved_bands(n,k,l,d,.06,bow,pose,rows)
        a=MeshAnalysis(X,T)
        for w in (.125,1.25)
            s=decide(a,w)
            truth=falses(length(s.edges))
            for (i,(u,v)) in enumerate(s.edges)
                row=(u-1)÷n
                truth[i]=row==(v-1)÷n && (row in (0,2rows) || row==rows && d!=0)
            end
            @test count(truth)==n*(2+(d!=0))
            @test s.ray==truth
            @test all(s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i]
                      for i in eachindex(truth))
        end
    end
    # A large excursion through a gap can change the fitted slope.
    z=[0.,.02,.04,.06,.1,.11,.98,1.]
    @test isnothing(MC.radial_tangent(z,1 .+ z.^2,eachindex(z),0.,1.,1e-6))
end

@testset "Clustered axial samples on a smooth circular wall" begin
    # With z=0 at the join, both perturbations have zero derivative
    # there. A few nearly complete rings can nevertheless give the
    # two separate implicit fits different extrapolated slopes.
    function clustered(rows,step,kind)
        n=13
        width=.55*step/rows
        X=MC.Vec3[]
        T=NTuple{3,Int}[]
        for j in -rows:rows, i in 0:n-1
            t=0<abs(j)<rows ? .003sinpi(.313i+.157j^2+.071i*j) : 0.
            z=(j+t)*.55/rows
            h=kind==:rounded ? z^2/hypot(z,width) : width*(1-exp(-(z/width)^2))
            r=1+.1z+.08z^2+.04h
            angle=2pi*(i+.133sin(i))/n
            push!(X,MC.Vec3(r*cos(angle),r*sin(angle),z))
        end
        pos(i,j)=j*n+mod1(i,n)
        for j in 0:2rows-1,i in 1:n
            a,b,c,d=pos(i,j),pos(i+1,j),pos(i+1,j+1),pos(i,j+1)
            if isodd(i+j)
                push!(T,(a,b,c),(a,c,d))
            else
                push!(T,(a,b,d),(b,c,d))
            end
        end
        push!(X,MC.Vec3(0,0,-.55),MC.Vec3(0,0,.55))
        for i in 1:n
            push!(T,(length(X)-1,pos(i+1,0),pos(i,0)),(length(X),pos(i,2rows),pos(i+1,2rows)))
        end
        a=MeshAnalysis(X,T)
        for wave in (.075,1.25)
            v=decide(a,wave)
            ring=findall(e->(e[1]-1)÷n==rows==(e[2]-1)÷n,v.edges)
            @test length(ring)==n
            @test !any(v.ray[ring])
            @test !any(==(:crease),v.decision[ring])
        end
    end
    clustered(4,1,:rounded)
    clustered(6,2,:gauss)
end
