@testset "A smooth shoulder on a circular wall" begin
    # Compare the same profiles with and without a genuine break of
    # slope at the middle ring. All sample displacements are below
    # 1e-7. The bump widths span one or two axial intervals.
    function shoulder(rows,kind,kink)
        n=13
        X=MC.Vec3[]
        T=NTuple{3,Int}[]
        for j in -rows:rows,i in 0:n-1
            offset=0<abs(j)<rows ? .003sinpi(.313i+.157j^2+.071i*j) : 0.
            z=.55*(j+offset)/rows
            w=.55/rows
            y=kind==:bump ? .04w*z^2/(z^2+w^2) :
              kind==:wave ? .1w*(1-cos(z/w)) : .2w*(1-exp(-(z/(2w))^2))
            r=1+.1z+.08z^2+y+kink*abs(z)
            0<abs(j)<rows && (r+=1e-7sin(5.9i+1.3j+.59i*j))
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
        if kink!=0
            @test !any(only(a.groups).varying)
        else
            v=decide(a,.075)
            truth=map(v.edges) do (p,q)
                i,j=(p-1)÷n,(q-1)÷n
                i==j && i in (0,2rows)
            end
            @test v.ray==truth
        end
    end
    for (rows,kind) in ((4,:wave),(6,:gauss),(4,:bump)), kink in (0.,.003,-.02)
        shoulder(rows,kind,kink)
    end
end
