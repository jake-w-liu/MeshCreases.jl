using Test, MeshCreases, LinearAlgebra, StaticArrays

@testset "A scattered elliptical sweep with one planar interior loop" begin
    for (mode,closed) in ((:weak,true),(:valley,false),(:joined,true),(:rounded,false))
        n,k,h,aspect,omega = closed ? (13,3,1.74,1.42,-.37) : (21,5,2.53,2.17,.81)
        z=[0.,.098,.219,.342,.494,.626,.744,.881,1.]
        ix(i,j)=(i-1)*n+mod1(j,n)
        X=SVector{3,Float64}[]
        T=NTuple{3,Int}[]
        sharp=mode in (:weak,:valley)
        for i in eachindex(z), j in 1:n
            t=z[i]+(i in (1,k,length(z)) ? 0. : .025sin(3i+1.619j+.32cos(j-i)))
            x=t-z[k]
            y=max(0.,x)
            u=2pi*(j-1)/n
            theta=u+.11sin(u)+.23/n*sin(3u-2i)
            change=if sharp
                (mode===:weak ? .012 : -.089)*y+.016y^2
            elseif mode===:joined
                .073y^2
            else
                .5*.103*(hypot(x,.08)+x)
            end
            r=.38-.013t+.051t^2+change
            a,b=r*sqrt(aspect)*cos(theta),r/sqrt(aspect)*sin(theta)
            sn,cs=sincos(.28+omega*t)
            push!(X,SVector(.117t+cs*a-sn*b,-.053t+sn*a+cs*b,h*t))
        end
        for i in 1:length(z)-1, j in 1:n
            a,b,c,d=ix(i,j),ix(i,j+1),ix(i+1,j+1),ix(i+1,j)
            if isodd(i+j)
                push!(T,(a,b,d),(b,c,d))
            else
                push!(T,(a,b,c),(a,c,d))
            end
        end
        scale=closed ? 2.0^-10 : 1.
        if closed
            for i in (1,length(z))
                t=z[i]
                push!(X,SVector(.117t+.035,-.053t-.071,h*t))
                for j in 1:n
                    a,b=ix(i,j),ix(i,j+1)
                    push!(T,i==1 ? (a,length(X),b) : (b,length(X),a))
                end
            end
            a=normalize(SVector(2.,3.,6.))
            b=normalize(cross(a,SVector(-4.,2.,1.)))
            Q=hcat(a,b,cross(a,b))
            X=[SVector{3,Float64}(Float32.(scale*(Q*x+SVector(.1,.33,-.4)))) for x in X]
            T=[reverse(t) for t in reverse(T)]
        end
        A=MeshAnalysis(X,T)
        loop=Set(A.panels.vertex[ix(k,j)] for j in 1:n)
        I=findall(e->all(in(loop),e),A.panels.edges)
        @test length(I)==n
        for wave in (.091,1.2)
            s=decide(A,scale*wave)
            @test all(==(sharp),s.ray[I])
            @test all(==(:undecided),s.decision[I])
        end
    end
end
