@testset "Linear and quadratic changes against a rounded shoulder" begin
    x=[-1.,-.81,-.61,-.31,-.15,-.10,.018,.113,.214,.402,.57,.74,.89,1.]
    y=[-1.1,-.80,-.37,-.28,-.04,.25,.48,.87,1.03]
    m,n=length(x),length(y)
    X=[1+(m-1)*(u+1)/2 for u in x, v in y]
    Y=[1+(n-1)*(v-y[1])/(y[end]-y[1]) for u in x,v in y]
    height(p)=[.151u^2+.083v^2+.034u*v+.023exp(-((u-.03)/.21)^2)+
               .009cos(4.71u-.7)+.01u^2*v^2+p(u-x[8],v) for u in x,v in y]
    args=(X,Y,8e-6,3e-7,20.)
    for amp in (v->.014v,v->-.026*(1+.57v),v->.04*(1-.6v^2))
        Z=height((d,v)->amp(v)*abs(d))
        @test MC.changing_fold(Z,args...)==8
        @test MC.changing_fold(reverse(Z,dims=1),
                 m+1 .- reverse(X,dims=1),Y,8e-6,3e-7,20.)==m+1-8
        for width in (.003,1.e-5,1.e-7)
            smooth=height((d,v)->amp(v)*hypot(d,width))
            @test Z!=smooth
            @test isnothing(MC.changing_fold(smooth,args...))
        end
    end
    @test isnothing(MC.changing_fold(height((d,v)->.022abs(d)),args...))
    @test MC.convex_path(ones(3),[.5,1.5,2.5],1.5)
    @test !MC.convex_path(ones(3),[.25,1.,.6],2.)
    # Every slope pair admits its own interpolant. On the middle
    # span the two permitted end slopes cannot meet.
    @test MC.convex_path(ones(2),[0.,.9],1.)
    @test MC.convex_path(ones(2),[.9,1.0],1.)
    @test !MC.convex_path(ones(3),[0.,.9,1.],1.)
end
