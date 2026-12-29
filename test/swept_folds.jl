module SweptFoldTests

using MeshCreases, Test, StaticArrays, LinearAlgebra, Random
const Point=SVector{3,Float64}
const Face=NTuple{3,Int}
const Rat=Rational{BigInt}

function sheet(height,m=9,n=4,first=4)
    points=[Point(i-first,j,height(i-first)) for j in 0:n for i in 0:m]
    faces=Face[]
    for j in 0:n-1,i in 1:m
        a=i+j*(m+1)
        c=a+m+2
        push!(faces,(a,a+1,c),(a,c,c-1))
    end
    points,faces
end

function check_fit(fit,X,F,tolerance)
    sec=fit.section
    @test fit.error<=tolerance
    @test length(fit.parameters)==length(X)
    @test fit.separation>4tolerance
    worst=zero(Rat)
    for (x,(u,z)) in zip(X,fit.parameters)
        @test sec.domain[1]<=u<=0 || 1<=u<=sec.domain[2]
        @test 0<=z<=1
        v,a=u<=0 ? sec.first : sec.second
        h=Rat(u)-Rat(sec.t)
        p=Rat.(sec.meeting)+h*Rat.(v)+(h*h)*Rat.(a)+Rat(z)*Rat.(sec.span)
        worst=max(worst,sum(abs2,Rat.(x)-p))
    end
    @test worst<=Rat(fit.error)^2
    panels=facet_edges(X,F)
    for k in 1:2
        @test !isempty(fit.rows[k])
        for e in fit.rows[k]
            @test all(i->fit.parameters[i][1]==k-1,panels.edges[e])
        end
    end
    @test fit.neither.interval==(sec.t,sec.t)
    @test fit.both.interval==(0.,1.)
    @test fit.first_only.interval[1]==0 && sec.t<fit.first_only.interval[2]<1
    @test fit.second_only.interval[2]==1 && 0<fit.second_only.interval[1]<sec.t
    @test length(fit.neither.folds)==1
    designs=fit.neither,fit.both,fit.first_only,fit.second_only
    normal=Rat.(fit.normal)
    span=Rat.(sec.span)
    axis=cross(cross(span,Rat.(sec.transverse)),span)
    @test dot(cross(span,axis),normal)>0
    for (u,(v,a)) in ((sec.domain[1],sec.first),(sec.t,sec.first),
                      (sec.t,sec.second),(sec.domain[2],sec.second))
        @test dot(axis,Rat.(v)+2*(Rat(u)-Rat(sec.t))*Rat.(a))>0
    end
    for i in 2:4
        @test length(designs[i].folds)==2
        for j in 1:i-1
            d=maximum(abs(dot(normal,Rat.(p)-Rat.(q))) for (p,q) in zip(designs[i].probes,designs[j].probes))
            @test d^2>=Rat(fit.separation)^2*dot(normal,normal)
        end
    end
end
function row_positions(fit,X,F)
    edges=facet_edges(X,F).edges
    Set(Set(minmax(map(i->Tuple(X[i]),edges[e])...) for e in row) for row in fit.rows)
end

@testset "Four sections with the same samples" begin
    X,F=sheet(x->x<=0 ? x^2/40 : .37^2/40+.425*(x-.37)-.018*(x-.37)^2)
    fit=swept_fold_examples(X,F;tolerance=1e-11)
    check_fit(fit,X,F,1e-11)
    @test all(abs(p[1]-.37)<1e-12 for p in only(fit.neither.folds))
    @test all(length(row)==4 for row in fit.rows)
    @test fit.separation>0.01
    original=row_positions(fit,X,F)
    rng=MersenneTwister(8241)
    for e in (-800,0,800)
        rotation=Matrix(qr(randn(rng,3,3)).Q)
        shift=randn(rng,Point)
        V=randperm(rng,length(X))
        inverse=invperm(V)
        Y=[Point(ldexp.(rotation*x+shift,e)) for x in X[V]]
        G=[Tuple(shuffle(rng,[inverse[i] for i in f])) for f in shuffle(rng,F)]
        tol=ldexp(1e-11,e)
        w=swept_fold_examples(Y,G;tolerance=tol)
        check_fit(w,Y,G,tol)
        @test row_positions(w,X[V],G)==original
        @test abs(ldexp(w.separation,-e)-fit.separation)<1e-10
    end
    Y=[X[i] for t in F for i in t]
    G=[(i,i+1,i+2) for i in 1:3:length(Y)]
    w=swept_fold_examples(Y,G;tolerance=1e-11)
    check_fit(w,Y,G,1e-11)
    @test row_positions(w,Y,G)==original
    Z=Float32.(reduce(hcat,X))
    @test swept_fold_examples(Z,F;tolerance=1e-11)===nothing
    tol=8eps(maximum(abs,Z))
    check_fit(swept_fold_examples(Z,F;tolerance=tol),Point.(eachcol(Z)),F,tol)
    bad=copy(X)
    bad[13]+=Point(0,0,.01)
    for (x,f) in ((bad,F),(X,F[2:end]),(X,vcat(F,[F[1]])),(X,vcat(F,[(1,1,1)])),
                  sheet(x->0.),sheet(x->x^2/40))
        @test swept_fold_examples(x,f;tolerance=1e-11)===nothing
    end
    q=Rat(1e-11)-Rat(eps(1e-11))/4
    @test q<Rat(1e-11) && Float64(q)==1e-11
    @test isequal(swept_fold_examples(X,F;tolerance=q),fit)
    for tol in (true,false,0.,-1.,Inf,NaN)
        @test_throws ArgumentError swept_fold_examples(X,F;tolerance=tol)
    end
    @test_throws ArgumentError swept_fold_examples(X,[(1,2,500)];tolerance=1e-11)
end

@testset "Tangent bridges" begin
    # At exactly 9/32 both halfway bridges meet an arc tangentially.
    for b in (9/32,prevfloat(9/32),nextfloat(9/32))
        X,F=sheet(x->x^2/8-b*max(x-.5,0),7,2,3)
        h=swept_fold_examples(X,F;tolerance=1e-11)
        check_fit(h,X,F,1e-11)
        for form in (h.first_only,h.second_only)
            a,c=extrema(line[1][1] for line in form.folds)
            slope=((c^2-a^2)/8-b*(c-.5))/(c-a)
            @test min(abs(slope-a/4),abs(slope-c/4+b))>1e-6
        end
    end
end

@testset "Clearance after restoring a large offset" begin
    H=1.25*2.0^35
    u=eps(H)
    X,F=sheet(x->H+u*(32776*(x-.5)^2-23044*abs(x-.5)),7,2,3)
    h=swept_fold_examples(X,F;tolerance=64u)
    check_fit(h,X,F,64u)
    @test h.separation>256u
end

orders((a,b,c))=((a,b,c),(b,c,a),(c,a,b),(a,c,b),(b,a,c),(c,b,a))
@testset "Projected triangle area is independent of input winding" begin
    X,F=sheet(x->.3abs(x-.5),7,2,3)
    left,right=orders(F[1]),orders(F[4])
    source=X[10]
    @test source==Point(-2,1,.75)
    for height in (.003,.007,.012), z in (source[3],.45)
        X[10]=Point(source[1],height,z)
        for a in left,b in right
            F[1],F[4]=a,b
            @test isnothing(swept_fold_examples(X,F;tolerance=.001))==(height<=.007 || z!=source[3])
        end
    end
end
end
