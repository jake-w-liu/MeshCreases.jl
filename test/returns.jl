@testset "Surveyed open walls and a continuous shoulder" begin
    # A short group of uneven observations with direction changes caused
    # only by cross-track measurement errors, away from the actual corners.
    n,m=31,3
    x=collect(-15.:15.)
    x[8:9].=[-8.966,-8.93]
    for (ks,turns) in (((),()),((16,),(.32,)),((5,12,17,22,27),(.38,-.64,.78,-.65,.38))),
        noise in (false,true), smooth in (false,true)
        smooth && !isempty(ks) && continue
        function height(i)
            u=x[i]
            h=smooth ? .21*(abs(u)>3 ? abs(u)-1.5 : u*u/6) : -.11u
            for (k,t) in zip(ks,turns)
                h+=t*max(0.,u-x[k])
            end
            if noise
                h+=.004sin(i*1.91)+(i in 7:9 ? (-.009,.014,-.006)[i-6] : 0.)
            end
            h
        end
        F=NTuple{3,Int}[]
        for j in 0:m-1,i in 1:n-1
            a=i+j*n
            append!(F,((a,a+1,a+n),(a+1,a+1+n,a+n)))
        end
        for unit in (1.,1/1024)
            X=[unit*Point(x[i],j,height(i)) for j in 0:m for i in 1:n]
            A=MeshAnalysis(X,F)
            for wave in (.29,3.7)
                s=decide(A,wave*unit)
                truth=BitVector(s.kind[i]===:boundary || (mod1(a,n)==mod1(b,n) && mod1(a,n) in ks)
                                for (i,(a,b)) in enumerate(s.edges))
                @test count(truth)==2(n-1+m)+m*length(ks)
                @test s.ray==truth
                @test all(i->s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i],eachindex(truth))
            end
        end
    end
end
@testset "Localize a panel corner in a short pair" begin
    n,m=32,3
    x=collect(-14.:17.)
    x[24]=x[23]+.036
    F=NTuple{3,Int}[]
    for j in 0:m-1,i in 1:n-1
        a=i+j*n
        append!(F,((a,a+1,a+n),(a+1,a+1+n,a+n)))
    end
    # Each profile has two independent quadratic branches with the
    # same curvature. The hinge belongs at one, or neither, reading.
    for corner in (0,23,24), err in (false,true)
        function height(i)
            h=.024x[i]+.0018x[i]^2
            corner==0 || (h-=.39max(0.,x[i]-x[corner]))
            h+(err ? (i==23 ? -.011 : i==24 ? .013 : 0.) : 0.)
        end
        X=Point[Point(x[i],height(i),j) for j in 0:m for i in 1:n]
        s=analyze_edges(X,F,.15)
        truth=BitVector(s.kind[i]===:boundary || mod1(a,n)==mod1(b,n)==corner
                        for (i,(a,b)) in enumerate(s.edges))
        @test s.ray==truth
        @test count(truth)==2(n-1+m)+m*(corner!=0)
        @test all(i->s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i],eachindex(truth))
    end
end

@testset "Alternating folds with one panel per ramp" begin
    # A line in each panel is shared by both adjacent stations. Its
    # ordinary panel turn is a change of slope along the sheet.
    rng = Xoshiro(994)
    m = 3
    for n in (8,9,12,13,23,50), h in (.14,.53,.82,1.65), jitter in (false,true)
        U = random_rotation(rng)
        X = Point[]
        F = NTuple{3,Int}[]
        for j in 0:m, k in 0:n-1
            x = k + (jitter ? .09sin(k) : 0.)
            p = U*Point(x,isodd(k) ? h : 0.,j)
            push!(X,jitter ? p+1.e-5randn(rng,Point) : p)
        end
        for j in 0:m-1, k in 1:n-1
            a = j*n+k
            append!(F,iseven(n) ? ((a,a+1,a+n+1),(a,a+n+1,a+n)) :
                                  ((a,a+1,a+n),(a+1,a+n+1,a+n)))
        end
        shuffle!(rng,F)
        a = MeshAnalysis(X,F)
        for w in (.22,5.)
            s = decide(a,w)
            truth = BitVector(s.kind[i]==:boundary || mod1(v,n)==mod1(u,n)
                              for (i,(v,u)) in enumerate(s.edges))
            @test count(truth)==m*n+2(n-1)
            @test s.ray==truth
            @test all(i->s.decision[i]==:undecided || (s.decision[i]==:crease)==truth[i],
                      eachindex(s.edges))
        end
    end
end

@testset "A smooth wave and a folded wall with identical samples" begin
    for n in (8,11,16), h in (.28,.68)
        # The smooth function has zero slope at every integer.
        # The polygonal interpolant changes slope by 2h there.
        smooth(k) = h*(1-cospi(k))/2
        folded(k) = h*abs(mod(k+1,2)-1)
        X = [Point(i,j,smooth(i)) for j in 0:2 for i in 0:n-1]
        @test X == [Point(i,j,folded(i)) for j in 0:2 for i in 0:n-1]
        @test smooth(.25) != folded(.25)
        F = NTuple{3,Int}[]
        for j in 0:1, i in 1:n-1
            k = i+j*n
            append!(F,((k,k+1,k+n),(k+1,k+n+1,k+n)))
        end
        a = MeshAnalysis(X,F)
        s = decide(a,.13)
        folds = BitVector(s.kind[i]!=:boundary && mod1(v,n)==mod1(u,n)
                          for (i,(v,u)) in enumerate(s.edges))
        @test count(folds)==2(n-2)
        @test all(==(:undecided),s.decision[folds])
        for truth in (s.kind .== :boundary, (s.kind .== :boundary) .| folds)
            drawing = [edge=>(truth[k] ? :crease : :seam) for (k,edge) in enumerate(s.edges)]
            @test confirmed_mask(a,drawing) == truth
            @test length(confirmed_segments(a,drawing).edges) == count(truth)
        end
    end
end

@testset "Sample outside a tangential contact" begin
    normal=Point(0.,0.,1.)
    function unmeasured_join(δ,a,b,offset,flip)
        # Four points on a line terminating at (0,0), then a segment of
        # length offset at bearing δ tangent to an arc of an ellipse.
        u=Point(cos(δ),sin(δ),0.)
        v=Point(-sin(δ),cos(δ),0.)
        line=[Point(-k,0.,0.) for k in (0.,.75,1.8,2.94)]
        P=Point[zero(Point)]
        for t in (.12,.19,.32,.4,.57,.61)
            push!(P,(offset+a*sin(t))*u+flip*b*(1-cos(t))*v)
        end
        return line,P
    end
    for δ in (0.,-.02,.031), (a,b) in ((5.,5.),(6.,4.1),(4.8,6.3)), off in (.13,.37),flip in (-1,1)
        line,P=unmeasured_join(δ,a,b,off,flip)
        for side in (normal,-normal), scale in (1.,2.0^-9,2.0^8)
            q=scale*Point(-8.1,2.9,3.)
            L=[q+scale*p for p in line]
            B=[q+scale*p for p in P]
            proposed=MC.contact_turn(L,B,side,8scale,8.e-6scale,.05)
            @test isapprox(proposed,abs(δ);atol=1.e-9)
            B[5]+=scale*Point(0.,1e-4,0.)
            @test isnan(MC.contact_turn(L,B,side,8scale,8.e-6scale,.05))
        end
    end
    for (a,b) in ((0.,.03),(.03,0.),(NaN,NaN))
        @test isnan(MC.unique_contact(a,b))
    end
    @test MC.unique_contact(.02,NaN)==MC.unique_contact(NaN,.02)==.02
    L,P=unmeasured_join(.02,6.,4.,.24,1.)
    L[3],L[4]=L[4],L[3]
    @test isnan(MC.contact_turn(L,P,normal,8.,8e-6,.05))
end

@testset "An on-sample corner can also admit an earlier tangent" begin
    # The straight line y = d*x terminates at the origin on the
    # ellipse (x/a)^2 + (1+y)^2 = 1. The tangent drawn from x=-h
    # can touch between -h and 0 without a visible change at -h.
    rng=Xoshiro(5043)
    for a in (1.,1.45), h in (.095,.125,.18), f in (-1,1),
        factor in (.25,.8), scale in (2.0^-8,1.,2.0^7)
        d=factor*h/(a^2*(1+sqrt(1-(h/a)^2)))
        Q=random_rotation(rng)
        place(x,y)=scale*(Q*Point(x,f*y,0.)+Point(3.,-2.,1.))
        line=[place(-k*h,-d*k*h) for k in 1:4]
        for dy in (0.,1.e-7)
            # Shift the entire arc. The first sample still lies
            # within the position uncertainty of the incoming line.
            arc=[line[1:1]; [place(a*sin(t),dy+cos(t)-1) for t in 0.:.125:.625]]
            @test isnan(MC.contact_turn(line,arc,Q*Point(0.,0.,1.),
                                       4scale,4.e-6scale,.05))
        end
        # At the join itself, a displaced tangent inferred from
        # roundoff must never override the original tangent fit.
        pushfirst!(line,place(0.,0.))
        arc=[place(a*sin(t),cos(t)-1) for t in 0.:.125:.75]
        @test isnan(MC.contact_turn(line,arc,Q*Point(0.,0.,1.),
                                   4scale,4.e-6scale,.05))
    end
end

@testset "A rounded shoulder away from a short pair of returns" begin
    # A quadratic fillet on one panel and opposing perturbations at
    # the two ends of a short interval. There are three true corners.
    n,m=32,3
    x=collect(1.:63.)
    x[24]=x[23]+.036
    faces=NTuple{3,Int}[]
    for j in 0:m-1,i in 1:n-1
        a=i+j*n
        b,c,d=a+1,a+n,a+1+n
        append!(faces,iseven(i+j) ? ((a,b,d),(a,d,c)) : ((a,b,c),(c,b,d)))
    end
    for knots in ((12,19,28),(14,23,28))
        function height(i)
            t=x[i];z=abs(t-8)
            h=.14*(z>=4.1 ? z-2.05 : z^2/8.2)
            for (j,k) in enumerate(knots)
                h+=(-1)^j*(.32+.07*j)*max(0.,t-x[k])
            end
            return h+(i==23 ? -.011 : i==24 ? .013 : 0.)
        end
        X=Point[Point(x[i]-15,height(i),-.74+1.91*(j/m)^1.16) for j in 0:m for i in 1:n]
        model=MeshAnalysis(X,faces)
        for wave in (.15,1.7)
            s=decide(model,wave)
            truth=BitVector(s.kind[l]===:boundary || (mod1(a,n)==mod1(b,n) && mod1(a,n) in knots)
                            for (l,(a,b)) in enumerate(s.edges))
            @test count(truth)==2(n-1+m)+m*length(knots)
            @test s.ray==truth
            @test all(i->s.decision[i]===:undecided || (s.decision[i]===:crease)==truth[i],eachindex(truth))
        end
        # On a longer wall one window supports only the local pair.
        # It must not erase a resolved corner in a neighboring window.
        P=Point[Point(x[i],height(i),0.) for i in eachindex(x)]
        axis=Point(0.,0.,1.)
        E=(;settings=Settings())
        tol=1.e-6*norm(P[end]-P[1])
        first_fit=MC.profile_window(P[1:48],axis,E,tol)
        @test isnan(first_fit[28])
        a=MC.supported_profile(P,axis,E,tol)
        b=reverse(MC.supported_profile(reverse(P),axis,E,tol))
        @test a[28]>0 && b[28]>0
        @test isfinite.(a)==isfinite.(b)
        @test findall(>(0.),a)==findall(>(0.),b)
    end
end

@testset "Two different crease locations on the same sampled strip" begin
    # One line ends at the origin. Another turns at -1/8 to follow
    # the tangent to the same parabola at -1/16. No interior sample
    # separates them. A flat pair of panels can hide a real crease.
    direct(x) = x<0 ? 3x/64 : -x^2/2
    shifted(x) = x< -1/8 ? 3x/64 : x< -1/16 ? x/16+1/512 : -x^2/2
    grid = -1.:.125:1.
    @test direct.(grid) == shifted.(grid)
    @test direct(-3/32) != shifted(-3/32)
    @test shifted(-1/8)==-3/512 && shifted(-1/16)==-1/512
    rng=Xoshiro(988)
    n,m=length(grid),3
    faces=NTuple{3,Int}[]
    for j in 0:m-1, i in 1:n-1
        k=j*n+i
        append!(faces,((k,k+1,k+n),(k+1,k+1+n,k+n)))
    end
    for f in (-1.,1.), c in (.25,1.,4.)
        X=[Point(t,c*f*direct(t),j/m) for j in 0:m for t in grid]
        Q=random_rotation(rng)
        a=MeshAnalysis([Q*x.+5. for x in X],faces)
        for wave in (.02,.5)
            s=decide(a,wave)
            for x in (-1/8,0.)
                at=map(e->X[e[1]][1]==X[e[2]][1]==x,s.edges)
                @test count(at)==m
                @test all(==(:undecided),s.decision[at])
                truth=(s.kind .== :boundary) .| at
                drawing=[e=>(truth[i] ? :crease : :seam) for (i,e) in enumerate(s.edges)]
                @test confirmed_mask(a,drawing)==truth
            end
        end
    end
end
