@testset "Curvature across registered rings" begin
    s=[0.,.091,.236,.358,.46,.57,.69,.83,1.]
    tol=2.e-6
    peaks(x,y,tol)=MC.radial_peaks(x,y,tol,Settings())
    # A cubic radius has an affine second divided difference.
    # Changing station spacing and reversing the axis must preserve it.
    for t in (s, 1 .- reverse(s)), a in (-1.,-.15,.4,1.)
        r=@. 1 + (t-a)^3
        @test isempty(peaks(t,r,tol))
        @test isempty(peaks(t,fill(1.,length(t)).+2tol.*(-1.).^(1:length(t)),tol))
        for h in (2,5,8)
            c=@. 1+.04*(t-a)^3+.3*abs(t-t[h])
            @test peaks(t,c,tol)==[h]
            @test peaks(1 .- reverse(t),reverse(c),tol)==[length(t)+1-h]
        end
    end

    # The sample behind the nearest bend lies across an inflection.
    # Only the cubic continuation and the nearest bend have to agree.
    for (t,k,a,j) in ((collect(0:7)./7,2,.35,.21),
                      (collect(0:7)./7,7,.65,-.21))
        base=@. .74+.04t+.5*(t-a)^3
        @test isempty(peaks(t,base,tol))
        @test peaks(t,base.+j.*max.(0.,t.-t[k]),tol)==[k]
    end

    # The opposite chords of each cell are parallel. Either diagonal
    # and a subdivision at the mean give exactly the same trapezoid.
    function bands(n,layout,level,jump)
        p=Point[]
        f=NTuple{3,Int}[]
        center(z)=Point(.12z,-.06z^2,2.7z)
        id(i,j)=mod1(i,n)+(j-1)*n
        for z in s, i in 1:n
            r=.8+.099cospi(1.3z)+jump*max(0.,z-s[level])
            push!(p,center(z)+r*Point(cospi(2i/n),sinpi(2i/n),0.))
        end
        for j in 1:length(s)-1, i in 1:n
            a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            if layout===:single
                append!(f,((a,b,c),(a,c,d)))
            elseif layout===:alternating && iseven(i+j)
                append!(f,((a,b,d),(b,c,d)))
            else
                push!(p,(p[a]+p[b]+p[c]+p[d])/4)
                l=length(p)
                append!(f,((a,b,l),(b,c,l),(c,d,l),(d,a,l)))
            end
        end
        for j in (1,length(s))
            push!(p,center(s[j]))
            for i in 1:n
                a,b=id(i,j),id(i+1,j)
                push!(f,j==1 ? (length(p),b,a) : (length(p),a,b))
            end
        end
        return p,f
    end

    for n in (16,25), (level,jump) in ((5,0.),(2,.81),(5,.98),(8,-.55),(5,.047)),
        layout in (:single,:alternating,:center)
        x,f=bands(n,layout,level,jump)
        result=MeshAnalysis(x,f)
        for wave in (.1,2.1)
            y=decide(result,wave)
            on(k,(i,j))=cld(i,n)==cld(j,n)==k
            rims=BitVector(on(1,e) || on(length(s),e) for e in y.edges)
            mid=BitVector(on(level,e) for e in y.edges)
            @test count(mid)==n && count(rims)==2n
            @test y.ray==rims .| (mid .& (abs(jump)>.5))
            @test !any(y.decision[.!rims .& .!mid].===:crease)
            if jump!=0
                @test !any(y.decision[mid].===:seam)
            end
            if jump==.047
                @test all(y.decision[mid].===:undecided)
            end
        end
    end
end
