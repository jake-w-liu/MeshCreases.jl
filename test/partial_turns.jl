# Matched and opposed normal velocities on a chord. With complex
# parameter u, the tangent at the central ring is the image of iu.
# For the fold, the jump is the image of .116*conj(u)^3. Their
# determinant before stretching is -.116*cos(4theta). For the shift
# and rotation it vanishes identically. The first changes the radius
# quadratically near the station and the second only changes sampling.
function moving_strip(n,role,ω,rev,phase)
    # Closed tube with a polynomial centerline and linearly changing n=3 mode.
    ζ=[0.,.046,.109,.177,.271,.377,.481,.582,.681,.771,.844,.925,1.]
    h=8
    tube(s)=Point(.083s*(s-.69), .059s*(1-s), 3.63s)
    points=Point[]
    for z in ζ,i in 0:n-1
        u=cispi((2i+phase)/n)
        amp=.058*(role==:smooth ? z-ζ[h] : abs(z-ζ[h]))
        t=sinpi(2*(2i+phase)/n)
        w=if role==:slide
            u*(1+im*amp*t)
        elseif role==:mixed
            u*(1+im*amp*t)+.4amp*conj(u)^3
        elseif role==:shift
            u*(1+im*amp)
        elseif role==:rotation
            u*cis(amp)
        else
            u+amp*conj(u)^3
        end
        v=complex(.85real(w)+.06imag(w),-.035real(w)+.62imag(w))*cis(ω*z)
        push!(points,tube(z)+Point(real(v),imag(v),0.))
    end
    m=length(ζ)
    idx(i,j)=n*(j-1)+mod(i,n)+1
    row(a)=cld(a,n)
    faces=NTuple{3,Int}[]
    for j=1:m-1,i=0:n-1
        a,b,c,d=idx(i,j),idx(i+1,j),idx(i+1,j+1),idx(i,j+1)
        append!(faces,iseven(i+j) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
    end
    for j in (1,m)
        push!(points,tube(ζ[j]))
        q=length(points)
        for i in 0:n-1
            a,b=idx(i,j),idx(i+1,j)
            push!(faces,j==1 ? (b,a,q) : (a,b,q))
        end
    end
    if rev
        Q=(@SMatrix [3. 4. 0.; -4. 3. 0.; 0. 0. 5.])/5
        points=[Q*p+Point(1.,-.75,-.5) for p in points]
        faces=reverse([(b,c,a) for (a,b,c) in faces])
    end
    physical(a,b)=row(a)==row(b) && (row(a) in (1,m) || (role in (:fold,:mixed) && row(a)==h))
    return (;points,faces,physical,row,h)
end

@testset "A fold can reverse on one mesh side" begin
    n=24
    phase=.103
    at(i)=cispi((2i+phase)/n)
    change(i)=.116conj(at(i))^3
    normal(i)=imag(conj(im*at(i))*change(i))
    @test minimum(abs(normal(i)) for i in 0:n-1)>.04
    @test all(i->isapprox(normal(i),-.116cospi(4(2i+phase)/n);atol=2e-15),0:n-1)
    opposite=Int[]
    for i in 0:n-1
        chord=at(i+1)-at(i)
        if imag(conj(chord)*change(i))*imag(conj(chord)*change(i+1))<0
            push!(opposite,i)
        end
        # The same chord sign test also fires for tangential motion.
        @test imag(conj(chord)*im*at(i))*imag(conj(chord)*im*at(i+1))<0
    end
    @test length(opposite)==8
    for role in (:fold,:smooth,:shift,:rotation),rev in (false,true)
        b=moving_strip(n,role,rev ? .81 : 0.,rev,phase)
        a=MeshAnalysis(b.points,b.faces)
        @test count(==(MC.PARTIAL_TURN),only(a.groups).sections)==(role==:fold ? 8 : 0)
        for wave in (.119,1.91)
            s=decide(a,wave)
            expected=[b.physical(e...) for e in s.edges]
            @test s.ray==expected
            @test all(i->s.decision[i] in (:undecided,expected[i] ? :crease : :seam),eachindex(expected))
            if role==:fold
                for i in opposite
                    x=n*(b.h-1)+1
                    k=only(findall(==(minmax(x+i,x+mod(i+1,n))),s.edges))
                    @test s.decision[k]==:undecided
                end
            end
        end
    end
end

@testset "Variable sliding velocity and a fold superposed on it" begin
    for role in (:slide,:mixed),rev in (false,true)
        b=moving_strip(24,role,rev ? .81 : 0.,rev,1.)
        a=MeshAnalysis(b.points,b.faces)
        for w in (.119,1.91)
            s=decide(a,w)
            target=[b.physical(e...) for e in s.edges]
            if role==:slide
                g=only(a.groups)
                byedge=Dict(g.profile.base.parts)
                conflicts=[i for (i,e) in g.mapping if g.sections[byedge[e]]==MC.SLIDING_TURN]
                @test length(conflicts)==4
                @test all(==(:undecided),s.decision[conflicts])
            end
            @test s.ray==target
            @test all(i->s.decision[i] in (:undecided,target[i] ? :crease : :seam),eachindex(target))
        end
    end

    # On the 16 nodes u^11 equals u^-5. The degree-six reconstruction
    # of T*cos(5θ) agrees with tangential motion at all the nodes but
    # has a normal component between them. A test at the nodes alone
    # would accept both models.
    n=16
    embed(v)=Point(real(v),imag(v),0.)
    t(u)=im*(u+.2u^6)
    j(u)=im*(u^6+u^-4+.2*(u^-5+u))/2
    nodes=cispi.(2*(1:n)/n)
    T=embed.(t.(nodes))
    J=embed.(j.(nodes))
    @test maximum(norm(cross(x,y)) for (x,y) in zip(T,J))<1e-13
    @test maximum(abs(imag(conj(t(u))*j(u))) for u in cispi.((1:2:31)/16))>.1
    check(V)=MC.sliding_section(Point(0,0,1),T,reduce(vcat,V),6,1e-5,1e-5)
    @test check(T)
    @test !check(J)
end
