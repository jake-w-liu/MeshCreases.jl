@testset "A straight flank and an elliptic arch" begin
    # Endpoints of the arc are (±.5,0). The derivative there is
    # proportional to (∓sin(alpha),height*cos(alpha)). It agrees
    # with the vertical flank exactly when alpha is zero.
    function arch(n,alpha,height;offset=.04)
        arc(t)=Point(.5cos(t),.5height*(sin(t)-sin(alpha)),0.)/cos(alpha)
        section=[Point(.5,-.57,0.)]
        for i=0:n
            push!(section,arc(alpha+(pi-2alpha)*(i/n+offset*sinpi(2i/n))))
        end
        push!(section,Point(-.5,-.83,0.))
        p=length(section)
        pts=Point[z+Point(0,0,j/3) for j=0:5 for z in section]
        faces=NTuple{3,Int}[]
        id(i,j)=p*j+mod1(i,p)
        for j=0:4,i=1:p
            a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            append!(faces,[(a,b,c),(a,c,d)])
        end
        for j in (0,5)
            push!(pts,Point(0.,-.2,j/3))
            for i=1:p
                a,b=id(i,j),id(i+1,j)
                push!(faces,j==0 ? (length(pts),b,a) : (length(pts),a,b))
            end
        end
        pts,faces,p
    end
    for n in (8,17,33),height in (1.,1.7),degrees in (0.,.15,-2.)
        X,F,p=arch(n,deg2rad(degrees),height)
        A=MeshAnalysis(X,F)
        for wavelength in (.07,1.9)
            s=decide(A,wavelength)
            rails=findall(e->abs(e[1]-e[2])==p && max(e...)<=6p,s.edges)
            station(e)=mod1(first(s.edges[e]),p)
            joint=filter(e->station(e) in (2,p-1),rails)
            @test length(rails)==5p && length(joint)==10
            @test all(e->s.ray[e]==(station(e) in (1,p) ||
                       (!iszero(degrees) && station(e) in (2,p-1))),rails)
            @test all(e->s.decision[e]===:undecided,joint)
        end
    end

    # Roundoff on an exact 30-degree turn must not change the reason.
    X,F,p=arch(6,0.,1.;offset=0.)
    Q=(@SMatrix [3. 0. 4.;0. 5. 0.;-4. 0. 3.])/5
    for w in (.07,1.9)
        s=analyze_edges(X,F,w)
        u=analyze_edges([Q*x+Point(1.2,-3.,.1) for x in X],F,w)
        rails=findall(e->abs(e[1]-e[2])==p && max(e...)<=6p &&
                         mod1(min(e...),p) in 3:7,s.edges)
        @test length(rails)==25
        @test s.edges==u.edges
        @test all(i->abs(abs(s.turn[i])-pi/6)<1e-12,rails)
        @test s.reason[rails]==u.reason[rails]
    end
end
