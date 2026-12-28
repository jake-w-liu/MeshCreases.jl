# On the two bands next to the middle ring, a kink in the radius
# cancels the bend. Both secants coincide even though the derivatives
# differ. With transverse drift this happens on just one meridian.
@testset "A fold between coplanar bands" begin
    function cancelled(n,t,k,quartic,drift,layout,factor)
        pts=Point[]
        faces=NTuple{3,Int}[]
        id(i,j)=mod1(i,n)+n*(j-1)
        z=t.-t[k]
        a,b=-z[k-1],z[k+1]
        # Across the chord bisected by the x axis, translation along x
        # contributes to the normal secant with factor 1/cos(pi/n).
        delta=(.5+drift)*(a+b)+quartic*(a^3+b^3)
        center(x)=Point(drift*x^2*cospi(1/n),.08x,2.4x)
        for x in z, i in 1:n
            r=1+.5x^2+quartic*x^4-factor*delta*abs(x)/2
            push!(pts,center(x)+r*Point(cospi((2i-1)/n),.74sinpi((2i-1)/n),0.))
        end
        for j in 1:length(t)-1, i in 1:n
            a,b,c,d=id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)
            if layout===:fan || (layout===:some && isodd(i+j))
                push!(pts,(pts[a]+pts[b]+pts[c]+pts[d])/4)
                l=length(pts)
                append!(faces,((a,b,l),(b,c,l),(c,d,l),(d,a,l)))
            else
                append!(faces,((a,b,c),(a,c,d)))
            end
        end
        for j in (1,length(t))
            push!(pts,center(z[j]))
            for i in 1:n
                a,b=id(i,j),id(i+1,j)
                push!(faces,j==1 ? (length(pts),b,a) : (length(pts),a,b))
            end
        end
        return pts,faces
    end

    for (m,k,quartic) in ((6,4,0.), (8,5,.5), (10,5,.37), (16,10,.28)),
        drift in (0.,.13), layout in (:fan,:some,:single), factor in (0.,1.)
        n=17
        t=[l/m+.018sinpi(2l/m) for l in 0:m]
        x,f=cancelled(n,t,k,quartic,drift,layout,factor)
        a=MeshAnalysis(x,f)
        for w in (.03,1.)
            y=decide(a,w)
            mid=BitVector(cld(i,n)==cld(j,n)==k for (i,j) in y.edges)
            rims=BitVector(cld(i,n)==cld(j,n) && cld(i,n) in (1,m+1) for (i,j) in y.edges)
            @test count(mid)==n && count(rims)==2n
            @test y.ray==rims .| (mid .& (factor>0))
            if factor>0
                @test minimum(y.turn[mid])<1e-10
                @test all(y.decision[mid].===:undecided)
            end
        end
    end
end
