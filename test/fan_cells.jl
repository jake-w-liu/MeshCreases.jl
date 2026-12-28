@testset "Translated fans and a flat contact beside a bend" begin
    function strip(height)
        # A four-triangle fan about an independent surface sample.
        points=[Point(i/8,j/4,height(i/8)) for j in 0:4 for i in -9:2:9]
        faces=NTuple{3,Int}[]
        for j in 0:3, i in 1:9
            a=10j+i
            b,c,d=a+1,a+11,a+10
            ucenter=(points[a][1]+points[c][1])/2
            push!(points,Point(ucenter,(j+.5)/4,height(ucenter)))
            m=length(points)
            append!(faces,((a,b,m),(b,c,m),(c,d,m),(d,a,m)))
        end
        return points,faces
    end
    h=1/8
    for jumps in ((),(-h,),(-h,h))
        x,t=strip(u->.1u^2+.12*(length(jumps)>=1 ? abs(u+h) : 0.)-
                         .08*(length(jumps)==2 ? abs(u-h) : 0.))
        s=analyze_edges(x,t,.016)
        correct=BitVector(s.kind[e]===:boundary ||
            (x[a][1]==x[b][1] && x[a][1] in jumps) for (e,(a,b)) in enumerate(s.edges))
        @test s.ray==correct
    end
    # Identical vertices. A fold at h/2 misses the mesh lines.
    # A quadratic chamfer interpolates it and has a distinct slope
    # at -h even though the two incident triangles are coplanar.
    ridge(u)=-abs(u-h/2)/16
    chamfer(u)=abs(u)>=h ? ridge(u) : (u-u^2/h-h)/32
    x,t=strip(ridge)
    @test (x,t)==strip(chamfer)
    # At -h the two slopes are 1/16 and 3/32.
    a=MeshAnalysis(x,t)
    for w in (.016,.33)
        s=decide(a,w)
        left=findall(e->x[e[1]][1]==x[e[2]][1]==-h,s.edges)
        @test length(left)==4
        @test all(==(:undecided),s.decision[left])
        @test all(i->!s.ray[i] || s.kind[i]===:boundary ||
                    x[s.edges[i][1]][1]==x[s.edges[i][2]][1],eachindex(s.edges))
    end
end
