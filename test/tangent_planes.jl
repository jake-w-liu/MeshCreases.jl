# Two analytic walls have identical samples even before rounding.
# In the second wall replace abs(d) on |d|<=h by h*p(d/h). The
# even polynomial meets abs(t) at t=±1 through the second derivative
# and has p(0)=p'(0)=0. Its largest slope is 7/(3sqrt(3)).
# Thus x still increases across the row. Both graphs are regular.
@testset "Known creases on walls with identical sampled coordinates" begin
    p(t)=t^2*(15-10t^2+3t^4)/8
    @test p(0)==0 && p(1)==p(-1)==1
    @test (30-40+18)//8==1 && 30-120+90==0
    R=(@SMatrix [2. -2. 1.; 1. 2. 2.; -2. -1. 2.])/3
    for n in (8,10)
        m,k=6,2
        function wall(i,j,rounded)
            s,v=i/n,j/m
            b=rounded && abs(i-k)<=1 ? p(i-k) : abs(i-k)
            x=s+.085v^2+.012s*v+.1*(b/n)
            y=v-.04s^2
            return Point(x,y,.14x+.055v^2)
        end
        X=[wall(i,j,false) for j in -m:m for i in -n:n]
        @test X==[wall(i,j,true) for j in -m:m for i in -n:n]
        X=[round.(256*(R*u))/256 for u in X]
        id(i,j)=(j+m)*(2n+1)+i+n+1
        F=NTuple{3,Int}[]
        rim=Set{Tuple{Int,Int}}()
        for j in -m:m, i in -n:n
            a=id(i,j)
            abs(i)==n && j<m && push!(rim,(a,id(i,j+1)))
            abs(j)==m && i<n && push!(rim,(a,id(i+1,j)))
            (i==n || j==m) && continue
            b,c,e=a+1,a+2n+1,a+2n+2
            append!(F,isodd(i+j) ? ((a,b,c),(b,e,c)) : ((a,b,e),(a,e,c)))
        end
        # The scalar triple product of the mean transverse tangent,
        # the tangent along the row and the jump is -0.00176*s*v.
        # Every segment midpoint has v!=0. Removing the jump makes
        # the tangent plane continuous along the entire row.
        row=Set((id(k,j),id(k,j+1)) for j in -m:m-1)
        a=MeshAnalysis(X,F)
        for wave in (.06,2.2)
            s=decide(a,wave)
            traced=findall(e->minmax(e...) in row,s.edges)
            @test length(traced)==2m
            @test all(i->s.decision[i]===:undecided,traced)
        end
        @test_throws ArgumentError confirmed_mask(a)
        for wanted in (rim,union(rim,row))
            drawing=[e=>(minmax(e...) in wanted ? :crease : :seam) for e in a.panels.edges]
            mask=confirmed_mask(a,reverse(drawing))
            @test Set(minmax(e...) for e in a.panels.edges[mask])==wanted
            segments=confirmed_segments(a,drawing)
            @test Set(minmax(e...) for e in segments.edges)==wanted
            @test length(segments.edges)==length(wanted)
            i=findfirst(pair->minmax(first(pair)...) in row,drawing)
            e,kind=drawing[i]
            other=kind===:crease ? :seam : :crease
            @test_throws ArgumentError confirmed_mask(a,[drawing;reverse(e)=>other])
            deleteat!(drawing,i)
            @test_throws ArgumentError confirmed_segments(a,drawing)
        end
    end
end
