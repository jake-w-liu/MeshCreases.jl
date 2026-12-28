@testset "Contacts behind closed walls" begin
    function block!(X,F,lo,hi,n,alt;missing=false)
        id = Dict{NTuple{3,Int},Int}()
        function at(p)
            return get!(id,p) do
                push!(X, lo+(hi-lo).*SVector(p)/n)
                length(X)
            end
        end
        for ax in 1:3, z in (0,n), i in 0:n-1,j in 0:n-1
            missing && (ax,z,i,j)==(2,0,0,0) && continue
            a,b,c,d=map(((s,t),)->at(ntuple(k->k==ax ? z : k==mod1(ax+1,3) ? s : t,3)),
                        ((i,j),(i+1,j),(i+1,j+1),(i,j+1)))
            if alt
                push!(F,(a,b,d),(b,c,d))
            else
                push!(F,(a,b,c),(a,c,d))
            end
        end
    end
    function blocks(n;gap=0.,missing=false,alt=true)
        X=SVector{3,Float64}[]; F=NTuple{3,Int}[]
        block!(X,F,SVector(-1.,0.,0.),SVector(0.,1.,1.),n,false;missing)
        block!(X,F,SVector(gap,0.,0.),SVector(1.0+gap,1.,1.),n,alt)
        return X,F
    end

    @testset "Midpoint ray and open interval intersect different faces" begin
        # Along +x this ray hits the shared diagonal of a square.
        # Its symbolic offset chooses one triangle, independently of winding.
        for scale in (-1074,0,1018)
            f(x,y,z) = ldexp.(Point(x,y,z),scale)
            a,b = f(-1,1,1),f(1,1,1)
            u,v,w,t = f(3,0,0),f(3,2,0),f(3,2,2),f(3,0,2)
            for (p,q) in ((a,b),(b,a))
                @test MC.enclosure_hit(p,q,u,v,w) === :crossing
                @test MC.enclosure_hit(p,q,w,v,u) === :crossing
                @test MC.enclosure_hit(p,q,t,u,w) === :outside
            end
            # A vertex touch, a crossing away from the midpoint and
            # a coplanar overlap all preclude omission. Touching only
            # an endpoint leaves the open interval clear.
            @test MC.enclosure_hit(f(3,-1,0),f(3,1,0),u,v,w) === :touch
            @test MC.enclosure_hit(f(3,-1,1),f(3,1,-1),u,v,w) === :touch
            @test MC.enclosure_hit(f(-1,1,1),f(4,1,1),u,v,w) === :touch
            @test MC.enclosure_hit(f(3,-1,0),u,u,v,w) === :outside
            @test MC.enclosure_hit(f(3,-1,0),t,u,v,w) === :outside
            @test MC.enclosure_hit(u,v,u,v,w) === :touch
        end
    end
    @testset "Inner diagonals and exterior rays" begin
        for alt in (true,false), n in (2,4)
            X,F=blocks(n;alt)
            a=MeshAnalysis(X,F)
            s=decide(a,0.23)
            # Four runs of length 2 along x, eight unit runs along y,z.
            function outside(e)
                i,j=e
                count(k -> X[i][k]==X[j][k] &&
                      (k==1 ? abs(X[i][k])==1 : X[i][k] in (0,1)),1:3)>=2
            end
            @test s.ray==outside.(s.edges)
            @test length(a.flat_joints)==4n
            @test count(e -> s.kind[e]===:junction,a.enclosed_joints)==2n*(n-1)+(alt ? 0 : n^2)
            @test all(==(:joint),s.reason[a.enclosed_joints])
            @test all(==(:undecided),s.decision[a.enclosed_joints])
            @test isempty(intersect(a.flat_joints,a.enclosed_joints))
            @test !any(decide(a,2.4).ray[a.enclosed_joints])
            @test Set(ray_segments(a,0.23).edges)==Set(s.edges[s.ray])
            @test length(ray_segments(a,0.23).edges)==16n
            mask=falses(length(s.ray))
            mask[first(a.enclosed_joints)]=true
            @test only(ray_segments(a,mask).edges)==s.edges[first(a.enclosed_joints)]
            @test decide(a,.23).ray==s.ray
        end
        for (X,F) in (blocks(3;gap=2.0^-18),blocks(3;missing=true))
            @test isempty(MeshAnalysis(X,F).enclosed_joints)
        end
        X,F=blocks(2;gap=2.0^-18)
        @test length(ray_segments(MeshAnalysis(X,F),.23).edges)==48
    end
    @testset "Scaled and reordered shells with unrelated point numbers" begin
        rng=Xoshiro(77411)
        for n in (2,3), alt in (false,true), style in 1:3
            X,F=blocks(n;alt)
            R=Matrix(qr(randn(rng,3,3)).Q)
            moved=[ldexp.(Point(R*x .+ 2.0),(-825,0,890)[style]) for x in X]
            if style==1
                Y=[moved[i] for t in F for i in t]
                V=[X[i] for t in F for i in t]
                G=[(i,i+1,i+2) for i in 1:3:length(Y)]
            else
                p=randperm(rng,length(X))
                back=invperm(p)
                Y,V=moved[p],X[p]
                G=[Tuple(shuffle(rng,[back[i] for i in t])) for t in shuffle(rng,F)]
            end
            panels=facet_edges(Y,G)
            H=[map(i->panels.vertex[i],t) for t in G]
            ids=MC.enclosed_joints(Y,H,panels,fill(:joint,length(panels.edges)))
            function inside(e)
                i,j=e
                m=(V[i]+V[j])/2
                return V[i][1]==V[j][1]==0 && 0<m[2]<1 && 0<m[3]<1
            end
            @test ids==findall(inside,panels.edges)
            @test count(e -> panels.kind[e]===:junction,ids)==2n*(n-1)+(alt ? 0 : n^2)
        end
    end
end
