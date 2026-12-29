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
    @testset "Different export counts on both sides of a contact" begin
        # Removing a square from y=0 opens the left cavity. From
        # outside, a straight ray through the aperture center reaches
        # each opposite rim on y=1, z=0 and z=1. The closed case
        # exposes none of the contact. The panel indices must be
        # preserved even when the two parts have unequal copy counts.
        rng=Xoshiro(88701)
        for n in (2,3), alt in (false,true), missing in (false,true)
            X,F=blocks(n;alt,missing)
            h=12n*n - (missing ? 2 : 0)
            M=Matrix(qr(randn(rng,3,3)).Q)
            shift=randn(rng,3)*6
            for power in (0,-790,830)
                Y=power==0 ? X : [ldexp.(Point(M*x+shift),power) for x in X]
                wave=ldexp(.23,power)
                for (l,r) in ((1,1),(2,2),(1,2),(3,2))
                    G=[repeat(F[1:h],l);repeat(F[h+1:end],r)]
                    G=[Tuple(shuffle(rng,collect(t))) for t in shuffle(rng,G)]
                    a=MeshAnalysis(Y,G)
                    s=decide(a,wave)
                    @test length(s.sides)==length(G)
                    at_rim(e)=begin
                        u,v=map(i->X[i],e)
                        u[1]==v[1]==0 && any(k->u[k]==v[k] && u[k] in (0.,1.),2:3)
                    end
                    function selected(e)
                        u,v=map(i->X[i],e)
                        outer=count(k->u[k]==v[k] &&
                                    (k==1 ? abs(u[k])==1 : u[k] in (0.,1.)),1:3)>=2
                        lip=all(p->p[2]==0 && p[1]<=-1+1/n && p[3]<=1/n,(u,v))
                        return outer || (missing && (at_rim(e) || lip))
                    end
                    expected=selected.(s.edges)
                    rim=findall(at_rim,s.edges)
                    @test length(rim)==4n
                    @test count(expected)==(missing ? 20n+2 : 16n)
                    @test s.ray==expected
                    @test Set(ray_segments(a,wave).edges)==Set(s.edges[expected])
                    @test all(==(:undecided),s.decision[rim])
                    @test isempty(intersect(rim,a.enclosed_joints))
                    @test Set(rim)==Set(missing ? a.open_joints : a.flat_joints)
                    mask=falses(length(s.ray))
                    mask[first(rim)]=true
                    @test only(ray_segments(a,mask).edges)==s.edges[first(rim)]
                    @test decide(a,wave).ray==s.ray
                end
            end
        end
    end
    @testset "An exposed fin and a crossing patch" begin
        X=Point[(0,0,0),(1,0,0),(0,1,0),(1,1,0),
                (.25,.125,-.25),(.25,.625,-.25),(.25,.375,.25),(.5,.5,-1)]
        for f in 0:3, m in 1:3
            G=repeat([(1,2,3),(3,2,4),fill((2,3,8),f)...],m)
            push!(G,(5,6,7))
            a=MeshAnalysis(X,G)
            s=decide(a,.31)
            e=only(findall(==((2,3)),s.edges))
            @test a.crossed[e]
            @test s.ray[e]==(f>0)
            @test ((2,3) in ray_segments(a,.31).edges)==(f>0)
        end
    end
    @testset "A resolved gap between nearly folded panels" begin
        for power in (-700,0,840), k in 1:3, step in (0.,0x1p-49,0x1p-31,0x1p-29)
            X=[ldexp.(circshift(x,k),power) for x in
               Point[(0,0,0),(1,0,0),(0,1,0),(1,1,step)]]
            F=[(1,2,3),(1,2,4)]
            @test MC.crosses_cores(X,F...)==iszero(step)
            @test MC.crosses_cores(X,F...,true)==(step<=0x1p-49)
            @test isempty(mesh_issues(X,F).interior_intersections)==!iszero(step)
            if step>=0x1p-31
                @test !any(MeshAnalysis(X,F).crossed)
            end
        end
    end
    @testset "Coordinate order cannot pair incident walls" begin
        # A superfluous fold across the shared wall can change a mark
        # one plate away. A conflicting set of such pairings can introduce
        # an artificial orientation cut on a remote, flat panel.
        for (n,opening,M,b) in (
            (2,true,
             [-0.5018454764711922 0.4368694122978609 -0.7465227621070396
               0.41747582523656185 -0.6335513830213775 -0.6514035465168666
              -0.7575388129254195 -0.6385591293452952 0.1355624772616847],
             Point(0.6675320463278401,-3.313816815238103,5.976316994830634)),
            (6,false,
             [-0.3828880977228253 0.9218134152102907 0.06047091995775024
              -0.16296114891278748 -0.1318308725570676 0.9777853982269662
               0.9093076314247125 0.36452798051615 0.20069624524040497],
             Point(-0.49313046697820045,-2.7771895671554976,-10.311878993843406)))
            X,F = blocks(n;missing=opening)
            if !opening
                for (i,(x,y,z)) in enumerate(X)
                    if x==0 && 0<y<1 && z==(n-1)/n
                        X[i] = Point(x,y,1+1/(8n))
                    end
                end
            end
            Y = [Point(M*x+b) for x in X]
            a = MeshAnalysis(X,F)
            s = decide(a,.23)
            c = MeshAnalysis(Y,F)
            t = decide(c,.23)
            @test s.edges == t.edges
            @test s.ray == t.ray
            @test s.decision == t.decision
            @test all(g -> all(e -> e[2] != MC.TWISTED,g.profile.base.mesh.neighbors),c.groups)
            @test Set(ray_segments(a,.23).edges)==Set(ray_segments(c,.23).edges)
            if opening
                i = only(findall(e -> Set(X[collect(e)])==Set([Point(-1,1,0),Point(-1,1,.5)]),s.edges))
                @test t.decision[i] === :crease
                @test t.ray[i]
            else
                @test length(t.ray)==1212
            end
        end
    end
end

@testset "Roundoff copies preserve contact without spreading crossed flags" begin
    for power in (-740,0,885), k in 0:2, flip in (false,true)
        at(x,y,z)=ldexp.(circshift(Point(x,y,z),k),power)
        for (height,delta,repeat) in ((1.,0x1p-48,true),(1.,0x1p-44,true),(1.,0x1p-40,false),
                                      (0x1p-16,0x1p-56,false),(1.,.125,false))
            X=Point[at(0.,0.,0.),at(1.,0.,0.),at(0.,height,0.),at(delta,height,0.)]
            a,b=flip ? ((3,2,1),(1,4,2)) : ((1,2,3),(1,2,4))
            @test MC.repeated_panel(X,a,b)==repeat
            @test MC.repeated_panel(X,b,a)==repeat
            @test MC.crosses_cores(X,a,b,true)
            @test all(==(!repeat),MC.crossed_vertices(X,[a,b],trues(2)))
            @test mesh_issues(X,[a,b]).interior_intersections==[(1,2)]
        end
        X=Point[at(0.,0.,0.),at(1.,0.,0.),at(0.,1.,0.),at(0.,1.,0x1p-49),
                at(.25,.25,-1.),at(.25,.25,1.),at(.35,.25,1.)]
        F=NTuple{3,Int}[(1,2,3),(1,2,4),(5,6,7)]
        @test MC.crosses_cores(X,F[1],F[2],true)
        @test MC.repeated_panel(X,F[1],F[2])
        @test !any(MC.crossed_vertices(X,F,BitVector([true,true,false])))
        @test all(MC.crossed_vertices(X,F,trues(3)))
    end
end

@testset "Roundoff copies at an open wall" begin
    # A parabolic cylinder is smooth. Two panels at its foot need
    # not switch on a ray there if their overlap comes from a copy.
    for shared in 0:2, pattern in (:along,:normal,:cross), delta in (0x1p-48,0x1p-22)
        pattern==:cross && shared>0 && continue
        X = [Point(x,y,x*x/16) for x in -4:4 for y in 0:1]
        F = NTuple{3,Int}[]
        for j in 1:2:16
            push!(F,(j,j+2,j+1),(j+1,j+2,j+3))
        end
        F = repeat(F,2)
        append!(X,(Point(0,-1,0),Point(1,-1,0)))
        face = (9,19,20)
        near = ntuple(3) do k
            k<=shared && return face[k]
            dz = pattern==:cross && k==1 ? -delta : delta
            v = pattern==:along ? Point(delta,0,0) : Point(0,0,dz)
            push!(X,X[face[k]]+v)
            length(X)
        end
        push!(F,face,near)
        a = MeshAnalysis(X,F)
        e = only(findall(==((9,10)),a.panels.edges))
        @test MC.repeated_panel(X,face,near) == (delta==0x1p-48)
        # A resolved coplanar overlap or a resolved crossing still
        # activates the local fallback. A parallel offset does not.
        crossed = delta==0x1p-22 && pattern!=:normal
        @test a.crossed[e] == crossed
        for wave in (.5,1.,3.,10.)
            s = decide(a,wave)
            @test s.decision[e] == :undecided
            @test s.ray[e] == crossed
            # Stitched coordinates may use a different source vertex.
            segments = ray_segments(a,wave)
            @test Set(Iterators.flatten(segments.sources)) == Set(findall(s.ray))
        end
    end
end
