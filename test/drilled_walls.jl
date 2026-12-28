@testset "Through holes with samples between the rims" begin
    function drill(n,mode,pose)
        points=Point[]
        F=NTuple{3,Int}[]
        region=Symbol[]
        function face(t,s)
            push!(F,t)
            push!(region,s)
        end
        for level in 0:3,j in 0:n-1
            z = isodd(level) ? .75 : 0.
            r = level>=2 ? 2. : mode==:cone && level==1 ? .85 : 1.
            θ=2π*j/n
            push!(points,Point(r*cos(θ),r*sin(θ),z))
        end
        for i in 1:n
            j=mod1(i+1,n)
            a,b,c,d=i,j,n+i,n+j
            p,q,u,v=2n+i,2n+j,3n+i,3n+j
            face((a,b,p),:bot); face((b,q,p),:bot)
            face((c,u,d),:top); face((d,u,v),:top)
            face((p,q,u),:outer);face((q,v,u),:outer)
            face((b,c,d),:bore)
            # Subdivide one triangle per cell using a point on the chosen wall.
            if mode==:empty || mode==:patch && i>n÷3
                face((b,a,c),:bore)
            else
                h=mode==:skinny ? .002 : .3
                y=.48points[b]+(.52-h)*points[a]+h*points[c]
                if mode!=:straight && !(mode==:facet && i==2)
                    radial=Point(y[1],y[2],0.)
                    R = mode==:cone ? (1-.15h) : mode==:step && i==1 ? .96 : 1.
                    y+=(R/norm(radial)-1)*radial
                end
                push!(points,y)
                k=length(points)
                face((b,a,k),:bore); face((a,c,k),:bore);face((c,b,k),:bore)
            end
        end
        if mode==:oval
            points=[Point(1.15x,y,z) for (x,y,z) in points]
        end
        scale=pose==2 ? exp2(-330.) : pose==3 ? exp2(330.) : 1.
        if pose>1
            if pose==2
                points=[Point(2x+2y-z,-x+2y+2z,2x-y+2z)*scale for (x,y,z) in points]
                scale*=3
            elseif pose==3
                points=[Point(-z,y,x)*scale for (x,y,z) in points]
            else
                points=[Point(Float32.((x,y,z))) for (x,y,z) in points]
            end
            rng=Xoshiro(898n+pose)
            s=randperm(rng,length(points)); t=invperm(s); f=randperm(rng,length(F))
            points=points[s]; region=region[f]
            F=[map(i->t[i],rev) for rev in reverse.(F[f])]
        end
        # Identify sides by construction, independently of the fitted wall.
        sides=Dict{Tuple{Int,Int},Vector{Symbol}}()
        for (q,t) in enumerate(F), j in 1:3
            push!(get!(Vector{Symbol},sides,minmax(t[j],t[mod1(j+1,3)])),region[q])
        end
        @assert all(t->length(t)==2,values(sides))
        return points,F,sides,scale
    end
    for n in (6,12), mode in (:round,:skinny,:straight,:empty,:patch,:facet,:cone,:step,:oval), pose in 1:4
        X,F,sides,scale = drill(n,mode,pose)
        a = MeshAnalysis(X,F)
        group = only(a.groups)
        E = group.profile.base
        pieces = falses(length(E.mesh.edges))
        MC.drilled_walls!(pieces,E,MC.SurfaceModels.plates(E))
        # Check the actual IDs in the original numbering. The outer
        # cylinder has the same caps, with the plate on the other side.
        want = Set(e for (e,t) in sides if t==[:bore,:bore])
        matched = Set(minmax(group.panel_vertex[i],group.panel_vertex[j])
                      for (i,j) in E.mesh.edges[pieces])
        if mode in (:round,:skinny)
            @test matched == want
            @test all(group.varying[pieces])
            @test length(want)==5n
            @test isfinite.(group.bore_radius)==pieces
            unit = ldexp(scale,group.power+E.power)
            @test all(x -> isapprox(x,unit;rtol=1.e-5),group.bore_radius[pieces])
            # Compare with the same local decisions when only this
            # smooth-wall alternative is withheld.
            control = deepcopy(a)
            only(control.groups).varying[pieces] .= false
            fill!(only(control.groups).bore_radius,Inf)
            for w in (1.e-4,1.,256.)
                z = decide(a,w*scale)
                ids = [minmax(i,j) in want for (i,j) in z.edges]
                @test count(ids)==5n
                @test !any(z.ray[ids])
                @test all(!=(:crease),z.decision[ids])
                baseline = decide(control,w*scale)
                @test z.decision == baseline.decision
                @test z.ray[.!ids] == baseline.ray[.!ids]
                @test z.reason[.!ids] == baseline.reason[.!ids]
                if w>1.
                    weak = ids .& (z.decision .== :undecided)
                    @test any(weak)
                    @test all(==(:wave),z.reason[weak])
                end
                if n==6 && w<=1.
                    @test count(baseline.ray[ids]) == (mode==:skinny ? 2n : n)
                    @test all(==(:undecided),z.decision[ids .& baseline.ray])
                end
            end
        else
            # A chord sample, a partial arc, or a resolved change of
            # section is insufficient evidence for a smooth cylinder.
            @test isempty(matched)
            @test isnothing(group.bore_radius)
        end
    end
end
