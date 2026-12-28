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

    @testset "Welded corners and neighboring sheets" begin
        # The plate has a single handle. Add a corner copy, a second
        # closed sheet sharing one vertex, or a nearby open triangle.
        for extra in (:copy,:weld,:touch,:sheet,:near), tilt in (false,true)
            X,F,sides,_ = drill(6,:round,1)
            p = X[13]
            if extra in (:copy,:weld)
                push!(X,p+Point(extra==:copy ? 0. : 2.0^-28,0.,0.))
                F[1] = (1,2,length(X))
            else
                a = 13
                if extra==:near
                    p += Point(1.e-4,0.,0.)
                    push!(X,p)
                    a = length(X)
                end
                push!(X,p+Point(.8,.1,0.),p+Point(.4,.6,.1))
                b,c = length(X)-1,length(X)
                push!(F,(a,b,c))
                if extra==:touch
                    push!(X,p+Point(.25,0.,-.6))
                    d = length(X)
                    push!(F,(a,c,d),(a,d,b),(b,d,c))
                end
            end
            if tilt
                X = [Point(2x+2y-z,-x+2y+2z,2x-y+2z)/3 for (x,y,z) in X]
            end
            a = MeshAnalysis(X,F)
            g = only(a.groups)
            E = g.profile.base
            @test count(MC.closed_handle_faces(E.mesh,g.joint))==60
            @test count(isfinite,g.bore_radius)==30
            @test E.connection.joined==Int(extra==:weld)
            s = decide(a,1.e-4)
            ids = [get(sides,minmax(e...),nothing)==[:bore,:bore] for e in s.edges]
            @test count(ids)==30
            @test !any(s.ray[ids])
            @test all(==(:undecided),s.decision[ids])
        end
    end

    @testset "Round, tapered and oblique holes in shallow and deep plates" begin
        for n in (6,12), outer in (2.,12.), mode in (:round,:cone,:straight,:oblique),
            height in (.001,.003,.75,18.,80.), tilt in (false,true)
            X,F,sides,_ = drill(n,mode,1)
            for (i,(x,y,z)) in pairs(X)
                factor = hypot(x,y)>1.5 ? outer/2 : 1.
                u,v,w = x*factor,y*factor,z*height/.75
                mode==:oblique && (u+=.1w)
                q = tilt ? Point(2u+2v-w,-u+2v+2w,2u-v+2w)/3 : Point(u,v,w)
                X[i] = Point(Float32.(q))
            end
            a = MeshAnalysis(X,F)
            g = only(a.groups)
            if mode==:round
                @test count(isfinite,g.bore_radius)==5n
                s = decide(a,1.e-4)
                ids = [sides[minmax(e...)]==[:bore,:bore] for e in s.edges]
                @test count(ids)==5n
                @test !any(s.ray[ids])
                @test all(!=(:crease),s.decision[ids])
            else
                @test isnothing(g.bore_radius)
            end
        end
    end
end
