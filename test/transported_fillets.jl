@testset "Tangent fillets with moving centers and changing radii" begin
    # A rectangular section with tangential quarter-circle fillets, one
    # subdivision of each straight side, then transport the smooth profile.
    # The only physical turns are on the two capped rims.
    for samples in (2,3,5,8), mode in (:radius,:shear,:fixed), layout in (:forward,:mixed,:back,:independent)
        rng=Xoshiro(990+samples)
        centers=[Point(1,.6,0),Point(-1,.6,0),Point(-1,-.6,0),Point(1,-.6,0)]
        function cross_section(t)
            section=Point[]
            r=mode===:radius ? .19+.05t : .19
            centers1=[Point(p[1]*(mode===:shear ? 1+.05t : 1.),p[2],0) for p in centers]
            for i in 1:4
                p=centers1[i]
                for j in 0:samples
                    phi=(i-1+j/samples)/2
                    push!(section,p+r*Point(cospi(phi),sinpi(phi),0))
                end
                push!(section,(p+centers1[mod1(i+1,4)])/2+r*Point(cospi(i/2),sinpi(i/2),0))
            end
            return [p+Point(mode===:shear ? .1t*p[2] : 0.,0.,0.) for p in section]
        end
        n=length(cross_section(0.))
        z=(0.,.175,.38,.5,.72,.84,1.)
        m=length(z)
        idx(i,k)=mod1(i,n)+(k-1)*n
        X=Point[p+Point(.19t,-.1t,2t) for t in z for p in cross_section(t)]
        push!(X,Point(0,0,0),Point(.19,-.1,2))
        F=NTuple{3,Int}[]
        for k in 1:m-1,i in 1:n
            a,b,c,d=idx(i,k),idx(i+1,k),idx(i+1,k+1),idx(i,k+1)
            slash=layout===:independent ? rand(rng,Bool) :
                  layout===:forward || (layout===:mixed && isodd(5k+3i))
            append!(F,slash ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        for i in 1:n
            push!(F,(m*n+1,idx(i+1,1),idx(i,1)),(m*n+2,idx(i,m),idx(i+1,m)))
        end
        rims=Set(minmax(idx(i,k),idx(i+1,k)) for k in (1,m) for i in 1:n)
        A=MeshAnalysis(X,F)
        for w in (.09,1.4)
            s=decide(A,w)
            selected=Set(minmax(s.edges[k]...) for k in findall(s.ray))
            wrong=count(k->s.decision[k]!=:undecided &&
                ((minmax(s.edges[k]...) in rims)!=(s.decision[k]==:crease)),eachindex(s.edges))
            @test selected==rims
            @test wrong==0
        end
    end
end

@testset "An affine image of a fillet at registered angles" begin
    function fillet_case(scale,back,edit)
        X=Point[]
        z=[0.,.12,.42,.75,1.]
        R=(@SMatrix [1. 2. 2.; 2. 1. -2.; -2. 2. -1.])/3
        for t in z
            p=Point(1+.33t,2-.18t,3t)
            u=Point(1+.2t,0,0)
            v=Point(.4t,1-.3t,0)
            if edit===:pinch
                v=Point(0,1-2t,0)
                u=Point(1-2t,0,0)
            end
            angles=edit===:reorder ? (0.,.3,.09,.49,.5) : (0.,.09,.3,.49,.5)
            row=[p+sinpi(x)*u+(1-cospi(x))*v for x in angles]
            edit===:move && (row[3]+=.001t*u)
            edit===:inner && t==z[3] && (row[3]+=.002v)
            before=edit===:reverse ? p+u : p-u
            after=edit===:parallel ? last(row)+u : last(row)+v
            pushfirst!(row,before)
            push!(row,after)
            back && reverse!(row)
            append!(X,[scale*(R*x) for x in row])
        end
        rings=[(7i+1):(7i+7) for i in 0:length(z)-1]
        E=(mesh=(points=X,),)
        rows=(;rings,axis=R*Point(0,0,1),z=3scale.*z)
        return MC.transported_fillet(E,rows,1,7,scale*1e-10)
    end
    for scale in (1e-8,1.,1e8), back in (false,true)
        @test fillet_case(scale,back,:smooth)
        for edit in (:pinch,:move,:inner,:reverse,:reorder,:parallel)
            @test !fillet_case(scale,back,edit)
        end
    end
end

@testset "An isolated estimate inside a planar patch" begin
    # Keep the same extrapolation from the two outer turns and change
    # only the incident edge. The first two edges share vertex 2.
    function extrapolate(mode)
        edges=[(1,2),(2,3),(4,5),(6,7)]
        neighbors=[(1,2),(1,mode===:open ? 0 : 2),(3,4),(5,6)]
        m=(;points=1:7,edges,neighbors,turns=[0.,mode===:tilt ? .1 : 0.,.2,.2])
        flat=BitVector([true,mode!==:tilt,false,false])
        rows=fill(((main=3,mean=.2),(main=4,mean=.2)),4)
        E=(;mesh=m,flat,rows,settings=Settings(),excess=fill(-.4,4),hidden=fill(.4,4),
            errors=fill(.001,4),roundoff=fill(1e-13,4))
        sections=[NaN,mode in (:second,:excluded) ? NaN : 0.,0.,0.]
        tracks=mode===:excluded ? BitSet([2]) : BitSet()
        exterior=zeros(Int,4)
        unresolved=falses(4)
        MC.cancelled_bends!(unresolved,exterior,E,sections,(byface=ones(Int,6),),[true],tracks)
        return unresolved,exterior
    end
    for mode in (:alone,:open,:tilt,:second,:excluded)
        ambiguity,out=extrapolate(mode)
        @test ambiguity==[true,mode in (:second,:excluded),false,false]
        @test out==[mode in (:alone,:excluded) ? 0 : 3,mode===:second ? 3 : 0,0,0]
    end
end
