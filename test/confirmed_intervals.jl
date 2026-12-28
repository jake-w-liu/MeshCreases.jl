# A nonconforming wall meeting a fin. The continuation through one part
# of the base is smooth. The two tails are free. The junction and fold
# are requested. The fourth face introduces a signed-zero duplicate.
function drawing_panels(u,z,b,turned,reverse_input)
    X = [(-6.,0.,0.),(6.,0.,0.),(0.,5.,0.),(-3.,0.,z),(2.,0.,z),(-2.,-3.,z),
         (u,0.,0.),(4.,0.,0.),(3.,0.,3.),(-6.,-0.,-0.),(-5.,3.,0.)]
    F = [(1,2,3),(5,4,6),(7,8,9),(10,3,11)]
    if turned
        # Orthogonal columns of length 3. Dyadic coordinates stay exact.
        X = [(32-x+2y+2w,-17+2x-y+2w,4+2x+2y-w) for (x,y,w) in X]
    end
    X = [ldexp.(v,b) for v in X]
    reverse_input && (F=reverse(reverse.(F)))
    return X,F
end

function check_drawing_intervals(u,z,b,turned,rev)
    X,F = drawing_panels(u,z,b,turned,rev)
    a=MeshAnalysis(X,F)
    h=facet_segments(X,F)
    @test h.panels.edges==a.panels.edges
    @test a.panels.vertex[10]==1
    seam=(4, u<2 ? 7 : 5)
    take(e) = !(e==(1,3) || (z==0 && e==seam))
    key(e)=reverse(map(i->i==1 ? 10 : i,e))
    drawing = [key(e)=>(take(e) ? :crease : :seam) for e in h.edges]
    fixed = confirmed_intervals(a,drawing)
    @test Set(fixed.edges)==Set(filter(take,h.edges))
    @test length(unique(fixed.edges))==length(fixed.edges)
    byedge(h)=Dict(zip(h.edges,h.sources))
    @test byedge(fixed)==Dict(e=>s for (e,s) in byedge(h) if take(e))
    @test confirmed_intervals(a,Dict(reverse(drawing)))==fixed
    @test confirmed_intervals(a,[drawing;(1,3)=>:seam])==fixed
    @test_throws ArgumentError confirmed_intervals(a,drawing[2:end])
    @test_throws ArgumentError confirmed_intervals(a,[drawing;(3,1)=>:crease])
    @test_throws ArgumentError confirmed_intervals(a,[drawing;(1,2)=>:crease])
    @test_throws ArgumentError confirmed_intervals(a,[drawing;(true,3)=>:seam])
    @test_throws ArgumentError confirmed_intervals(a,[drawing;(1,3)=>:interior])
    @test_throws ArgumentError confirmed_intervals(a,[drawing;(1,1)=>:crease])
    @test_throws ArgumentError confirmed_intervals(a,nothing)
    @test_throws ArgumentError confirmed_segments(a,drawing)
    whole=[e=>(e==(1,3) ? :seam : :crease) for e in a.panels.edges]
    originals=confirmed_segments(a,whole)
    @test byedge(originals)==Dict(e=>s for (e,s) in byedge(h) if e!=(1,3))
    @test setdiff(Set(originals.edges),Set(fixed.edges))==(z==0 ? Set([seam]) : Set())
    @test isempty(setdiff(Set(fixed.edges),Set(originals.edges)))
    # Complete whole-side masks on the three potentially overlapping bases.
    # A split at a subspan may omit its unselected parents' endpoints.
    bases=[(1,2),(4,5),(7,8)]
    baseids=[only(findall(==(s),a.panels.edges)) for s in bases]
    for bits in 0:7
        m=falses(length(a.panels.edges))
        for k in 1:3
            isodd(bits>>(k-1)) && (m[baseids[k]]=true)
        end
        h1=ray_segments(a,m)
        @test Set(Iterators.flatten(h1.sources))==Set(findall(m))
        @test all(s->issorted(s)&&length(unique(s))==length(s),h1.sources)
        @test all(e->e[1]<e[2],h1.edges)
    end
end

@testset "Drawing labels for exact intervals" begin
    cases=[(-1.,0.,0,false,false),(3.,0.,0,false,false),
           (nextfloat(-3.),0.,0,false,true),(3.,2.0^-40,0,false,false),
           (-1.,0.,-420,true,true),(-1.,0.,420,true,false)]
    for (k,params) in enumerate(cases)
        @testset "Interval case $k" begin
            check_drawing_intervals(params...)
        end
    end
    @testset "No implicit support on a collapsed triangle" begin
        a=MeshAnalysis([(0,0,0),(1,0,0),(2,0,0)],[(1,2,3)])
        @test isempty(confirmed_intervals(a,[(1,2)=>:seam,(2,3)=>:seam]).edges)
        @test_throws ArgumentError confirmed_intervals(a,[(1,2)=>:crease,(2,3)=>:seam])
    end
end

@testset "A drawing can leave independent windows in a long edge" begin
    # The upper face spans eight unit cells. Lower triangles share
    # only their base intervals with it. Drawings must be able to omit
    # arbitrary subsets of these cells without reintroducing them.
    X = [(0.,0.,0.),(8.,0.,0.),(3.,4.,0.)]
    F = [(1,2,3)]
    row = [1]
    for k in 1:7
        push!(X, (Float64(k),0.,0.))
        push!(row,length(X))
    end
    push!(row,2)
    for k in 1:8
        push!(X, (k-0.5,-1.,0.))
        push!(F, (row[k+1],row[k],length(X)))
    end
    a = MeshAnalysis(X,F)
    h = facet_segments(X,F)
    cells = [minmax(row[k],row[k+1]) for k in 1:8]
    byedge = Dict(zip(h.edges,h.sources))
    i = only(findall(==((1,2)),a.panels.edges))
    @test all(e -> length(byedge[e])==2 && i in byedge[e],cells)
    for mask in 0:255
        selected = Set(cells[k] for k in eachindex(cells) if isodd(mask>>(k-1)))
        labels = (reverse(e) => (e in selected ? :crease : :seam) for e in h.edges)
        ans = confirmed_intervals(a,labels)
        @test Set(ans.edges) == selected
        @test ans.sources == [byedge[e] for e in ans.edges]
    end
    @test isempty(confirmed_intervals(a,(e => :seam for e in h.edges)).edges)
end
