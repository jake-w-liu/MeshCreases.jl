module RidgeGapTests

using MeshCreases, StaticArrays, Random, Test
const P=SVector{3,Float64}
const T=NTuple{3,Int}
const MC=MeshCreases
function inspect_faces()
    v=[P(0,0,0),P(1,0,0),P(0,1,0),P(0,0,1)]
    f=T[(1,3,2),(1,2,4),(1,4,3),(2,3,4)]
    s=MeshAnalysis(v,f)
    members=BitSet(eachindex(s.panels.edges))
    @test all(i->MC.closed_ridge_fan(s,members,i),1:4)
    j=first(members)
    @test !MC.closed_ridge_fan(s,setdiff(members,[j]),s.panels.edges[j][1])
    # Same vertex, two individually closed solid tetrahedra.
    v2=vcat(v,[-p for p in v[2:end]])
    f2=vcat(f,[map(k->k==1 ? 1 : k+3,reverse(t)) for t in f])
    u=MeshAnalysis(v2,f2)
    @test !MC.closed_ridge_fan(u,BitSet(eachindex(u.panels.edges)),1)
    @test mesh_issues(v2,f2).disconnected_vertices==[1]
    v3=vcat(v,[P(.5,0,0)])
    f3=T[(1,3,2),(1,5,4),(5,2,4),(1,4,3),(2,3,4)]
    b=MeshAnalysis(v3,f3)
    @test !MC.closed_ridge_fan(b,BitSet(eachindex(b.panels.edges)),1)
    @test !MC.closed_ridge_fan(b,BitSet(eachindex(b.panels.edges)),2)
end

# A saddle panel with a two-degree central fold. Keep the position
# and the diagonals fixed. Quantize coordinates after the rotation.
function rounded_saddle()
    R = SMatrix{3,3,Float64}(
         .2636491667477602, -.0735277164914416, -.9618122435178116,
         .3857848663270572, -.9058396042360015,  .17499899517019624,
        -.8841148985206766, -.4171909470555635, -.210457976585958)
    o = P(.3278595181571189, -.23439850083106356, .1289938491471347)
    rng = Xoshiro(1057)
    jitter() = .33 * (2rand(rng) - 1)
    X = P[]
    for i in -8:8, j in -8:8
        # The left patch was shuffled before generating the right one.
        if (i,j) == (1,-8)
            for _ in 1:152
                rand(rng)
            end
        end
        free = 0 < abs(i) < 8 && abs(j) < 8
        x = (i + (free ? jitter() : 0))/8
        y = (j + (free ? jitter() : 0))/8
        z = (x*y + (x^2-y^2)/4)/2 + tan(pi/180)*abs(x)
        push!(X, (2 .* round.(Int, 7812.5 .* (R*P(x,y,z)+o))) ./ 15625)
    end
    # Each bit specifies which diagonal to use in one cell.
    diag = (0xe3b5,0x3cc5,0xc67d,0x1e0e,0x019c,0xe516,0xbcf2,0x27c4,
            0x25ef,0xa601,0xaab2,0x13bc,0xd3c1,0x69fb,0x6b6b,0x1d20)
    F = T[]
    for i in 0:15, j in 0:15
        a = 17i+j+1
        b,c,d = a+17,a+18,a+1
        append!(F, isodd(diag[i+1] >> j) ?
                ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
    end
    return X,F
end

@testset "One weak side between two resolved ridge segments" begin
    X,F = rounded_saddle()
    @test X[150:151]==[P(.612096,-.78016,.248704),P(.679424,-.88448,.275072)]
    original = Dict()
    for k in 1:6
        rng = Xoshiro(7500+k)
        ids = k==6 ? collect(Iterators.flatten(reverse.(reverse(F)))) :
              k==2 ? randperm(rng,length(X)) : collect(eachindex(X))
        Y = [k==3 ? P(-x[1],x[2],x[3]) : k==4 ? 8x : x for x in X[ids]]
        rev = k==2 ? invperm(ids) : Int[]
        G = k==6 ? T[(i,i+1,i+2) for i in 1:3:length(Y)] :
            k==2 ? [map(j->rev[j],tri) for tri in shuffle(rng,F)] :
            k==5 ? reverse.(F) : F
        m = MeshAnalysis(Y,G)
        for w in (0.01,0.1,0.56,1.)
            z = decide(m,k==4 ? 8w : w)
            rec = Dict(minmax(ids[u],ids[v])=>(z.ray[j],z.decision[j],z.reason[j])
                       for (j,(u,v)) in enumerate(z.edges))
            target = rec[(150,151)]
            @test target[1]==(w<=0.1)
            @test target[2]==:undecided
            @test length(rec)==800
            if k==1
                original[w]=rec
                if w==0.1
                    # The only physical edges are the free boundary
                    # and the sixteen sides along the middle of the panel.
                    @test all(enumerate(z.edges)) do (i,(a,b))
                        z.ray[i]==(z.kind[i]==:boundary || (137<=a<=153 && 137<=b<=153))
                    end
                end
            else
                @test rec==original[w]
            end
        end
    end
end

@testset "Disconnected fans and hanging sides" begin
    inspect_faces()
end

end
