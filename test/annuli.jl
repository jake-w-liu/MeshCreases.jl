@testset "Meridians of annular parts" begin
    function turned(P,runs,n; skew=0.,T=Float64,shift=0.,scale=1.,seed=328)
        rng = Xoshiro(seed)
        U = random_rotation(rng)
        X = NTuple{3,T}[]
        F = NTuple{3,Int}[]
        corners = Set{Int}()
        for (k,a) in enumerate(P)
            b = P[mod1(k+1,length(P))]
            push!(corners,length(X)÷n)
            for j in 0:runs[k]-1
                t = j/runs[k]
                r,z = (1-t).*a .+ t.*b
                for l in 0:n-1
                    u = 2pi*l/n + skew*sinpi(2l/n)
                    push!(X,Tuple(T.(scale*(U*Point(r*cos(u),r*sin(u),z)) .+ shift)))
                end
            end
        end
        m = sum(runs)
        index(k,h) = mod(k,m)*n+mod(h,n)+1
        for i in 0:m-1, j in 0:n-1
            a,b,c,d = index(i,j),index(i+1,j),index(i+1,j+1),index(i,j+1)
            append!(F,rand(rng,Bool) ? ((a,b,d),(b,c,d)) : ((a,b,c),(a,c,d)))
        end
        shuffle!(rng,F)
        return X,F,corners
    end
    profiles = (
        [(.35,-.32),(.91,-.32),(.91,.25),(.35,.25)],
        [(.45,-.25),(1.,-.25),(1.,.24),(.78,.24),(.72,.18),(.51,.18),(.45,.12)],
        [(.35,-.22),(.81,-.22),(.88,-.18),(.88,.20),(.78,.20),(.78,.07),
         (.60,.07),(.58,.15),(.39,.15),(.35,.11)]
    )
    for P in profiles, n in (13,23), steps in (1,2,4)
        runs = [isone(steps) ? 1 : iseven(k) ? steps : steps-1 for k in eachindex(P)]
        scale = n==13 ? 0.004 : 1.e5
        X,F,rims = turned(P,runs,n;skew=n==13 ? .37 : 0., scale,
                          shift=n==13 ? 9000. : scale, T=n==13 ? Float64 : Float32)
        a = MeshAnalysis(X,F)
        g = only(a.groups)
        @test all(isfinite,g.sections)
        level = i -> (i-1)÷n
        for w in (.05,16.,256.)
            s = decide(a,w*scale)
            target = BitVector(level(i)==level(j) && level(i) in rims for (i,j) in s.edges)
            @test count(target) == length(P)*n
            @test s.ray == target
            @test !any(==(:seam),s.decision[target])
            @test !any(==(:crease),s.decision[.!target])
            # A single chord can also sample a smooth blend.
            bevels = Set(h for (h,k) in g.profile.base.parts if g.sections[k]==MC.ANNULAR_BEVEL)
            @test all(f ∉ bevels || s.decision[e]==:undecided for (e,f) in g.mapping)
        end
    end
    # A rounded section has no axial and radial runs.
    circle = [Point(cospi(i/8),sinpi(i/8),0) for i in 1:16]
    @test isnothing(MC.annular_corners(circle,1e-6))
end
