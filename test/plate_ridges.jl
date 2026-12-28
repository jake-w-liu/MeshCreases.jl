@testset "Repeated planar interfaces in a taper" begin
    # Near the apex the first two rows have samples on the outer
    # rails only. Farther down, each face acquires interior samples.
    function taper(n, wall)
        X = [(0.,0.,1.08)]
        F = NTuple{3,Int}[]
        ridge = Set{Tuple{Int,Int}}()
        point(t) = (cospi(2t/n),sinpi(2t/n),0.)
        tip = first(X)
        below = [[1] for _ in 1:n]
        for k in 1:7
            r = k/7
            m = wall==:rails ? 1 : cld(3k,7)
            current = [Int[] for _ in 1:n]
            for i in 1:n, j in 0:m-1
                a,b = point(i-1),point(i)
                v = wall==:round ? point(i-1+j/m) : a .+ (j/m).*(b.-a)
                push!(X, tip .+ r.*(v.-tip))
                push!(current[i],length(X))
            end
            for i in 1:n
                A,B = below[i],current[i]
                push!(B,first(current[mod1(i+1,n)]))
                push!(ridge,minmax(first(A),first(B)))
                u = v = 1
                while u<length(A) || v<length(B)
                    if u<length(A) && (v==length(B) || (2u-1)*m <= (2v-1)*(length(A)-1))
                        push!(F,(A[u],B[v],A[u+1]))
                        u += 1
                    else
                        push!(F,(A[u],B[v],B[v+1]))
                        v += 1
                    end
                end
            end
            below = current
        end
        push!(X,(0.,0.,0.))
        for row in below, (u,v) in zip(row,row[2:end])
            push!(F,(length(X),v,u))
            push!(ridge,minmax(u,v))
        end
        return X,F,ridge
    end
    for wall in (:panels,:rails,:round)
        X,F,ridge = taper(10,wall)
        # A circular cone also passes through every sample in :rails.
        for moved in (false,true)
            shift((x,y,z)) = Float64.(Float32.((2x+2y-z+4, -2x+y-2z, -x+2y+2z-3)))
            Y,T = moved ? (shift.(X),reverse.(reverse(F))) : (X,F)
            a = MeshAnalysis(Y,T)
            g = only(a.groups)
            votes = abs.(g.exterior) .== MC.PLATE_RIDGE
            @test any(votes) == (wall==:panels)
            if wall==:panels
                for w in (.075,1.2)
                    s = decide(a,moved ? 3w : w)
                    @test all(i -> s.ray[i]==(minmax(s.edges[i]...) in ridge),eachindex(s.ray))
                    @test any(i -> s.ray[i] && s.decision[i]===:undecided,eachindex(s.ray))
                end
            end
        end
    end
end
