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
                    # The first two rows also sample a circular cone.
                    # A transverse point first appears in the third.
                    upper = findall(s.edges) do (u,v)
                        minmax(u,v) in ridge && min(X[u][3],X[v][3])>0.7
                    end
                    @test length(upper)==20
                    @test all(s.ray[upper])
                    @test all(==(:undecided),s.decision[upper])
                    @test length(g.unsupported)==20
                end
            end
        end
    end
end

@testset "A distant sample inside a face does not resolve a tip" begin
    # Triangulate each face as a fan. Every segment of a ridge has
    # an interior site opposite it, even when all such sites are far
    # below the segment. Vary only the station of those sites.
    for n in (8,11), station in (3/8,5/8,7/8), turned in (false,true)
        tip = SVector(.12,-.17,1.13)
        X = [tip]
        F = NTuple{3,Int}[]
        function add!(x)
            push!(X,x)
            return length(X)
        end
        function disk!(center,loop)
            c = add!(center)
            for (u,v) in zip(loop,circshift(loop,-1))
                push!(F,(u,v,c))
            end
        end
        ends = [SVector(.9cospi(2i/n),1.2sinpi(2i/n),0.) for i in 1:n]
        runs = [[1; [add!(tip+j/4*(x-tip)) for j in 1:4]] for x in ends]
        base = Int[]
        for i in 1:n
            j = mod1(i+1,n)
            center = (ends[i]+ends[j])/2
            edge = [last(runs[i]);[add!(ends[i]+k/4*(ends[j]-ends[i])) for k in 1:3]]
            append!(base,edge)
            disk!(tip+station*(center-tip),[runs[i][1:end-1];edge;reverse(runs[j][2:end])])
        end
        disk!(zero(tip),reverse(base))
        if turned
            X = [Float64.(Float32.(SVector(v[3]+2,v[1]-1,v[2]+3))) for v in X]
            F = reverse.(reverse(F))
        end
        a = MeshAnalysis(X,F)
        g = only(a.groups)
        selected = Set(minmax(g.original[i],g.original[j]) for (i,j) in g.profile.base.mesh.edges[collect(g.unsupported)])
        wanted = Set(minmax(run[j],run[j+1]) for run in runs for j in 1:4 if j/4<station)
        @test selected==wanted
        @test length(wanted)==n*floor(Int,4station)
        for w in (.05,.48)
            s = decide(a,w)
            ids = findall(e -> minmax(e...) in wanted,s.edges)
            @test length(ids)==length(wanted)
            @test all(==(:undecided),s.decision[ids])
        end
    end
end
