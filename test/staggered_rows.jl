@testset "A fold between staggered rows" begin
    # Both branches are parabolic cylinders. One straight generator
    # lies at x = h. A cell center splits each quadrilateral into four
    # triangles without introducing a generator at the center.
    function staggered(m,n,k,t,mode,pose)
        rng = Xoshiro(219464)
        h = k+t
        R = random_rotation(rng)
        X,F = Point[],NTuple{3,Int}[]
        function point(x,y)
            r = x-h
            z = .006r^2 + (mode==:tangent ? 0. : .24)*max(r,0.)-.012max(r,0.)^2
            mode==:extra && (z+=.055max(r-2.35,0.))
            return Point(x+.08y,y,z-.12y)
        end
        index(i,j) = 1+i+(m+1)*j
        for j in 0:n, i in 0:m
            push!(X,point(i,j))
        end
        for j in 1:n, i in 1:m
            middle = point(i-.5,j-.5)
            if mode==:displaced && i==k+1 && j==n
                middle += Point(.0,.0,.0001)
            elseif mode==:chord && i==k+1
                middle = (point(i-1,j-.5)+point(i,j-.5))/2
            end
            push!(X,middle)
            c = length(X)
            a,b = index(i-1,j-1),index(i,j-1)
            u,v = index(i,j),index(i-1,j)
            if mode==:broken && i==m && j==n
                pop!(X)
                push!(F,(a,b,u),(a,u,v))
            else
                push!(F,(a,b,c),(b,u,c),(u,v,c),(v,a,c))
            end
        end
        rails = iszero(t) ? (k,) : (k,k+1)
        ids = collect(eachindex(X))
        if pose
            order = randperm(rng,length(X))
            ids = invperm(order)
            X = [1.e-3*(R*X[i]+Point(4,-11,7)) for i in order]
            F = shuffle!(rng,[(ids[b],ids[a],ids[c]) for (a,b,c) in F])
        end
        expected = Set(minmax(ids[index(rail,j-1)],ids[index(rail,j)]) for rail in rails for j in 1:n)
        return X,F,expected
    end

    # Check the rule in isolation, including vertex and face order.
    # A straight segment to the intervening sample could produce
    # the same data with a real crease on the rail.
    for pose in (false,true), (m,n,k) in ((7,2,3),(13,4,8),(9,10,4))
        for t in (.16,.38,.62,.84)
            X,F,expected = staggered(m,n,k,t,:swept,pose)
            E = Evidence(X,F)
            rail = MC.staggered_edges(E)
            @test Set(minmax(E.mesh.edges[e]...) for e in rail)==expected
        end
        for (mode,t) in ((:swept,0.),(:swept,1.),(:swept,.5),(:tangent,.28),
                          (:displaced,.28),(:extra,.28),(:chord,.28),(:broken,.28))
            X,F,_ = staggered(m,n,k,t,mode,pose)
            @test isempty(MC.staggered_edges(Evidence(X,F)))
        end
    end

    # Keep a resolved crease on a sampled row. With the fold off
    # the row, verify invariance of all physical decisions.
    for t in (0.,.24,.76)
        X,F,expected = staggered(11,5,6,t,:swept,false)
        analysis = MeshAnalysis(X,F)
        g = only(analysis.groups)
        forced = copy(g.staggered)
        @test iszero(t) ? isempty(forced) : length(forced)==length(expected)
        for wave in (.04,.2)
            selected = decide(analysis,wave)
            empty!(g.staggered)
            local_choice = try
                decide(analysis,wave)
            finally
                union!(g.staggered,forced)
            end
            @test selected.decision==local_choice.decision
            @test selected.reason==local_choice.reason
            for i in eachindex(selected.ray)
                pair = minmax(selected.edges[i]...)
                pair in expected || continue
                @test selected.ray[i]==iszero(t)
            end
            changed = findall(selected.ray .!= local_choice.ray)
            @test all(i->selected.decision[i]===:undecided &&
                 minmax(selected.edges[i]...) in expected,changed)
        end
    end
end
