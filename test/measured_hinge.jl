@testset "A small change in the slope of oval sections" begin
    # The same station spacing, caps and triangles support a smooth
    # quadratic loft or two patches meeting at the middle station.
    # At the shoulder the outward normal component of the velocity
    # jumps by a nonzero amount around the entire ring.
    function oval(n,amplitude,delta,rotate)
        rng = Xoshiro(691)
        R = random_rotation(rng)
        P = Point[]
        F = NTuple{3,Int}[]
        for k in 0:12
            z = k/6 - 1
            a = 1 + amplitude*(z^2 - .12z) + delta*abs(z)
            b = .59 + amplitude*(.82z - .17z^2) + delta*abs(z)
            for j in 0:n-1
                u = 2pi*j/n + .07sinpi(2j/n)
                push!(P,Point(a*cos(u),b*sin(u),z))
            end
        end
        at(k,j) = 1+k*n+mod(j,n)
        for k in 1:12, j in 0:n-1
            a,b,c,d = at(k-1,j),at(k-1,j+1),at(k,j+1),at(k,j)
            append!(F,rand(rng,Bool) ? ((a,b,c),(a,c,d)) : ((a,b,d),(b,c,d)))
        end
        for k in (0,12)
            push!(P,Point(0.,0.,k/6-1))
            for j in 0:n-1
                push!(F,(at(k,j),at(k,j+1),length(P)))
            end
        end
        if rotate
            P = [R*p .+ 1024 for p in P]
            shuffle!(rng,F)
        end
        return P,F
    end
    for n in (16,30), amplitude in (0.,.21), delta in (0.,1e-5,.015), rotate in (false,true)
        P,F = oval(n,amplitude,delta,rotate)
        a = MeshAnalysis(P,F)
        level = i -> (i-1)÷n
        for w in (.05,7.,80.)
            s = decide(a,w)
            rims = BitVector(level(i)==level(j) && level(i) in (0,12) for (i,j) in s.edges)
            middle = BitVector(level(i)==level(j)==6 for (i,j) in s.edges)
            wanted = rims .| (middle .& !iszero(delta))
            @test count(wanted)==n*(2+!iszero(delta))
            @test s.ray==wanted
            @test !any(==(:seam),s.decision[wanted])
            @test !any(==(:crease),s.decision[.!wanted])
            if delta==1.e-5
                @test all(==(:undecided),s.decision[middle])
            end
        end
    end
end
