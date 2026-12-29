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

@testset "A measured fold below the assumed export error" begin
    # Two strips meeting along x=0 at an angle 2atan(abs(h)).
    # A second patch can cross an attached triangle below y=0.
    # The attachment shares only one endpoint with the fold.
    function short_wall(n,m,h,attached)
        xx = n==2 ? [-.83,0.,1.12] : [-1.84,-.61,0.,.68,1.47]
        yy = m==1 ? [0.,.83] : [0.,.421,.88,1.28]
        X = [Point(x,y,h*abs(x)) for y in yy for x in xx]
        F = NTuple{3,Int}[]
        for j in 0:m-1, i in 1:n
            a = (n+1)*j+i
            b,c,d = a+1,a+n+1,a+n+2
            append!(F,isodd(i) ? ((a,b,d),(a,d,c)) : ((a,b,c),(b,d,c)))
        end
        u = n÷2+1
        if attached
            k = length(X)
            append!(X,Point[(.5,-1,0),(-.5,-1,0),(0,-.25,-.25),(0,-.25,.25),(0,-.75,.25)])
            push!(F,(u,k+1,k+2),(k+3,k+4,k+5))
        end
        return X,F,[(u+j*(n+1),u+(j+1)*(n+1)) for j in 0:m-1]
    end

    # Swap winding and rotate about an oblique axis. The six decimal
    # orders between the small and large units should not set a turn.
    rotate(x) = (2dot(Point(1,2,2),x)/9)*Point(1,2,2)-x
    for n in (2,4), m in (1,3), attached in (false,true)
        for h in (0.,0x1p-29,-0x1p-24,0x1p-24,0x1p-19,0x1p-16,.01,.41)
            X,F,line = short_wall(n,m,h,attached)
            for unit in (1.,.001,1000.)
                Y = unit==1 ? X : [unit*(rotate(x)+Point(-2.,4.,3.)) for x in X]
                G = unit==1 ? F : reverse.(reverse(F))
                A = MeshAnalysis(Y,G)
                idx = Dict(minmax(edge...)=>e for (e,edge) in enumerate(A.panels.edges))
                targets = [idx[edge] for edge in line]
                @test A.crossed[first(targets)]==attached
                @test all(i -> isapprox(A.panels.turn[i],2atan(abs(h));atol=1e-13),targets)
                for w in (.001,.1,.5,3.,10.,100.)
                    s = decide(A,w*unit)
                    if h==0
                        @test !any(s.ray[targets])
                        @test all(i->s.decision[i]!=:crease,targets)
                        unit==1 && @test s.decision[first(targets)]==:seam
                    else
                        @test all(i->s.decision[i]!=:seam,targets)
                        if abs(h)<=0x1p-24
                            @test all(i->s.decision[i]==:undecided,targets)
                            @test !any(s.ray[targets])
                        elseif h==.41 && w<=.1
                            @test all(s.ray[targets])
                        end
                    end
                end
            end
        end
    end
end

@testset "Can the original triangles lie in one plane?" begin
    # Translate an axis tetrahedron by (s,s,s). The minimum range of
    # a projection with sum(abs,n)==1 is N*eps(s)/3. Two rounding
    # radii span 32 spacings, so N==96 is an exact point of contact.
    for k in (-1074,-800,-16,0,47,1023), N in (31,32,33,95,96,97,128)
        s = ldexp(1.,k)
        t = s+N*eps(s)
        a,b,c,d = Point(s,s,s),Point(t,s,s),Point(s,t,s),Point(s,s,t)
        @test MC.outside_flat_boxes(a,b,c,d)==(N>96)
        @test MC.outside_flat_boxes(c,d,b,a)==(N>96)
        @test MC.separate_copies(a,b,c,b,a,d)==(N>96)
        # Two extra points inside the same tetrahedron preserve its
        # projection range. Integer steps avoid overflow in b+c.
        mid = s+(N÷2)*eps(s)
        u,v = Point(mid,s,s),Point(s,mid,s)
        @test MC.separate_copies(a,b,c,u,v,d)==(N>96)
        @test MC.separate_copies(v,u,d,a,b,c)==(N>96)
    end
    for h in (0.,0x1p-1074,0x1p-1069,0x1p-1068,0x1p-60,0x1p-44,0x1p-42)
        a,b,c,d = Point(0,0,0),Point(0,1,0),Point(1,0,h),Point(-1,0,h)
        @test MC.outside_flat_boxes(a,b,c,d)==(h>32nextfloat(0.))
    end

    # A fold with a small measured height can have a turn smaller
    # than roundoff in the test for crossings. Check both signs and
    # two windings. The hinge has no ray at these wavelengths.
    for h in (0.,0x1p-60,0x1p-46,0x1p-44,0x1p-43,0x1p-42), sign in (-1,1)
        X = Point[(x,y,sign*h*abs(x)) for y in (0.,.83) for x in (-.83,0.,1.12)]
        F = [(1,2,5),(1,5,4),(2,3,5),(3,6,5)]
        for G in (F,reverse.(reverse(F)))
            A = MeshAnalysis(X,G)
            i = only(findall(==((2,5)),A.panels.edges))
            @test A.panels.kind[i]==(h==0 ? :seam : :crease)
            for w in (.001,.1,1.,100.)
                s = decide(A,w)
                @test !s.ray[i]
                @test s.decision[i]==(h==0 ? :seam : :undecided)
            end
        end
    end

    # A vertex in another face nearly coincides with corner 1.
    # Reflecting the fold can change the chosen representative to
    # vertex 7. The input face at the hinge still uses vertex 1.
    for h in (0.,0x1p-43,0x1p-42,0x1p-41), sign in (-1,1)
        X = Point[(-1,0,sign*h),(0,0,0),(1/64,0,0),(-1,1,0),
                  (0,1,0),(1/64,1,0),(-1,0,0)]
        for opposite in (1,7)
            F = [(1,2,5),(opposite,5,4),(2,3,5),(3,6,5)]
            A = MeshAnalysis(X,F)
            i = only(findall(==((2,5)),A.panels.edges))
            @test A.panels.kind[i]==(h==0 ? :seam : :crease)
            for w in (.001,.1,1.,100.)
                s = decide(A,w)
                @test !s.ray[i]
                @test s.decision[i]==(h==0 ? :seam : :undecided)
            end
        end
    end
end
