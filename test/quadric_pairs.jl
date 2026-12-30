module QuadricPairTests

using MeshCreases, StaticArrays, LinearAlgebra, Test
const Q = MeshCreases.QuadricPairs
const Point = SVector{3,Float64}
const Face = NTuple{3,Int}

# The two exact graphs differ by a multiple of x-y²/4. The
# intersection is curved even though all coordinates are dyadic.
function strip(jump)
    X = Point[]
    F = Face[]
    for i in -8:8, j in -6:6
        y = j/8 + mod(7j+11i+13i*j,11)/512
        s = i/8 + (i==0 ? 0 : mod(3i*j+i+9j,17)/512)
        x = y*y/4+s
        z = (x*x-3y*y+2x*y)/8+jump*max(s,0.)
        push!(X,Point(x,y,z))
        if i > -8 && j > -6
            d = length(X)
            a,b,c = d-14,d-13,d-1
            if iseven(i+j)
                push!(F,(a,c,b),(b,c,d))
            else
                push!(F,(a,c,d),(a,d,b))
            end
        end
    end
    return X,F
end

function check_sheet(X,F,tol,original=eachindex(X))
    s = quadric_edges(X,F;position_error=tol)
    p = facet_edges(X,F)
    @test s.edges == p.edges && s.sides == p.sides && s.vertex == p.vertex
    @test s.kind == p.kind && isequal(s.turn,p.turn)
    @test count(==(:boundary),s.kind)==56
    @test count(==(:crease),s.decision)==68
    @test count(==(:seam),s.decision)==536
    @test !any(==(:undecided),s.decision)
    @test all(s.exclusive[i] == !(original[i] in 105:117) for i in unique(collect(Iterators.flatten(s.edges))))
    @test all(s.exclusive[i]==s.exclusive[s.vertex[i]] for i in eachindex(X))
    for (k,(i,j)) in enumerate(s.edges)
        folded = original[i] in 105:117 && original[j] in 105:117
        expected = folded || s.kind[k]===:boundary ? :crease : :seam
        @test s.decision[k]===expected
    end
    return s
end

@testset "Two quadric patches" begin
    X,F = strip(1/2)
    check_sheet(X,F,0.)
    check_sheet(first(strip(1/32)),F,2.0^-30)
    shifted = [Point(p[2],-p[3],p[1])+Point(16,-32,8) for p in X]
    check_sheet(shifted,reverse!(reverse.(F)),0.)
    for e in (-950,950)
        check_sheet([ldexp.(p,e) for p in X],F,0.)
    end
    altered = [p+Point(0.,0.,(-1)^i*2.0^-23) for (i,p) in enumerate(X)]
    check_sheet(altered,F,2.0^-23)
    idx = collect(Iterators.flatten(F))
    loose = [(i,i+1,i+2) for i in 1:3:length(idx)]
    s = check_sheet([X[idx]; [Point(1e200,1.,0.)]],loose,0.,[idx;0])
    @test !last(s.exclusive)
    # One regular quadric can vanish twice in a product. A fit
    # through every point cannot rule out a second surface.
    for (A,bound) in ((first(strip(0.)),0.), (X,4.))
        smooth = quadric_edges(A,F;position_error=bound)
        @test !any(smooth.exclusive)
        @test all(((k,d),) -> d == (k===:boundary ? :crease : :undecided),
                  zip(smooth.kind,smooth.decision))
    end
    @testset "Small ambiguous input" begin
        # y² and 2y²+y agree at y=0 and y=-1. Either equation
        # can make the second patch even with exact positions.
        Y = [(0.,0.,0.), (1.,0.,0.), (0.,1.,1.), (0.,-1.,1.)]
        g = quadric_edges(Y,[(1,2,3),(2,1,4)];position_error=0)
        @test count(==(:undecided),g.decision)==1
        @test g.decision[findfirst(==((1,2)),g.edges)]===:undecided
        @test !any(g.exclusive)
    end
    @testset "Conforming incidence and bounds" begin
        pts = [(0,0,0), (2,0,0), (0,1,0), (1,0,0), (1,-1,0)]
        for (v,t) in [
            (pts,[(1,2,3),(4,1,5),(2,4,5)]),
            ([pts...,(3,2,1),(2,4,-1)],[(1,2,3),(3,6,7)]),
            ([pts...,(2,-1,0)],[(1,2,3),(4,5,6)]),
            ([pts...,(0.5,0.25,-1.0),(0.5,0.25,1.0),(2.0,0.25,0.0)],[(1,2,3),(6,7,8)]),
            (pts,[(1,2,4)]), (pts,[(1,1,1)]), (pts,[(1,2,3),(2,1,3)])]
            @test_throws ArgumentError quadric_edges(v,t;position_error=0.)
        end
        fit = quadric_edges(pts,[(1,4,3),(4,2,3),(4,1,5),(2,4,5)];position_error=0)
        @test all((fit.decision .== :crease) .== (fit.kind .== :boundary))
        for bad in (true,-eps(),1//10,Inf,NaN)
            @test_throws ArgumentError quadric_edges(X,F;position_error=bad)
        end
        @test_throws ArgumentError quadric_edges(altered,F;position_error=0.)
        @test_throws ArgumentError Q.coloring(Dict(1=>[2,3],2=>[1,3],3=>[1,2]))
    end
end

function walls(planar)
    X = SVector{3,Float64}[]
    F = NTuple{3,Int}[]
    for i in -6:6, j in -6:6
        y = j/8 + mod(7j+11i+13i*j,11)/512
        s = i/8 + (i==0 ? 0 : mod(3i*j+i+9j,17)/512)
        x = planar ? s : y*y/4+s
        z = .125*max(s,0.)
        push!(X,SVector(x,y,z))
        if i > -6 && j > -6
            d = length(X)
            a,b,c = d-14,d-13,d-1
            push!(F,(a,c,d),(a,d,b))
        end
    end
    return X,F
end
@testset "Known planes" begin
    for planar in (true,false)
        X,F = walls(planar)
        s = quadric_edges(X,F;position_error=0)
        @test all((s.decision .== :undecided) .== (s.kind .!= :boundary))
        for err in (0.,2.0^-25)
            d = quadric_edges(X,F;position_error=err,planar_patches=planar ? 2 : 1)

            @test count(d.exclusive)==156
            @test count(==(:undecided),d.decision)==0
            @test count(==(:boundary),d.kind)==48
            for (k,(i,j)) in enumerate(d.edges)
                ridge = i in 79:91 && j in 79:91
                @test d.decision[k] == (ridge || d.kind[k]===:boundary ? :crease : :seam)
            end
        end
    end
    two = [(0,0,0),(1,0,0),(0,1,0),(0,-1,1)]
    F2 = [(1,2,3),(2,1,4)]
    @test all(==(:crease),quadric_edges(two,F2;position_error=0,planar_patches=2).decision)
    @test count(==(:undecided),quadric_edges(two,F2;position_error=0).decision)==1
    for x in (-1,3,true,1.,typemax(UInt))
        @test_throws ArgumentError quadric_edges(two,F2;position_error=0,planar_patches=x)
    end
end

# Compare with products and derivatives evaluated directly at rational
# coordinates, including simultaneous moves of all three coordinates.
function reference_row(x, powers, axis)
    return map(powers) do e
        axis != 0 && e[axis]==0 && return zero(first(x))
        coeff = axis==0 ? 1 : e[axis]
        coeff*prod(x[j]^(e[j]-(j==axis)) for j in 1:3)
    end
end

@testset "Quadratic position bounds" begin
    G = big(2)^64
    for degree in 2:4
        p = Q.basis(degree)
        @test length(p)==binomial(degree+3,3)
        U = [big(mod(7i^2+3j*j+5i*j,29)-14) for i in eachindex(p), j in 1:4]
        for (x,r) in (((G,-G÷2,big(0)),big(1)), ((G÷11,-G÷7,G÷3),G÷23))
            v,b = Q.row(x,r,p)
            bound = Q.motion(x,r,b,U,vec(sum(abs,U,dims=2)),p)
            for axis in 0:3
                a,h = Q.row(x,r,p,axis)
                @test a == G^4 * reference_row(x .// G,p,axis)
                for d in Iterators.product((-r,0,r),(-r,0,r),(-r,0,r))
                    y = (x .+ d) .// G
                    delta = G^4 * reference_row(y,p,axis) - a
                    @test all(abs.(delta) .<= h)
                    if axis==0
                        @test G*sum(abs,transpose(U)*delta) <= bound
                    end
                end
            end
        end
    end
end

@testset "A tighter surface class can fail on valid quadrics" begin
    X,F = strip(1/2)
    a = quadric_edges(X,F;position_error=eps())
    @test count(==(:crease),a.decision)==68
    for planes in 1:2
        err = try
            quadric_edges(X,F;position_error=eps(),planar_patches=planes)
        catch caught
            caught
        end
        @test err isa ArgumentError
        @test occursin("requested surface model",sprint(showerror,err))
    end
end

@testset "Two planes with exact coordinates" begin
    X = Point[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,1.,0.)]
    F = [(1,2,3),(2,4,3)]
    for z in (0.,nextfloat(0.),-nextfloat(0.),eps(),1.,floatmax())
        X[4]=Point(1.,1.,z)
        for f in (F,reverse.(reverse(F)))
            p = quadric_edges(X,f;position_error=0,planar_patches=2)
            @test p.decision[findfirst(==((2,3)),p.edges)] == (z==0 ? :seam : :crease)
            @test p.exclusive == [z!=0,false,false,z!=0]
            @test count(==(:crease),p.decision)==4+(z!=0)
        end
    end
    X[4] = Point(1.,1.,0.)
    @test :undecided in quadric_edges(X,F;position_error=eps(),planar_patches=2).decision
    append!(X,[Point(2.,0.,1.),Point(2.,1.,2.)])
    @test_throws ArgumentError quadric_edges(X,[F;[(2,5,4),(4,5,6)]];position_error=0,planar_patches=2)
end

@testset "Transfer only complete labels" begin
    X,F = strip(1/2)
    a = quadric_edges(X,F;position_error=0)
    mask = confirmed_mask(MeshAnalysis(X,F),Dict(a.edges .=> a.decision))
    @test mask == (a.decision .== :crease)
    extra = quadric_edges([X;[X[1]]],F;position_error=0)
    @test extra.exclusive[1] && !last(extra.exclusive)
    @test extra.decision == a.decision
    b = quadric_edges(X,F;position_error=4)
    @test_throws ArgumentError confirmed_mask(MeshAnalysis(X,F),Dict(b.edges .=> b.decision))
end

const SG = Q.SampleGroups

@testset "One plane through four position balls" begin
    # A regular tetrahedron requires a slab of width two.
    V = [SVector{3,BigInt}(p) for p in
        ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))]
    for k in (big(3),big(1)<<200)
        P = [k*v + SVector(k,-k,2k) for v in V]
        for order in ((1,2,3,4),(2,3,4,1),(3,1,2,4),(4,3,2,1))
            t = map(i->P[i],order)
            @test SG.separate(t...,k-1)
            @test !SG.separate(t...,k)
            @test !SG.separate(t...,k+1)
        end
        @test !SG.separate(P[1],P[2],P[3],P[2],big(0))
    end
end

@testset "Weighted contraction and displacement" begin
    @test SG.contraction(BigInt[0 12; 3 0],big(10))
    @test !SG.contraction(BigInt[0 20; 5 0],big(10))
    @test !SG.contraction(BigInt[9 2; 3 9],big(10))
    @test !SG.contraction(BigInt[10 0; 0 0],big(10))
    @test SG.QUADRATIC==Q.basis(2)
    G = big(2)^64
    X = [SVector(G÷i, (-1)^i*(G÷(11-i)), G÷(2i)) for i in 1:10]
    B = [big((-1)^(i+j)*(17i-3i*j+7j)) * (G÷7) for i in 1:10,j in 1:10]
    for r in (big(5),5*(G÷31))
        E,denom = SG.error_matrix(X,collect(1:10),B,r)
        @test denom==G^3
        for i in 1:10
            for m in ((0,0,0),(3,-4,0),(-3,0,4),(0,5,0),(-4,0,3),(1,-2,3))
                t = (X[i]+SVector(m)*(r÷5)) .// G
                v = G^2 * reference_row(t,SG.QUADRATIC,0)
                actual = transpose(B)*v
                actual[i] -= denom
                @test all(abs.(actual) .<= E[i,:])
            end
        end
    end
end

@testset "Assignments on displaced surfaces" begin
    for planes in 0:2
        X,F = planes==0 ? strip(1/16) : walls(planes==2)
        ridge = planes==0 ? (105:117) : (79:91)
        tol = 2.0^-10
        Y = [p+Point(0.,0.,(-1)^i*tol) for (i,p) in enumerate(X)]
        classify(y,f) = quadric_edges(y,f;position_error=tol,planar_patches=planes)
        a = classify(Y,F)
        @test count(==(:crease),a.decision)==(planes==0 ? 68 : 60)
        @test !any(==(:undecided),a.decision)
        @test !any(a.exclusive[ridge])
        for (k,(u,v)) in enumerate(a.edges)
            mark = a.kind[k]===:boundary || (u in ridge && v in ridge) ? :crease : :seam
            @test a.decision[k]===mark
        end

        n = length(X)
        other = [map(i -> n+1-i,reverse(f)) for f in reverse(F)]
        b = classify(reverse(Y),other)
        flip((i,j)) = (n+1-j,n+1-i)
        @test Dict(flip.(b.edges) .=> b.decision) == Dict(a.edges .=> a.decision)
        loose = quadric_edges(Y,F;position_error=1.,planar_patches=planes)
        @test all(==(:undecided),loose.decision[loose.kind .!= :boundary])
    end
end

@testset "Every surviving assignment counts" begin
    X = [SVector{3,BigInt}(a,b,0) for a in 0:4 for b in 0:1]
    F = [(1,2,3),(2,3,4),(3,4,5),(4,5,6),(5,6,7),(6,7,8),(7,8,9),(8,9,10)]
    radius = big(1)
    for planes in 0:2
        pair = SG.partitions(X,radius,F,planes,[1])
        expected = planes==1 ? [1,2] : [1]
        @test [only(tags) for (_,_,tags) in pair]==expected
        rest = SG.prune(X,radius,F,planes,collect(1:8),pair)
        @test [tags for (_,_,tags) in rest]==[[k;zeros(Int,7)] for k in expected]
        @test isnothing(SG.partitions(X,radius,F,planes,collect(1:8)))
        @test length(SG.partitions(X,radius,F,planes,collect(1:6)))==(planes==1 ? 64 : 32)
    end
end

# Opposed spherical caps. The faces of largest area cluster around
# the shared rim. Rounding each coordinate moves a vertex by at most
# sqrt(3)/2 of one grid step plus the error in constructing the point.
function caps(n,m,aperture,pitch)
    X = Point[]
    F = Face[]
    for i in 0:n-1
        push!(X,Point(sinpi(aperture)*cospi(2i/n),sinpi(aperture)*sinpi(2i/n),0.))
    end
    for side in (1,-1)
        offset = length(X)
        v(i,k) = k==0 ? 1+mod(i,n) : offset+(k-1)*n+1+(k==m ? 0 : mod(i,n))
        for k in 1:m
            a = aperture*(m-k)/m
            for i in 0:(k==m ? 0 : n-1)
                push!(X,Point(sinpi(a)*cospi(2i/n),sinpi(a)*sinpi(2i/n),
                              side*(cospi(a)-cospi(aperture))))
            end
            for i in 0:n-1
                p,q,r,s = v(i,k-1),v(i+1,k-1),v(i+1,k),v(i,k)
                push!(F,side==1 ? (p,q,s) : (p,s,q))
                k==m || push!(F,side==1 ? (q,r,s) : (q,s,r))
            end
        end
    end
    return [round.(p/pitch)*pitch for p in X],F
end

@testset "Interior samples on opposed rounded caps" begin
    for (n,m,aperture,pitch) in ((18,6,1/6,2.0^-13),(24,8,5/18,2.0^-11),(18,6,1/2,2.0^-13))
        X,F = caps(n,m,aperture,pitch)
        expected(i,j) = aperture==1/2 ? :undecided : max(i,j)<=n ? :crease : :seam
        s = quadric_edges(X,F; position_error=pitch)
        @test length(s.edges)==3n*(2m-1)
        @test !any(==(:boundary),s.kind)
        @test !any(s.exclusive[1:n])
        for (k,(i,j)) in enumerate(s.edges)
            @test s.decision[k]==expected(i,j)
        end
        # An exact change of scale, a change of axes and a triangle
        # soup with reversed winding and storage order.
        ids = collect(Iterators.flatten(reverse.(reverse(F))))
        Y = [8*Point(X[i][2],X[i][3],X[i][1])+Point(31,-7,12) for i in ids]
        G = [(i,i+1,i+2) for i in 1:3:length(Y)]
        alt = quadric_edges(Y,G; position_error=8pitch)
        @test length(alt.edges)==length(s.edges)
        @test all(alt.decision[k]==expected(ids[i],ids[j]) for (k,(i,j)) in enumerate(alt.edges))
        # A very loose bound admits the same smooth interpretation
        # even on the two caps with a genuine change of tangent.
        loose = quadric_edges(X,F; position_error=1.)
        @test all(==(:undecided),loose.decision)
    end
end

end
