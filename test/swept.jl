# The generating meridian is a straight line followed by a circular
# or elliptical arc. At z=0 the outgoing derivative is zero, so the
# jump is exactly atan(delta). Test both diagonally divided cells and
# four triangles that meet at a sample of the curved wall.
function swept_wall(around, centers, stretch, delta)
    b,seen = Body(),Dict{Point,Int}()
    function point(t,a)
        z = t<=0 ? t : stretch*sin(t)
        r = t<=0 ? .68+delta*t : cos(t)-.32
        around==0 && return Point(r,a,z)
        return Point(r*cospi(a),r*sinpi(a),z)
    end
    n=around==0 ? 4 : around
    for k=0:n-1, i=-6:5
        s,t=i/8,(i+1)/8
        u,v=2k/n,(2k+2)/n
        x,y,z,w=point(s,u),point(s,v),point(t,v),point(t,u)
        if centers
            o=point((s+t)/2,(u+v)/2)
            for (a,c) in ((x,y),(y,z),(z,w),(w,x))
                triangle!(b,seen,i<0 ? 1 : 2,a,c,o)
            end
        else
            triangle!(b,seen,i<0 ? 1 : 2,x,y,w)
            triangle!(b,seen,i<0 ? 1 : 2,w,y,z)
        end
    end
    delta==0 && push!(b.smooth,(1,2))
    return b
end

@testset "Profiles of swept walls" begin
    rng=Xoshiro(292183)
    for n in (0,19,40), centers in (false,true), stretch in (1.,1.45), delta in (0.,.024,-.19)
        b=swept_wall(n,centers,stretch,delta)
        truth=true_creases(b)
        U=random_rotation(rng)
        a=MeshAnalysis([U*x.+2. for x in b.points],b.triangles)
        g=only(a.groups)
        s=decide(a,.05)
        wanted=BitVector(truth[minmax(e...)] for e in s.edges)
        @test s.ray == wanted
        @test all(i -> s.decision[i] === :undecided ||
                     (s.decision[i] === :crease)==wanted[i], eachindex(s.edges))
        @test count(>(0),g.sections) == (iszero(delta) ? 0 : iszero(n) ? 4 : n)
        @test all(theta -> !(theta>0) || abs(theta-abs(atan(delta))) < 1e-5,g.sections)
    end
end

@testset "Repeated vertices and measurement resolution" begin
    b=box((1.,1.25,.75),4)
    U=random_rotation(Xoshiro(937))
    X=[Point(Float32.(U*x)) for x in b.points]
    g=only(MeshAnalysis(X,b.triangles).groups)
    @test g.profile.base.resolution >= eps(Float32)/4
    @test count(analyze_edges(X,b.triangles,.2).ray) == 48

    # Rounded copies on every face. Keep the reported input sides even
    # when they can be paired consistently in the physical shell.
    rng = Xoshiro(19)
    loose,faces,source=facet_soup(b,rng;change=p -> p+2eps()*Point(randn(rng,3)))
    a=MeshAnalysis(loose,faces)
    s=decide(a,.3)
    truth=true_creases(b)
    @test count(==(:boundary),s.kind) > 9length(faces)÷4
    @test count(==(:seam),s.decision) > length(faces)
    @test all(i -> s.ray[i] == truth[minmax(source[s.edges[i][1]],source[s.edges[i][2]])],
              eachindex(s.edges))
end
