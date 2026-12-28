# Cylindrical sides and two measured polar caps. The caps are planes if
# strength == 0. Otherwise the height is r times a piecewise linear
# function of azimuth, with genuine folds along the sampled spokes.
function survey_caps(n,k,strength,skew)
    # Reproducible scalar offsets independent of Julia's default RNG.
    state=45
    jitter()=(state=mod(48271*state,2147483647); 2state/2147483647-1)
    X=[SVector(0.,0.,0.)]
    T=NTuple{3,Int}[]
    last=2k+5
    id(j,i)=1+n*(j-1)+mod(i,n)+1
    for j in 1:last-1,i in 0:n-1
        r=0.57(min(j,last-j,k)/k)^skew
        z=0.24clamp(j-k,0,5)+strength*r*(-1)^i
        f=2(i+0.18jitter())/n
        a=r+0.0095jitter()
        push!(X,SVector(a*cospi(f),a*sinpi(f),z+0.0095jitter()))
    end
    push!(X,SVector(0.,0.,1.2))
    for i in 0:n-1
        push!(T,(1,id(1,i+1),id(1,i)),(length(X),id(last-1,i),id(last-1,i+1)))
        for j in 1:last-2
            a,b,c,d=id(j,i),id(j,i+1),id(j+1,i),id(j+1,i+1)
            iseven(i+j) ? push!(T,(a,b,c),(c,b,d)) : push!(T,(a,b,d),(a,d,c))
        end
    end
    X,T
end

@testset "Measured polar disks and weak angular folds" begin
    n,k=48,5
    X,T=survey_caps(n,k,0.,0.87)
    A=MeshAnalysis(X,T)
    g=only(A.groups)
    @test count(g.varying)==2n*(2k-1)
    R=decide(A,0.041)
    row(i)=i==1 ? 0 : 1+div(i-2,n)
    rim(i,j)=row(i)==row(j) && row(i) in (k,k+5)
    @test all(R.ray[e]==rim(i,j) for (e,(i,j)) in enumerate(R.edges))
    @test all(==(:undecided),R.decision)

    # The individual perturbations exceed the amplitude of the folds.
    # Angular repetition on both ends opposes the flat interpretation.
    X,T=survey_caps(32,4,0.003,1.1)
    B=MeshAnalysis(X,T)
    @test !any(only(B.groups).varying)
end
