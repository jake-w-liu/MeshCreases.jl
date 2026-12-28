# A complete elliptic section cannot have a change of tangent
# confined to a few isolated chords. At fixed height a normal velocity
# discontinuity is an analytic function of the angle. Unless identically
# zero it is nonzero on part of every open arc.
struct OvalShell
    angle::Float64
    votes::Vector{Vector{Tuple{Int,Float64}}}
end

# Detect an isolated displaced section by omitting its entire ring.
# A single-cell rib or groove gives the same observations. Keep all
# physical labels open, with the smoother law as the ray hypothesis.
function isolated_section(s,Z,R,taper,tol,noise)
    A = dome_design(s,nothing)
    B = A[2:end-1,:].*taper
    function deviations(A,Y)
        Q = Matrix(qr(A).Q)
        D = Y-A*(A\Y)
        # Leave-one-out residual from the diagonal of the projector.
        return [norm(y)/(1-sum(abs2,q)) for (y,q) in zip(eachrow(D),eachrow(Q))]
    end
    discrepancy = max.(deviations(A,Z)[2:end-1],deviations(B,R))
    k = argmax(discrepancy)
    3<=k<=length(taper)-2 && discrepancy[k]>8max(tol,noise) || return false
    keep = (1:length(taper)) .!= k
    levels = (1:length(s)) .!= k+1
    fit = dome_fit(s[levels],Z[levels,:],R[keep,:],taper[keep],nothing)
    return !isnothing(fit) && fit.level<=4noise && dome_regular(fit.b,nothing,tol)
end

function ring_choices!(turn,E,labels,n)
    b = E.mesh
    votes = [Tuple{Int,Float64}[] for _ in 1:n]
    # Restrict voting to one-to-one chains. A fragmented input
    # side could otherwise count several times at a station.
    seen = falses(length(b.edges))
    input = falses(length(E.edges))
    for (i,e) in E.parts
        (seen[e] || input[i]) && return nothing
        seen[e] = input[i] = true
        v,w = b.edges[e]
        if labels[v]==labels[w] && labels[v]>0
            push!(votes[labels[v]],(i,norm(b.points[v]-b.points[w])))
        end
    end
    all(seen) && all(group -> length(group)>=9,votes) || return nothing
    for (e,(v,w)) in enumerate(b.edges)
        turn[e] = labels[v]==labels[w] ? UNCERTAIN_TURN : SLIDING_TURN
    end
    return OvalShell(0.,votes)
end

function agree_on_ring!(proposal,absent,votes)
    for ring in votes
        vote = sum(proposal[i] ? w : -w for (i,w) in ring)
        size = sum(last,ring)
        for (i,_) in ring
            proposal[i] = vote > TIE*size
            absent[i] = !proposal[i]
        end
    end
    return
end
