# Piecewise ray choices on regular, partially matching borders. The
# first list contains exposed pieces, the second contains folds whose
# contribution follows the original ray estimate. Flat joins have no
# entry in either list.
struct RimPieces
    exposed::Vector{NTuple{2,Int}}
    folds::Vector{NTuple{2,Int}}
end
RimPieces() = RimPieces(NTuple{2,Int}[], NTuple{2,Int}[])

# On a common line, collect intervals in order of their first endpoint.
# A regular join has at most two incident borders on any open piece.
# Exclude an entire connected overlap if there is a third face, a
# same-side overlap, a degenerate face or an internal panel edge.
function partial_borders(X, F, panels, valid, support, reason)
    result = Dict{Int,RimPieces}()
    (count(==(:boundary),support) >= 2 || any(==(:boundary),panels.kind)) || return result
    other = zeros(Int,length(support))
    for (j,sides) in enumerate(panels.sides)
        for k in 1:3
            i = sides[k]
            iszero(i) && continue
            support[i] === :boundary || panels.kind[i] === :boundary || continue
            if !valid[j]
                panels.kind[i] === :boundary || continue
                a,b,c = F[j]
                resolves_height(X[a],X[b],X[c],256eps()) || continue
            end
            other[i] = F[j][next_side(next_side(k))]
        end
    end

    # Index only open edges. Most meshes have no candidate overlaps.
    lines = Dict{NTuple{6,BigInt},Vector{Int}}()
    for i in eachindex(other)
        iszero(other[i]) && continue
        a,b = panels.edges[i]
        push!(get!(Vector{Int}, lines, facet_line(X[a],X[b])),i)
    end
    function ends(i,k)
        a,b = panels.edges[i]
        X[a][k] < X[b][k] ? (a,b) : (b,a)
    end
    function overlap(line, ids)
        length(ids)>1 || return false
        k = findfirst(!iszero,line)
        sort!(ids; by=i -> X[first(ends(i,k))][k]+0.)
        right = -Inf
        for i in ids
            a,b = ends(i,k)
            X[a][k] < right && return true
            right = X[b][k]
        end
        return false
    end
    filter!(p -> overlap(p...),lines)
    isempty(lines) && return result

    for (i,(a,b)) in enumerate(panels.edges)
        iszero(other[i]) || continue
        ids = get(lines,facet_line(X[a],X[b]),nothing)
        isnothing(ids) || push!(ids,i)
    end
    for (line,ids) in lines
        k = findfirst(!iszero,line)
        # At a common vertex process departures and arrivals together.
        events = Tuple{Int,Int}[]
        for i in ids
            a,b = ends(i,k)
            push!(events,(a,i),(b,-i))
        end
        sort!(events;by=p -> (X[first(p)][k]+0.,last(p)))
        active = Set{Int}()
        plan = Dict{Int,RimPieces}()
        regular = true
        joined = false
        prior = 0
        for (v,e) in events
            if prior != v && !isempty(active) && regular
                edge = minmax(prior,v)
                if length(active)==1
                    push!(plan[only(active)].exposed,edge)
                elseif length(active)==2
                    i,j = active
                    kind = panel_kind(X[prior],X[v],X[other[i]],X[other[j]])
                    joined = true
                    if kind === :crease
                        push!(plan[i].folds,edge)
                        push!(plan[j].folds,edge)
                    elseif kind !== :seam
                        regular = false
                    end
                else
                    regular = false
                end
            end
            prior = v
            if e>0
                push!(active,e)
                regular &= !iszero(other[e])
                plan[e] = RimPieces()
            else
                delete!(active,-e)
                if isempty(active)
                    if regular && joined
                        for (i,pieces) in plan
                            reason[i] === :none && (reason[i] = :joint)
                            result[i] = pieces
                        end
                    end
                    empty!(plan)
                    regular = true
                    joined = false
                end
            end
        end
    end
    return result
end
