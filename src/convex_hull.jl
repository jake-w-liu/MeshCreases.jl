# A triangular convex hull of the stored samples. Exact integer coordinates
# are in a common binary unit. Positive signed distance means visible.
const ChordPoint = SVector{3,BigInt}

struct ChordFace
    vertices::Triangle
    normal::ChordPoint
    offset::BigInt
    outside::Vector{Int}
end

function chord_face(X, v)
    a, b, c = X[v[1]], X[v[2]], X[v[3]]
    n = cross(b-a, c-a)
    iszero(n) && error("zero-area convex hull face")
    return ChordFace(v, n, dot(n,a), Int[])
end
chord_side(f, p) = dot(f.normal,p) - f.offset
chord_pairs(v) = ((v[1],v[2]), (v[2],v[3]), (v[3],v[1]))

# Pad lower-dimensional data with independent apex points. The original
# hull is a face of this iterated pyramid. No added site can be a witness.
function chord_simplex!(X)
    a = 1
    b = argmax(i -> sum(abs2, X[i]-X[a]), eachindex(X))
    u = X[b]-X[a]
    unit(j) = ChordPoint(ntuple(k -> BigInt(k == j), 3))
    c = argmax(i -> sum(abs2, cross(u,X[i]-X[a])), eachindex(X))
    if iszero(cross(u,X[c]-X[a]))
        push!(X, X[a]+unit(argmin(abs.(u))))
        c = length(X)
    end
    normal = cross(u,X[c]-X[a])
    d = argmax(i -> abs(dot(normal, X[i]-X[a])), eachindex(X))
    if iszero(dot(normal,X[d]-X[a]))
        push!(X, X[a]+unit(argmax(abs.(normal))))
        d = length(X)
    end
    return (a,b,c,d)
end

# Each outside point needs one visible face. Removing the visible patch
# exposes the horizon, with the orientation of each removed triangle.
function chord_hull!(X)
    simplex = chord_simplex!(X)
    faces = Dict{Int,ChordFace}()
    across = Dict{NTuple{2,Int},Int}()
    pending = Int[]
    serial = 0
    function attach(face)
        serial += 1
        faces[serial] = face
        for e in chord_pairs(face.vertices)
            haskey(across,e) && error("inconsistent hull orientation")
            across[e] = serial
        end
        return serial
    end
    function assign(points, ids)
        for v in points
            for i in ids
                face = faces[i]
                chord_side(face,X[v]) > 0 || continue
                isempty(face.outside) && push!(pending,i)
                push!(face.outside,v)
                break
            end
        end
    end

    for k in 1:4
        i,j,l = (simplex[h] for h in 1:4 if h != k)
        f = chord_face(X,(i,j,l))
        attach(chord_side(f,X[simplex[k]]) > 0 ? chord_face(X,(j,i,l)) : f)
    end
    assign(eachindex(X), 1:4)
    while !isempty(pending)
        start = pop!(pending)
        haskey(faces,start) || continue
        first = faces[start]
        apex = argmax(i -> chord_side(first,X[i]), first.outside)
        stack = [start]
        visible = Set(stack)
        rim = NTuple{2,Int}[]
        while !isempty(stack)
            f = faces[pop!(stack)]
            for (a,b) in chord_pairs(f.vertices)
                next = across[(b,a)]
                next in visible && continue
                if chord_side(faces[next],X[apex]) > 0
                    push!(stack,next)
                    push!(visible,next)
                else
                    push!(rim,(a,b))
                end
            end
        end
        orphans = Int[]
        for k in visible
            f = pop!(faces,k)
            append!(orphans,f.outside)
            for edge in chord_pairs(f.vertices)
                delete!(across,edge)
            end
        end
        # A point formerly above a removed facet can only remain outside
        # above a new facet. Otherwise it is in the cone from the apex
        # through the old hull, before its first crossing of that facet.
        added = [attach(chord_face(X,(a,b,apex))) for (a,b) in rim]
        assign(orphans,added)
    end
    return collect(values(faces))
end

# Coalesce the triangles of each plane, including collinear subdivisions.
function chord_plane(f)
    n = f.normal
    g = gcd(n[1],n[2],n[3])
    return (div(n[1],g),div(n[2],g),div(n[3],g),div(f.offset,g))
end

function chord_contains(X, f, p)
    iszero(chord_side(f,p)) || return false
    for (i,j) in chord_pairs(f.vertices)
        dot(f.normal,cross(X[j]-X[i],p-X[i])) >= 0 || return false
    end
    return true
end

# For each site collect *every* supporting hull facet through it. Sites
# omitted from the triangulation include the decisive interior witnesses.
function chord_incidence(points)
    n = length(points)
    X = integer_coordinates(points)
    faces = chord_hull!(X)
    plane = Dict{NTuple{4,BigInt},Int}()
    ids = [get!(plane,chord_plane(f),length(plane)+1) for f in faces]
    incident = [Int[] for _ in points]
    for (f,id) in zip(faces,ids), v in f.vertices
        v <= n && push!(incident[v],id)
    end
    if any(isempty,incident)
        # Artificial apex points have zero weight in any convex combination
        # giving an original sample, so their box coordinates are immaterial.
        coords = copy(points)
        append!(coords,fill(points[1],length(X)-n))
        boxes = [panel_box(coords,f.vertices,0.0) for f in faces]
        tree = BoxNode[]
        order = collect(eachindex(faces))
        root = split_boxes!(tree,boxes,order,1,length(order))
        stack = Int[]
        for i in eachindex(points)
            isempty(incident[i]) || continue
            p = PanelBox(points[i],points[i])
            push!(stack,root)
            while !isempty(stack)
                node = tree[pop!(stack)]
                overlaps(node.box,p) || continue
                if iszero(node.left)
                    for k in node.lo:node.hi
                        j = order[k]
                        overlaps(boxes[j],p) && chord_contains(X,faces[j],X[i]) &&
                            push!(incident[i],ids[j])
                    end
                else
                    push!(stack,node.left,node.right)
                end
            end
            isempty(incident[i]) && throw(ArgumentError(
                "a sample lies strictly inside the hull or off its faces. Check convexity and exact boundary positions"))
        end
    end
    for a in incident
        unique!(sort!(a))
    end
    return incident, length(plane)
end
