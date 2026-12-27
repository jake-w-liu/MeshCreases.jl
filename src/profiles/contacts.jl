# A shared internal wall can appear twice with arbitrary winding. Pairing
# faces by their orientation alone can change the ray list if a face flips.
# Only suppress rays when the single faces form a closed convex exterior
# and the doubled ones lie strictly inside it except at a smooth junction.
function internal_wall(E)
    n = length(E.edges)
    degree = zeros(UInt8, n)
    for sides in E.sides_of_input, e in sides
        e != 0 && degree[e] < 4 || return Int[]
        degree[e] += 1
    end
    4 in degree && all(d -> d == 2 || d == 4, degree) || return Int[]

    faces = Dict{NTuple{3,Int},Int}()
    for sides in E.sides_of_input
        key = Tuple(sort(SVector(sides)))
        faces[key] = get(faces, key, 0)+1
    end
    any(==(2), values(faces)) && maximum(values(faces)) == 2 || return Int[]

    # A face is identified by its input side numbers, even if the joining
    # step discarded a copy. Recover the opposite corner across each side.
    skin = fill((0, 0), n)
    wall = zeros(Int, n)
    X = E.mesh.points
    nv = length(X)
    on_skin, on_wall = falses(nv), falses(nv)
    shell_parent = collect(1:nv)
    wall_parent = collect(1:nv)
    tol = max(256eps(E.size), 8MC.rounding_error(MC.used_points(E)))
    middle = V[]
    for (sides, copies) in faces
        target = copies == 1 ? on_skin : on_wall
        for i in 1:3
            e = sides[i]
            a, b = E.edges[e]
            c, d = E.edges[sides[mod1(i+1, 3)]]
            v = c == a || c == b ? d : c
            (a != b && v != a && v != b &&
                (c in (a, b) || d in (a, b)) &&
                v in E.edges[sides[mod1(i+2, 3)]]) || return Int[]
            target[a] = target[b] = true
            if copies == 1
                j, k = skin[e]
                k == 0 || return Int[]
                skin[e] = j == 0 ? (v, 0) : (j, v)
                MC.unite!(shell_parent, a, b)
            else
                MC.unite!(wall_parent, a, b)
                height = norm(cross(normalize(X[b]-X[a]), X[v]-X[a]))
                height > tol || return Int[]
                wall[e] += 1
                i == 1 && push!(middle, (X[a]+X[b]+X[v])/3)
            end
        end
    end
    rim = findall(==(1), wall)
    isempty(rim) && return Int[]
    any(on_skin) || return Int[]
    for (parent, active) in ((shell_parent, on_skin), (wall_parent, on_wall))
        root = MC.find_root(parent, findfirst(active))
        all(i -> MC.find_root(parent, i) == root, findall(active)) || return Int[]
    end
    # Euler characteristic of the exterior, with 2 faces per 3 edges.
    count(on_skin)-count(==(1), values(faces))÷2 == 2 || return Int[]
    # Only an edge of the contact boundary may coincide with the skin.
    border = zeros(Int, nv)
    for e in rim, i in E.edges[e]
        border[i] += 1
    end
    for i in eachindex(on_wall)
        on_wall[i] || continue
        if on_skin[i]
            border[i] == 2 || return Int[]
        else
            push!(middle, X[i])
        end
    end
    center = sum(X[i] for i in eachindex(X) if on_skin[i])/count(on_skin)
    planes = Set{Tuple{V,Float64}}()
    for e in 1:n
        a, b = E.edges[e]
        u, v = skin[e]
        if wall[e] == 2
            u == 0 || return Int[]
            push!(middle, (X[a]+X[b])/2)
            continue
        end
        v != 0 || return Int[]
        # Both incident triangles must face out after coherent orientation.
        along = normalize(X[b]-X[a])
        normal(j) = cross(along, X[j]-X[a])
        N, M = normal(u), normal(v)
        min(norm(N), norm(M)) > tol || return Int[]
        N, M = normalize(N), normalize(M)
        p, q = dot(N, X[a]-center), dot(M, X[a]-center)
        min(abs(p), abs(q)) > tol && signbit(p) != signbit(q) || return Int[]
        if wall[e] == 1
            max(abs(dot(N, X[v]-X[a])), abs(dot(M, X[u]-X[a]))) <= tol || return Int[]
        end
        push!(planes, (sign(p)*N, abs(p)))
        push!(planes, (sign(q)*M, abs(q)))
    end
    # Verify the actual support inequalities. An exterior duplicate, an
    # exposed fold and an internal sheet too near the skin fail closed.
    for (N, h) in planes
        all(i -> !on_skin[i] || dot(N, X[i]-center) <= h+tol, eachindex(X)) || return Int[]
        all(x -> dot(N, x-center) < h-tol, middle) || return Int[]
    end
    return findall(>(0), wall)
end
