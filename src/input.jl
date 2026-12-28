# Points and triangles in the usual forms.

"""
    select_edges(points, triangles, wavelength; settings=Settings()) -> CreaseSelection

Estimate a crease or seam label for every edge. Use `decisions(result)` to leave
uncertain edges undecided. A mark records agreement with the local tests and may be wrong.

- `points`: a vector of points with three coordinates each, or a 3 x N matrix. Every real number
  type is accepted and converted to `Float64`.
- `triangles`: a vector of triples of vertex numbers, or a 3 x M matrix. The numbers start at 1. Boolean masks are invalid.
- `wavelength`: in the unit of the points.

The triangles need not share their vertices, and they need not have the same orientation. At a
crease, the outward normals of two smooth walls differ, and a wave is diffracted. Free edges of open
surfaces are creases, too. All coordinates must be finite. Points unused by the triangles retain their
input numbers but have no effect on the geometry. For several wavelengths, use [`Evidence`](@ref)
and [`decide`](@ref).

```julia
points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
triangles = [(1, 3, 2), (1, 2, 4), (2, 3, 4), (1, 4, 3)]
result = select_edges(points, triangles, 0.1)
result.label                                    # six times :crease
result.proven                                   # which pass the local tests
```
"""
function select_edges(points, triangles, wavelength::Real; settings::Settings=Settings())
    wave = check_wavelength(wavelength)
    return decide(Evidence(points, triangles; settings), wave)
end

function Evidence(points, triangles; settings::Settings=Settings())
    check_settings(settings)
    # The original method keeps the first partner at a tied gap.
    # MeshAnalysis uses the direction of both borders to break the tie.
    return collect_evidence(check_mesh(points, triangles)..., settings; prefer_parallel=false)
end

function standard_subnormals()
    get_zero_subnormals() && throw(ArgumentError(
        "these calculations require gradual underflow. Disable flushing of subnormals"))
end

"Points and triangles in the form that the program uses, or an error that says what is wrong."
function check_mesh(points, triangles)
    standard_subnormals()
    x = to_points(points)
    t = to_triangles(triangles)
    isempty(x) && throw(ArgumentError("the mesh has no points"))
    isempty(t) && throw(ArgumentError("the mesh has no triangles"))
    for (i, p) in enumerate(x)
        all(isfinite, p) || throw(ArgumentError("point $i has a coordinate that is not finite: $(Tuple(p))"))
    end
    for (i, q) in enumerate(t), v in q
        1 <= v <= length(x) ||
            throw(ArgumentError("triangle $i refers to vertex $v, but the vertices have the numbers 1 to $(length(x))"))
    end
    return x, t
end

# A Rational{BigInt} converted via BigFloat can lose an entire mesh
# side at low precision. Even high fixed precision can double-round
# a quotient just above or below a binary midpoint. Round the exact
# quotient once on the binary64 grid, including subnormals.
input_float(x::Real) = Float64(x)
function input_float(x::Rational)
    iszero(x) && return 0.0
    neg = x < 0
    n = abs(BigInt(numerator(x)))
    d = BigInt(denominator(x))
    iszero(d) && return (neg ? -Inf : Inf)
    e = ndigits(n,base=2)-ndigits(d,base=2)
    e > 1024 && return (neg ? -Inf : Inf)
    e < -1075 && return (neg ? -0.0 : 0.0)
    # floor(log2(n/d)) is e or e-1.
    if e >= 0 ? n < (d << e) : (n << -e) < d
        e -= 1
    end
    e > 1023 && return (neg ? -Inf : Inf)
    step = max(e-52,-1074)
    if step >= 0
        d <<= step
    else
        n <<= -step
    end
    q,r = divrem(n,d)
    twice = r << 1
    if twice > d || (twice == d && isodd(q))
        q += 1
    end
    # q is at most 2^53, so both the conversion and scaling are
    # exact unless a carry into the next binade overflows.
    y = ldexp(Float64(q),step)
    return neg ? -y : y
end

function check_wavelength(wavelength::Real)
    standard_subnormals()
    wavelength isa Bool && throw(ArgumentError("a Boolean flag is not a wavelength"))
    wave = input_float(wavelength)
    isfinite(wave) && wave > 0 ||
        throw(ArgumentError("the wavelength must be positive and finite, got $wavelength"))
    return wave
end

function to_points(points::AbstractMatrix)
    size(points, 1) == 3 ||
        throw(ArgumentError("a matrix of points needs 3 rows, got $(size(points, 1)) x $(size(points, 2))"))
    return to_points(eachcol(points))
end
function to_points(points)
    return Vec3[to_point(i, p) for (i, p) in enumerate(points)]
end
function to_point(i, p)
    applicable(length, p) || throw(ArgumentError("point $i needs 3 coordinates"))
    length(p) == 3 || throw(ArgumentError("point $i has $(length(p)) coordinates instead of 3"))
    a, b, c = p
    all(x -> x isa Real, (a,b,c)) || throw(ArgumentError("point $i has a coordinate that is no real number"))
    return Vec3(input_float(a), input_float(b), input_float(c))
end

function to_triangles(triangles::AbstractMatrix)
    size(triangles, 1) == 3 ||
        throw(ArgumentError("a matrix of triangles needs 3 rows, got $(size(triangles, 1)) x $(size(triangles, 2))"))
    return to_triangles(eachcol(triangles))
end
function to_triangles(triangles)
    return Triangle[to_triangle(i, t) for (i, t) in enumerate(triangles)]
end
function to_triangle(i, t)
    applicable(length, t) || throw(ArgumentError("triangle $i needs 3 corners"))
    length(t) == 3 || throw(ArgumentError("triangle $i has $(length(t)) corners instead of 3"))
    # Validate the same values that we convert. A generator need not
    # return the same values on a second traversal.
    a, b, c = t
    for v in (a,b,c)
        v isa Bool && throw(ArgumentError("triangle $i has a Boolean vertex number"))
        v isa Integer || throw(ArgumentError("triangle $i has a vertex number that is no integer"))
        typemin(Int) <= v <= typemax(Int) ||
            throw(ArgumentError("triangle $i refers to vertex $v, outside the supported index range"))
    end
    return (Int(a), Int(b), Int(c))
end
