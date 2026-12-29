"""
    Settings(; tolerance=1/32, crease_part=1/2, ...)

Settings of the method. The defaults follow from the derivation, and a user should have a reason to
change them. Two of them depend on the purpose:

- `tolerance`: the distance tolerance between candidate surfaces in
  wavelengths. The default `1/32` corresponds to a two-way path change of `1/16` wavelength,
  or `pi/8` radians of phase. This gives no bound on the field error.
- `crease_part`: where a mark is withheld, an edge counts as a crease if the walls beside it leave more
  than this part of its turn unexplained.
"""
Base.@kwdef struct Settings
    tolerance::Float64 = 1 / 32
    crease_part::Float64 = 1 / 2
    # Assumptions on smooth walls and creases
    # A smooth wall turns by less than this angle from one facet to the next. A bar with six sides is no round bar.
    steepest_turn::Float64 = pi / 3
    # A wall is straight if it bends by at most this part of the turn of an edge beside it.
    straight::Float64 = 0.05
    # An excess of so many times its error counts as a crease, even if it is a smaller part of the turn.
    certain::Float64 = 20.0
    # A wall that is so many times farther away from the one facet than from the other belongs to the latter alone.
    uneven::Float64 = 4.0
    # Two effects that cancel each other to within this part are taken for the absence of both.
    accident::Float64 = 0.05
    # Most rounds in the search for the simplest body.
    passes::Int = 8
    # Size of the neighborhoods
    # Facets of the largest view over both sides. The two others have a third and seven twelfths of them.
    view_facets::Int = 48
    # Most facets in the search for the first row. Regular meshes need four to eight.
    first_row_limit::Int = 64
    # Weight of distances along the edge, so that the facets reach deep behind it.
    lateral::Float64 = 2.0
    # Cosine of the angle up to which one edge continues another.
    alignment::Float64 = 0.7
    # Accuracy
    # A first row shows the curvature across the edge if its readings are amplified less than this.
    first_row_gain::Float64 = 3.0
    # Part of the turn that the first row need not show.
    missing_part::Float64 = 0.1
    # Errors in units of the misfit that shows them.
    misfits::Float64 = 2.0
    # Error of a median in units of the median deviation. For normal errors, six are four standard deviations.
    spreads::Float64 = 6.0
end

function check_settings(s::Settings)
    for name in fieldnames(Settings)
        isfinite(getfield(s, name)) || throw(ArgumentError("$name must be finite"))
    end
    for name in (:tolerance, :certain, :uneven, :passes, :first_row_limit, :lateral, :first_row_gain)
        getfield(s, name) > 0 || throw(ArgumentError("$name must be positive"))
    end
    for name in (:crease_part, :straight, :accident, :missing_part)
        0 <= getfield(s, name) <= 1 || throw(ArgumentError("$name must be in [0, 1]"))
    end
    0 < s.steepest_turn <= pi || throw(ArgumentError("steepest_turn must be in (0, pi]"))
    -1 <= s.alignment <= 1 || throw(ArgumentError("alignment must be in [-1, 1]"))
    s.view_facets >= 3 || throw(ArgumentError("view_facets must provide three nonempty views"))
    s.misfits >= 0 && s.spreads >= 0 || throw(ArgumentError("misfits and spreads must be nonnegative"))
    return nothing
end

# Every limit whose wrong side would give a wrong proof is used with this allowance of 10% on the
# safe side.
const ALLOWANCE = 1.1
# Part of a facet below which a distance can be an accident of the mesh.
const SMALL_PART = 0.05ALLOWANCE
# Two facets lie in one plane only if the rounding of the numbers is below this part of the weakest crease that
# matters. A crease can cancel the bend of a wall by accident, but hardly to within a ten-thousandth.
const ONE_PLANE = 1e-4
# Two turns are similar if they differ by less than this factor.
const SIMILAR = 3.0
# Smaller differences are not used for a choice, so that the numbering of vertices and facets cannot
# matter.
const TIE = 1e-9
# In radians. The projected core test uses the equivalent squared
# sine bound for normals, evaluated on integer coordinates.
const ARM_ROUNDOFF = 0x1p-42
