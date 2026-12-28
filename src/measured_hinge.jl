# A smooth approximation within the position allowance can hide a
# coherent small change in slope. Compare the quadratic with and
# without a hinge twice. The second comparison omits the nominated
# ring itself. A displaced ring alone cannot supply both improvements.
# Work in normalized height and keep the original tests for separation
# and orientation. A closer fit can change only the ray hypothesis.
function measured_hinge(E, rows, tol, unit)
    r = length(rows.z)
    r >= 8 || return nothing
    n = length(first(rows.rings))
    Y = Matrix{Float64}(undef,r,3n)
    for (l,ring) in enumerate(rows.rings), (i,v) in enumerate(ring)
        Y[l,3i-2:3i] .= E.mesh.points[v]
    end
    s = (rows.z .- rows.z[1])/(rows.z[end]-rows.z[1])
    A = hcat(ones(r),s,s.^2)
    floor = max(128eps(E.size),4unit)
    signal = loft_residual(A*(A\Y)-Y)
    4floor < signal <= tol || return nothing
    model = loft_hinge(s,Y,signal/4)
    isnothing(model) && return nothing
    k,C = model
    k > 0 || return nothing
    L = hcat(A,max.(0.,s .- s[k]))
    noise = max(floor,loft_residual(L*C-Y))
    # The last coefficient is the velocity jump. If each position
    # changes by at most noise, its change is bounded by noise times
    # the one-norm of the corresponding row of the pseudoinverse.
    unit_jump = [0.,0.,0.,1.]
    err = noise*sum(abs,L'\unit_jump)
    use = (1:r) .!= k
    B,Z = L[use,:],Y[use,:]
    sv = svdvals(B)
    sv[end] > 1e-4sv[1] || return nothing
    H = B\Z
    residual = max(floor,loft_residual(B*H-Z))
    Q = A[use,:]
    4residual < loft_residual(Q*(Q\Z)-Z) || return nothing
    other = residual*sum(abs,B'\unit_jump)
    change = loft_residual(C[4:4,:]-H[4:4,:])
    change <= err+other || return nothing
    bound = max(err,change+other)
    loft_residual(C[4:4,:]) > bound || return nothing
    separated_chords(s,C,k,tol) || return nothing
    oriented_loft(s,C,k,rows.axis,tol) || return nothing
    simple_loft(s,C,k,rows.axis,tol) || return nothing
    return (; k, left=C[2,:]+2s[k]*C[3,:], jump=C[4,:], bound)
end
