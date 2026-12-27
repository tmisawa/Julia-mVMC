# Checks from mVMC 1.5.0 krylov_gevp_solver.c. Apply the same policy to
# the pooled estimator and every leave-one-block-out estimate.
const POWER_GEVP_TOL = 1.0e-10

function power_input_matrices(matrices)
    all(isfinite, matrices) || error("Nonfinite Lanczos moments")
    S, H, Q = eachslice(matrices; dims = 3)
    # S and Q use the upper triangle. H contains separate forward and
    # reverse measurements, so check their disagreement before averaging.
    for A in (S, Q)
        raw_norm = hypot(norm(triu(A)), norm(triu(A, 1)))
        isfinite(raw_norm) && 2 * norm(imag.(diag(A))) <= 0.25 * raw_norm ||
            error("Excessive imaginary Lanczos moment diagonal")
    end
    hnorm = norm(H)
    isfinite(hnorm) && norm(H-H') <= 0.25 * hnorm ||
        error("Excessive anti-Hermitian Lanczos Hamiltonian")
    return Hermitian(S), Hermitian(0.5 * H + 0.5 * H'), Hermitian(Q)
end

function power_residual(S, H, c, energy)
    # Factor out the matrix and energy scales to avoid overflowing the
    # product of norms, or suppressing a residual in very small units.
    sn, hn = norm(S), norm(H)
    scale = max(sn, hn)
    e = abs(energy)
    r = norm((H-energy*S)*c)
    iszero(r) && return 0.0
    if e <= 1
        return (r/scale)/(hn/scale + e*(sn/scale))/norm(c)
    end
    return (r/e/scale)/((hn/scale)/e + sn/scale)/norm(c)
end

function check_power_variance(S, H, Q, c, normalization, energy, second)
    variance = second - energy^2
    isfinite(variance) || error("Nonfinite Lanczos variance")
    variance >= -POWER_GEVP_TOL*max(abs(second), energy^2) && return

    # The relative check alone can fail when contributions to the energy
    # cancel. Bound the error using the absolute quadratic forms before
    # cancellation, including normalization and the square of the energy.
    operations = 16 * length(c)^2 + 16
    gamma = operations*eps()/(1-operations*eps())
    a = abs.(c)
    scale(A) = dot(a, (abs.(A)./normalization)*a)
    s = scale(S)
    if gamma*s < 0.25
        bound = gamma*(scale(Q) + 2 * abs(energy)*scale(H) +
                       (abs(second) + 2 * energy^2)*s)/(1-gamma*s)
        isfinite(bound) && variance >= -bound && return
    end
    error("Negative Lanczos variance in the generalized eigenproblem")
end

function power_solve(matrices)
    S, H, Q = power_input_matrices(matrices)
    diagonal = real.(diag(S))
    all(>(0), diagonal) || error("Nonpositive Lanczos overlap diagonal")
    D = Diagonal(1 ./ sqrt.(diagonal))
    λ, U = LinearAlgebra.LAPACK.syev!('V', 'U', Matrix(D*S*D))
    last(λ) > 0 && first(λ) >= -POWER_GEVP_TOL*last(λ) ||
        error("Indefinite Lanczos overlap")
    keep = findall(>(last(λ)*0x1p-40), λ)
    μ, _ = LinearAlgebra.LAPACK.syev!('V', 'U', Matrix(D*Q*D))
    first(μ) >= -POWER_GEVP_TOL*maximum(abs, μ) ||
        error("Indefinite squared Lanczos Hamiltonian")

    # Whiten in the equilibrated basis. Folding D into B changes the
    # rounding of the relative coefficients when the overlap loses rank.
    B = U[:, keep] ./ transpose(sqrt.(λ[keep]))
    # Use the row-major scalar contraction of krylov_gevp_solver.c.
    # The order controls whether cancelling directions round to zero.
    equilibrated = D*H*D
    rank = length(keep)
    projected = zeros(ComplexF64, rank, rank)
    for j in 1:rank, i in 1:rank, a in axes(S,1), b in axes(S,2)
        projected[i,j] += conj(B[a,i])*equilibrated[a,b]*B[b,j]
    end
    _, V = LinearAlgebra.LAPACK.syev!('V', 'U', 0.5 * projected + 0.5 * projected')
    c = zeros(ComplexF64, size(S,1))
    for i in eachindex(c)
        for j in 1:rank
            c[i] += B[i,j]*V[j,1]
        end
        c[i] *= D.diag[i]
    end
    overlap = dot(c, S*c)
    normalization = real(overlap)
    isfinite(overlap) && normalization > 0 &&
        abs(imag(overlap)) <= 256 * eps()*max(normalization, floatmin()) ||
        error("Invalid Lanczos normalization")
    numerator = dot(c, H*c)
    energy = real(numerator)/normalization
    second = real(dot(c, Q*c))/normalization
    residual = power_residual(S, H, c, energy)
    isfinite(residual) && residual <= POWER_GEVP_TOL ||
        error("Excessive residual in the Lanczos generalized eigenproblem")
    check_power_variance(S, H, Q, c, normalization, energy, second)
    return (; c, second, rank, condition = last(λ)/λ[first(keep)], residual,
            coefficient_energy = numerator/overlap)
end
