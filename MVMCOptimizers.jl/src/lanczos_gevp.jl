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
    λ, U = eigen(Hermitian(D*S*D))
    last(λ) > 0 && first(λ) >= -POWER_GEVP_TOL*last(λ) ||
        error("Indefinite Lanczos overlap")
    keep = findall(>(last(λ)*0x1p-40), λ)
    μ = eigvals(Hermitian(D*Q*D))
    first(μ) >= -POWER_GEVP_TOL*maximum(abs, μ) ||
        error("Indefinite squared Lanczos Hamiltonian")

    # Whiten in the equilibrated basis. Folding D into B changes the
    # rounding of the relative coefficients when the overlap loses rank.
    B = U[:, keep] ./ transpose(sqrt.(λ[keep]))
    projected = B'*(D*H*D)*B
    V = eigen(Hermitian(0.5 * projected + 0.5 * projected')).vectors
    c = D*(B*V[:, 1])
    overlap = dot(c, S*c)
    normalization = real(overlap)
    isfinite(overlap) && normalization > 0 &&
        abs(imag(overlap)) <= 256 * eps()*max(normalization, floatmin()) ||
        error("Invalid Lanczos normalization")
    energy = real(dot(c, H*c))/normalization
    second = real(dot(c, Q*c))/normalization
    residual = power_residual(S, H, c, energy)
    isfinite(residual) && residual <= POWER_GEVP_TOL ||
        error("Excessive residual in the Lanczos generalized eigenproblem")
    check_power_variance(S, H, Q, c, normalization, energy, second)
    return (; c, second, rank = length(keep), condition = last(λ)/λ[first(keep)], residual)
end
