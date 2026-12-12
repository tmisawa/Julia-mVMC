# For v c†_a c_b c†_c c_d, differentiate the two Wick contractions
# G_ab G_cd - G_ad G_cb, then apply the InterAll ordering correction.
function hamiltonian!(H, model, G)
    copyto!(H, model.hopping)
    for term in model.terms
        (; a, b, c, d, value, ordered) = term
        if ordered && a == b == c == d
            H[a,a] += value # n_a² = n_a
            continue
        end
        H[a,b] += value * G[c,d]
        H[c,d] += value * G[a,b]
        H[a,d] -= value * G[c,b]
        H[c,b] -= value * G[a,d]
        ordered && b == c && (H[a,d] += value)
    end
    return H
end

function total_energy(model, eigvals, G)
    correction = 0.0
    for term in model.terms
        (; a, b, c, d, value) = term
        correction -= real(value * G[a,b] * G[c,d])
        correction += real(value * G[a,d] * G[c,b])
    end
    return sum(@view eigvals[1:model.occupied]) + correction
end

function diagonalize!(H, context)
    all(isfinite, H) || error("Non-finite Hamiltonian at $context")
    # Use the same complex Hermitian QR solver as ComplexUHF. LAPACK raises
    # on a nonzero INFO, including failure to converge.
    vals, vectors = try
        LAPACK.syev!('V', 'U', H)
    catch err
        err isa LinearAlgebra.LAPACKException || rethrow()
        error("Diagonalization failed at $context (INFO=$(err.info))")
    end
    all(isfinite, vals) && all(isfinite, vectors) || error("Non-finite eigenpair at $context")
    return vals, vectors
end

function solve(model, rng)
    (; n, occupied, mix) = model
    G = copy(model.initial)
    if !model.initialized
        # The upstream SFMT sequence traverses the rows first.
        for i in axes(G,1), j in axes(G,2)
            G[i,j] = 0.01 * (rand(rng)-0.5)
        end
    end
    H = similar(G)
    vectors = similar(G)
    next = similar(G)
    left = Matrix{ComplexF64}(undef, 2n, occupied)
    right = Matrix{ComplexF64}(undef, occupied, 2n)
    open(model.data * "_check.dat", "w") do io
        println(io, "#step,residue,       energy,           # of electrons")
        for step in 0:model.steps-1
            hamiltonian!(H, model, G)
            vals, _ = diagonalize!(copyto!(vectors,H), step)
            # G_ij = <c†_i c_j>, with conjugation on the first index.
            for j in 1:occupied, i in 1:2n
                left[i,j] = conj(vectors[i,j])
                right[j,i] = vectors[i,j]
            end
            mul!(next, left, right)
            energy = total_energy(model, vals, next)
            num = real(tr(next))
            residual = 0.0
            for i in eachindex(G)
                residual += abs2(G[i]-next[i])
                G[i] = (1-mix)*G[i] + mix*next[i]
            end
            residual = sqrt(residual)/(2n*n)
            isfinite(energy) && isfinite(residual) || error("Non-finite UHF result at step $step")
            @printf(io, " %d  %.12f %.12f %f\n", step, residual, energy, num)
            converged = residual < model.eps
            if converged || step == model.steps-1
                return (; step, converged, energy, residual, num, H, G, vals, vectors)
            end
        end
    end
end
