# Fixed-number BackFlow with general or antiparallel orbitals. Keep the accepted state in
# sorted Fock order. Neither rejected probes nor a materialized Slater table
# (which may belong to a different configuration) modify the reference.
mutable struct BFUpdates{K,P}
    pair::P
    check::Union{Nothing,BFUpdateCheck}
    force_pf::Bool
    force_sample_pf::Bool
    force_inverse::Bool
    permute_labels::Bool
    anchor::Union{Nothing,K}
    retry_inverse::Union{Nothing,K}
    regular::Bool
    path::Symbol
    accepted::Int
    kfull::Int
    reference::Vector{Int}
    labels::Vector{Int}
    trial::Vector{Int}
    positions::Vector{Int}
    order::Vector{Int}
    permutation::Vector{Int}
    affected::Vector{Int}
    pf::Vector{ComplexF64}
    candidate::Vector{ComplexF64}
    inverse::Array{ComplexF64,3}
    original::Matrix{ComplexF64}
    columns::Array{ComplexF64,3}
    update::Array{ComplexF64,3}
    small::Array{ComplexF64,3}
    factor::Matrix{ComplexF64}
    pivots::Vector{Int}
    work::Matrix{ComplexF64}
end

function BFUpdates(::Type{K}, n, nq, L, kfull, check=nothing, opts=nothing;
                   pair=nothing) where {K}
    k = min(n-1, kfull-1)
    # The antiparallel path needs only the selected columns. The general
    # path also maintains a small skew update and its inverse workspace.
    m = pair === nothing ? n : 0
    h = pair === nothing ? k : 0
    return BFUpdates{K,typeof(pair)}(
        pair,
        check, opts !== nothing && opts.force_pf, opts !== nothing && opts.force_sample_pf,
        opts !== nothing && opts.force_inverse,
        opts !== nothing && opts.permute_labels,
        nothing, nothing, false, :none, 0, kfull, zeros(Int, 2L), zeros(Int, n), zeros(Int, n),
        zeros(Int, 2L), zeros(Int, n), zeros(Int, n), sizehint!(Int[], n),
        zeros(ComplexF64, nq), zeros(ComplexF64, nq), zeros(ComplexF64, n, n, nq),
        zeros(ComplexF64, m, m), zeros(ComplexF64, n, k, nq), zeros(ComplexF64, m, 2h, nq),
        zeros(ComplexF64, 2h, 2h, nq), zeros(ComplexF64, 2h, 2h), zeros(Int, 2h),
        zeros(ComplexF64, m, 2h),
    )
end

function bf_fsz_kfull(ctx)
    raw = get(ENV, "MVMC_BF_FSZ_PF_UPDATE_KFULL", "")
    m = match(r"^\s*\+?([0-9]+)", raw)
    k = m === nothing ? nothing : tryparse(Int, m[1])
    return bcast_scalar(ctx, k !== nothing && 1 <= k <= 32 ? k : 32)
end

# A generic LU inverse has a small symmetric part. Remove it before the
# skew update, where large intermediates could amplify it. Reject skew
# errors above the C solver's 1e-9 relative limit before projecting.
function bf_skew!(A, profile=nothing)
    norm2 = 1.0
    skew2 = 0.0
    for j in axes(A,2)
        skew2 = max(skew2, 4abs2(A[j,j]))
        A[j,j] = 0
        for i in 1:j-1
            x, y = A[i,j], A[j,i]
            norm2 = max(norm2, abs2(x), abs2(y))
            skew2 = max(skew2, abs2(x+y))
            A[i,j] = 0.5*(x-y)
            A[j,i] = -A[i,j]
        end
    end
    if profile !== nothing && profile.counters && isfinite(norm2) && isfinite(skew2)
        profile.checks[2] = max(profile.checks[2], sqrt(skew2/norm2))
    end
    return isfinite(norm2) && skew2 <= 1e-18*norm2
end

function bf_anchor!(u, cache, mask, L)
    if u.anchor != mask || u.accepted > L
        n = length(u.labels)
        cfg = gc_config!(cache, mask)
        bf_slater!(cache, cfg, n, L)
        if u.retry_inverse !== nothing
            u.retry_inverse == mask && bf_materialize!(cache.backflow.timer.profile, 6)
            u.retry_inverse = nothing
        end
        copyto!(u.labels, 1, cfg.ele_idx, 1, n)
        copyto!(u.reference, cfg.ele_num)
        u.regular = true
        for q in eachindex(u.pf)
            u.pf[q], ok = gc_component!(cache, u.labels, n, q, u)
            if !ok || iszero(u.pf[q]) || !bf_skew!(view(u.inverse, :, :, q))
                u.regular = false
                break
            end
        end
        if u.pair !== nothing && u.regular
            bf_pair_load!(u.pair.reference, cache.slater, u.labels, L, 1)
        end
        u.accepted = 0
        u.anchor = mask
    end
    return u.regular
end

# Match insertions to the holes in the old list of electron labels. Return
# the sign for restoring sorted order, preserving the permutation for commit.
function bf_trial_order!(u, basis, cfg, L)
    empty!(u.affected)
    num = cfg.ele_num
    for r in eachindex(u.labels)
        u.positions[cfg.ele_idx[r]+1] = r
    end
    next = 1
    for r in eachindex(u.labels)
        a = u.labels[r]
        if iszero(num[a+1])
            while !iszero(u.reference[cfg.ele_idx[next]+1])
                next += 1
            end
            a = cfg.ele_idx[next]
            next += 1
            push!(u.affected, r)
        else
            s, i = divrem(a, L)
            if bf_endpoint_changed(basis, u.reference, num, i+1, s, L)
                push!(u.affected, r)
            end
        end
        u.trial[r] = a
        u.order[r] = u.positions[a+1]
    end
    return fock_order_sign!(copyto!(u.permutation, u.order), length(u.labels))
end

# Keep W = [BV-E BE] and M for the inverse update on acceptance.
function bf_pf_ratio!(u, q, inverse=u.inverse)
    k = length(u.affected)
    B = view(inverse, :, :, q)
    V = view(u.columns, :, 1:k, q)
    W = view(u.update, :, 1:2k, q)
    X = view(W, :, 1:k)
    M = view(u.small, 1:2k, 1:2k, q)
    F = view(u.factor, 1:2k, 1:2k)
    ratio = skew_column_ratio!(B, V, X, M, F, u.pivots, u.affected)
    for (j, r) in enumerate(u.affected)
        X[r,j] -= 1
        for i in axes(B,1)
            W[i,k+j] = B[i,r]
        end
    end
    return ratio
end

@inline function bf_trial_entry(basis, L, a, b, q, anti)
    if anti
        # Only the up/down block is supplied. The lower block is its
        # negative transpose, including for complex orbital parameters.
        if a < L
            return b < L ? 0.0im : bf_pair(basis, L, a, b, q; down_first = true)
        end
        return b < L ? -bf_pair(basis, L, b, a, q; down_first = true) : 0.0im
    end
    return a == b ? 0.0im : bf_pair(basis, L, a, b, q) - bf_pair(basis, L, b, a, q)
end

# Generate only the selected columns. The channel cache tracks changes
# separately, so a later full evaluation includes all pending rows.
function bf_trial_columns!(u, cache, L)
    basis = cache.backflow
    ctimer_start!(basis.timer, 91)
    # The ordering permutation is complete. Reuse the position map to
    # look up the selected column of an endpoint, or zero if unchanged.
    fill!(u.positions, 0)
    for (j, r) in enumerate(u.affected)
        u.positions[u.trial[r]+1] = j
    end
    bf_prepare_rows!(basis, cache.config.ele_num, L, length(u.pf), cache.anti; columns=u.positions)
    ctimer_stop!(basis.timer, 91)
    ctimer_start!(basis.timer, 92)
    for q in eachindex(u.pf), (j, r) in enumerate(u.affected)
        a = u.trial[r]
        for i in eachindex(u.trial)
            b = u.trial[i]
            prior = u.positions[b+1]
            u.columns[i,j,q] = 0 < prior < j ? -u.columns[r,prior,q] :
                bf_trial_entry(basis, L, a, b, q, cache.anti)
        end
    end
    ctimer_stop!(basis.timer, 92)
    return nothing
end

function bf_try_pf!(u, cache, parity, old_pf=u.pf, inverse=u.inverse)
    envelope = 0.0
    psi = zero(ComplexF64)
    weights = gc_weights(cache)
    for q in eachindex(weights)
        pf = parity * bf_pf_ratio!(u, q, inverse) * old_pf[q]
        isfinite(pf) && !iszero(pf) || return nothing
        u.candidate[q] = pf
        term = weights[q] * pf
        psi += term
        envelope += abs(term)
    end
    # Rebuild if cancellation between projections costs more than four
    # bits. A good inverse residual alone cannot bound this amplification.
    isfinite(psi) && abs(psi) > envelope/16 || return nothing
    return psi
end

function bf_staged_pf!(u, cache, parity, L)
    bf_trial_columns!(u, cache, L)
    timer = cache.backflow.timer
    ctimer_start!(timer, 61)
    psi = if u.pair !== nothing
        bf_pair_trial!(u.pair, u, only(gc_weights(cache)))
    elseif u.check !== nothing && u.check.options.explicit_pf
        bf_explicit_pf!(u, cache, parity)
    else
        bf_try_pf!(u, cache, parity)
    end
    ctimer_stop!(timer, 61)
    return psi
end

function bf_low_rank!(u, cache, current, proposed, L, force_pf, two_move=false)
    u.path = :direct
    n = length(u.labels)
    multi = two_move && u.check.options.multi_move && !u.check.probed_multi
    if (u.kfull == 1 && !multi) || count_ones(proposed) != n || gc_projected_zero(cache, proposed, n)
        return nothing
    end
    if !bf_anchor!(u, cache, current, L)
        u.path = :fallback
        return nothing
    end
    cfg = gc_config!(cache, proposed)
    parity = bf_trial_order!(u, cache.backflow, cfg, L)
    multi && bf_check_multi_move!(u.check, u, current, proposed, L)
    k = length(u.affected)
    0 < k < min(n, u.kfull) || return nothing
    if u.pair === nothing && u.check !== nothing
        opts = u.check.options
        (opts.pf_arguments || opts.column_arguments) && bf_check_pf_arguments!(u.check, u)
    end
    psi = if two_move && u.check.options.c2_buffer
        bf_check_column_buffer!(u.check, cache) do
            bf_staged_pf!(u, cache, parity, L)
        end
    else
        bf_staged_pf!(u, cache, parity, L)
    end
    if !cache.anti && u.check !== nothing
        bf_check_fsz_trial!(u.check, u, current, proposed, psi, force_pf, cache.backflow.timer.profile)
    end
    if psi === nothing || force_pf
        # A forced Pfaffian retry leaves a valid set of columns and small
        # factors. The accepted inverse can still use its own checked update.
        u.path = psi !== nothing && !cache.anti ? :pf_retry : :fallback
        return nothing
    end
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    proj = log_proj_val(cfg.ele_proj_cnt, cache.data)
    isfinite(proj) || error("Nonfinite BackFlow projection")
    u.path = :optimized
    return psi, proj
end

function bf_trial!(u, cache, current, proposed; sampling=false)
    L = cache.data.modpara.nsite
    force_pf = sampling ? u.force_sample_pf : u.force_pf
    two_move = !sampling && !cache.anti && u.check !== nothing &&
               count_ones(xor(current, proposed)) == 4
    state_check = two_move && u.check.options.c2_state
    state_check && bf_check_snapshot!(u.check, u, cache, current, false)
    value = bf_low_rank!(u, cache, current, proposed, L, force_pf, two_move)
    profile = cache.backflow.timer.profile
    if bf_profile_enabled(profile) && !cache.anti
        stats = profile.sampling ? profile.sample : profile.green
        bf_profile_fsz!(stats, cache.backflow, current, proposed, L)
        id = u.path === :optimized ? 1 : u.path === :direct ? 2 : 3
        profile.paths[profile.sampling ? id : id+3] += 1
        # A hit in the full-amplitude cache needs no candidate matrix.
        if value === nothing && !haskey(cache.amplitudes, proposed) &&
           !gc_projected_zero(cache, proposed, count_ones(proposed))
            bf_materialize!(profile, profile.sampling ? id+2 : id-1)
        end
    end
    result = value === nothing ? gc_amplitude!(cache, proposed) : value
    state_check && bf_check_reject!(u.check, u, current)
    return result
end

# Woodbury in the old label order. Verify the new columns before storing
# the inverse in sorted order. A failed check invalidates the whole anchor.
function bf_commit_component!(u, q, B=view(u.inverse, :, :, q), profile=nothing)
    k = length(u.affected)
    n = length(u.labels)
    W = view(u.update, :, 1:2k, q)
    M = view(u.small, 1:2k, 1:2k, q)
    tmp = view(u.work, :, 1:2k)
    V = view(u.columns, :, 1:k, q)
    check = profile !== nothing && profile.gemm
    check && bf_check_staged_products!(profile, B, V, W, M, u.affected)
    start = bf_inv_start(profile)
    ok = gc_inverse!(M, u.factor)
    start = bf_inv_stop!(profile, 4, start)
    ok || return false
    mul!(tmp, W, M)
    C = copyto!(u.original, B)
    mul!(C, tmp, transpose(W), 1.0, 1.0)
    if check
        bf_check_gemm!(profile, tmp, W, M)
        bf_check_gemm!(profile, C, tmp, transpose(W), B)
    end
    start = bf_inv_stop!(profile, 5, start)
    collect_checks = profile !== nothing && profile.counters
    check_start = collect_checks ? time_ns() : UInt64(0)
    ok = bf_skew!(C, profile)
    start = bf_inv_stop!(profile, 6, start)
    if !ok
        collect_checks && (profile.checks[1] += (time_ns()-check_start)*1e-9)
        return false
    end
    residual = view(tmp, :, 1:k)
    mul!(residual, C, V)
    check && bf_check_gemm!(profile, residual, C, V)
    for j in 1:k
        residual[u.affected[j],j] -= 1
    end
    # Cap the absolute residual on changed rows as in pfupdate_fsz.c.
    # Use a tighter roundoff budget for short columns to limit drift
    # across successive accepted moves before a full refresh.
    defect = maximum(abs, residual)
    if collect_checks
        profile.checks[1] += (time_ns()-check_start)*1e-9
        isfinite(defect) && (profile.checks[3] = max(profile.checks[3], defect))
    end
    ok = defect <= min(1e-9, 4096eps(Float64)*n)
    start = bf_inv_stop!(profile, 7, start)
    ok || return false
    for j in 1:n, i in 1:n
        B[u.order[i],u.order[j]] = C[i,j]
    end
    bf_inv_stop!(profile, 9, start)
    return true
end

function bf_commit!(u, profile=nothing)
    u.pair === nothing || return bf_pair_accept!(u.pair, u)
    profile !== nothing && profile.gemm && (profile.calls += 1)
    if u.check !== nothing
        opts = u.check.options
        opts.inverse_arguments && bf_check_inv_arguments!(u.check, u)
        opts.explicit_inverse && return all(q -> bf_explicit_inverse!(u, q, profile), eachindex(u.pf))
    end
    return all(q -> bf_commit_component!(u, q, view(u.inverse, :, :, q), profile), eachindex(u.pf))
end

function bf_accept!(u, cache, proposed)
    timer = cache.backflow.timer
    ctimer_start!(timer, 63)
    profile = timer.profile === nothing ? nothing : timer.profile.inverse
    staged = u.path === :optimized || u.path === :pf_retry
    if !staged || u.force_inverse || !bf_commit!(u, profile)
        u.anchor = nothing
        # A failed inverse is rebuilt lazily at the next use of this mask.
        if staged && !cache.anti && bf_profile_enabled(timer.profile)
            u.retry_inverse = proposed
        end
        id = u.path === :direct ? 8 : 9
    else
        id = 7
        copyto!(u.pf, u.candidate)
        copyto!(u.reference, cache.config.ele_num)
        copyto!(u.labels, 1, cache.config.ele_idx, 1, length(u.labels))
        u.accepted += 1
        u.anchor = proposed
        if !cache.anti && u.check !== nothing && u.check.options.check_inverse
            bf_check_fsz_inverse!(u.check, u, proposed, timer.profile)
        end
    end
    ctimer_stop!(timer, 63)
    bf_profile_enabled(timer.profile) && !cache.anti && (timer.profile.paths[id] += 1)
    u.path = :none
    return nothing
end
