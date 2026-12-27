# The general-orbital SR measurement owns the sampler's column buffers
# between sweeps. Keep the measured Pfaffians and inverses in label order.
struct BFFSZSR
    factor::BFPairFactor{ComplexF64}
    positions::Vector{Int}
    counts::Vector{Int}
    gradient::Vector{ComplexF64}
    partial::Vector{ComplexF64}
    reference::Vector{ComplexF64}
end

function BFFSZSR(cache)
    d, b = cache.data, cache.backflow
    g = zeros(ComplexF64, length(b.params) + length(b.orbitals))
    return BFFSZSR(BFPairFactor(ComplexF64, 2d.modpara.nelec), zeros(Int, 2d.modpara.nsite),
                   similar(cache.config.ele_proj_cnt), g, similar(g), similar(cache.backflow.updates.pf))
end

# CalculateMAll_BF_fsz computes the Pfaffian by partial skew factorization
# and the inverse separately by complex LU. Preserve the full inverse, even
# its small asymmetry, for the two oriented derivative contractions.
function bf_fsz_sr_factor!(work, cache, labels)
    u = cache.backflow.updates
    u.anchor = nothing
    copyto!(u.labels, labels)
    L = cache.data.modpara.nsite
    factor = work.factor
    status, _ = bf_component_pf!(u.pf, cache.slater, labels, 2L, cache.matrix, cache.pivots)
    iszero(status) && all(!iszero, u.pf) || return nothing
    ip = zero(ComplexF64)
    for (q, w) in enumerate(gc_weights(cache))
        bf_occupied_matrix!(factor.f, cache.slater, labels, 2L, q)
        iszero(bf_pair_lu!(factor)) && iszero(bf_pair_inverse!(factor)) &&
            all(isfinite, factor.f) || return nothing
        view(u.inverse, :, :, q) .= .-factor.f
        ip += w*u.pf[q]
    end
    return isfinite(ip) && !iszero(ip) ? ip : nothing
end

function bf_fsz_sr_gradient!(work, cache, ip)
    b = cache.backflow
    u = b.updates
    L = cache.data.modpara.nsite
    nb = length(b.params)
    g = fill!(work.gradient, 0)
    invip = _ordinary_complex_divide(one(ComplexF64), ip)
    for (q, w) in enumerate(gc_weights(cache))
        fill!(work.partial, 0)
        for (i, a) in enumerate(u.labels), (j, c) in enumerate(u.labels)
            v = -u.inverse[j,i,q]*u.pf[q]
            bf_pair(b, L, a, c, q, work.partial, v)
        end
        # Only the BackFlow terms normalize before summing over projections.
        for k in eachindex(g)
            g[k] += (k <= nb ? w*invip : w)*work.partial[k]
        end
    end
    for k in nb+1:length(g)
        g[k] *= invip
    end
    return g
end

# Row-update Pfaffian in the particle order of the current sample. The
# C contractions use the raw LU inverse and form the lower triangle first.
# The sampler's skew-symmetrized inverse would change the last digits.
function bf_fsz_sr_pf!(u, q)
    k = length(u.affected)
    n = length(u.labels)
    a = view(u.factor, 1:2k, 1:2k)
    defect = scale = 0.0
    for (r, index) in enumerate(u.affected)
        product = view(u.work, :, r)
        for i in 1:n
            value = zero(ComplexF64)
            for j in 1:n
                value += u.inverse[j,i,q]*u.columns[j,r,q]
            end
            product[i] = value
        end
        # Vᵀ inv(A) V is skew. Its symmetric part estimates the roundoff
        # amplified by the contraction. Scale it by the reciprocal block
        # to obtain a dimensionless diagnostic.
        for l in 1:r
            value = reverse = zero(ComplexF64)
            for i in 1:n
                value += product[i]*u.columns[i,l,q]
                reverse += u.work[i,l]*u.columns[i,r,q]
            end
            defect = max(defect, abs(value+reverse))
            l == r || (a[r,l] = value + u.columns[index,l,q])
        end
        for (l, row) in enumerate(u.affected)
            scale = max(scale, abs(u.inverse[row,index,q]))
            a[k+l,r] = product[row]
            l > r && (a[k+l,k+r] = u.inverse[row,index,q])
        end
    end
    for i in 1:2k
        a[i,i] = 0
        for j in 1:i-1
            a[j,i] = -a[i,j]
        end
    end
    iszero(_ordinary_zsktf2_c_order!(a, u.pivots, Val(true))) || return nothing
    ratio = utu2pfa(2k, a, 2k, u.pivots)
    pf = (isodd(k*(k-1)÷2) ? -ratio : ratio)*u.pf[q]
    return isfinite(pf) && !iszero(pf) ? (pf, defect*scale) : nothing
end

function bf_fsz_sr_staged!(u, cache, L)
    bf_trial_columns!(u, cache, L)
    ip = zero(ComplexF64)
    envelope = defect = 0.0
    for (q, w) in enumerate(gc_weights(cache))
        result = bf_fsz_sr_pf!(u, q)
        result === nothing && return nothing
        pf, error_estimate = result
        defect = max(defect, error_estimate)
        u.candidate[q] = pf
        ip += w*pf
        envelope += abs(w*pf)
    end
    isfinite(ip) || return nothing
    return ip, envelope, defect
end

function bf_fsz_sr_update!(work, u, cache, mask, next, L, base, ratio, two_move=false)
    k = length(u.affected)
    n = length(u.labels)
    k < min(u.kfull, n) || return bf_projected_hop!(u, cache), :direct
    staged = if two_move && u.check.options.c2_buffer
        bf_check_column_buffer!(u.check, cache) do
            bf_fsz_sr_staged!(u, cache, L)
        end
    else
        bf_fsz_sr_staged!(u, cache, L)
    end
    staged === nothing && return bf_projected_hop!(u, cache), :fallback
    ip, envelope, defect = staged
    # A k-column contraction costs O(k*n^2). At k >= n/3 a full
    # factorization is comparable in cost. Also verify a significant
    # skew defect or cancellation across projections. Preserve the
    # ordered value when the component and Green checks both pass.
    if u.force_pf || 3k >= n || !(defect <= 1e-10) || abs(ip) <= envelope/16
        rebuild = (; trial=u.trial, candidate=work.reference)
        direct = bf_projected_hop!(rebuild, cache)
        if u.force_pf || any(q -> bf_check_reldiff(u.candidate[q], work.reference[q]) > 1e-10,
               eachindex(u.candidate)) ||
           abs(ratio)*abs(ip-direct) > 1e-11*max(abs(ratio*direct), abs(base))
            return direct, :fallback
        end
        bf_materialize!(cache.backflow.timer.profile, 3)
    end
    if u.check !== nothing
        check = u.check
        opts = check.options
        if bf_check_rows(opts) || (opts.check_pf && !u.force_pf)
            bf_materialize!(cache.backflow.timer.profile, 3)
        end
        bf_check_rows(opts) && bf_check_fsz_columns!(check, u, mask, next)
        if opts.check_green || opts.check_columns || (opts.check_pf && !u.force_pf)
            if !bf_check_rows(opts)
                cfg = gc_config!(check, next)
                bf_slater!(check, cfg, length(u.labels), L)
            end
            status, detail = bf_component_pf!(check.pf, check.slater, u.trial, 2L,
                                               check.matrix, check.pivots)
            iszero(status) || error("BackFlow Green reference failed at component $detail")
            bf_check_fsz_pfs(u.candidate, check.pf)
        end
    end
    return ip, :optimized
end

# A product of two hops can reduce to a number operator or a single
# signed hop. Assign labels to the net changes only. With four distinct
# endpoints the original pairing of creators and annihilators fixes the sign.
function bf_fsz_sr_green!(work, cache, mask, ip, ops)
    next, sign = fock_apply(mask, ops)
    next == mask && return complex(sign)
    L = cache.data.modpara.nsite
    b = cache.backflow
    u = b.updates
    two_move = u.check !== nothing && count_ones(xor(mask, next)) == 4
    two_move && u.check.options.c2_zero && return zero(ComplexF64)
    state_check = two_move && u.check.options.c2_state
    state_check && bf_save_reference!(u.check, u)
    copyto!(u.trial, u.labels)
    factor = 1.0
    if length(ops) == 4 && count_ones(xor(mask, next)) == 2
        i, j = trailing_zeros(next & ~mask), trailing_zeros(mask & ~next)
        u.trial[work.positions[j+1]] = i
        factor = sign*last(fock_apply(mask, (i+1, -j-1)))
    else
        for a in 1:2:length(ops)
            u.trial[work.positions[-ops[a+1]]] = ops[a]-1
        end
    end
    cfg = gc_config!(cache, next)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    ratio = proj_ratio(cfg.ele_proj_cnt, work.counts, cache.data)
    empty!(u.affected)
    for (r, x) in enumerate(u.trial)
        if x != u.labels[r] || bf_endpoint_changed(b, mask, next, x%L+1, x÷L, L)
            push!(u.affected, r)
        end
    end
    if two_move && u.check.options.multi_move && !u.check.probed_multi
        bf_check_multi_move!(u.check, u, mask, next, L)
    end
    value, path = bf_fsz_sr_update!(work, u, cache, mask, next, L, ip, ratio, two_move)
    state_check && bf_check_reject!(u.check, u, nothing)
    u.path = path
    profile = b.timer.profile
    if bf_profile_enabled(profile)
        bf_profile_fsz!(profile.green, b, mask, next, L)
        profile.paths[path === :optimized ? 4 : path === :direct ? 5 : 6] += 1
        path === :optimized || bf_materialize!(profile, path === :direct ? 1 : 2)
    end
    return factor*conj(_ordinary_complex_divide(ratio*value, ip))
end

function bf_fsz_measure!(cache, state, visit, work)
    d = cache.data
    labels, mask = visit.orbitals, visit.mask
    bf_sr_setup!(work, cache, visit)
    ip = bf_fsz_sr_factor!(work, cache, labels)
    ip === nothing && return nothing
    weight = bf_sr_weight(d, work.counts, ip, visit.log_amplitude)
    g = bf_fsz_sr_gradient!(work, cache, ip)
    bf_set_sr_sample!(state.sr_opt.sr_opt_o, work.counts, g, false)
    # N-body probes use their own sorted amplitude and dispatch diagnostics.
    # They run after the one- and two-body terms, when the label buffers
    # can be reused for other occupations.
    green(ops, k) = bf_fsz_sr_green!(work, cache, mask, ip, ops)
    nbody(t, k) = gc_nbody(cache, mask, gc_amplitude!(cache, mask), t, k, :NBodyInterAll)
    return gc_hamiltonian(cache, mask, green, nbody), weight
end
