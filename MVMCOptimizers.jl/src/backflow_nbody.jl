# Per-sample BackFlow N-body trace. The production Green function and
# independent occupied-matrix rebuilds have separate caches. Neither can
# change the sampler's update state, counters or measurement order.
function bf_nbody_oracle_path()
    path = get(ENV, "MVMC_BF_NBODY_ORACLE_DUMP", "")
    return path == "0" ? "" : path
end

# Apply the original pairs, including contractions. Keep the partial
# occupation at the point where an annihilation or creation was blocked.
function bf_nbody_target(mask, factors, sites)
    target = mask
    for (i, s, j, t) in Iterators.reverse(factors)
        src, dst = j + sites*t, i + sites*s
        fock_occupied(target, src) || return target, false
        target = xor(target, one(target) << src)
        fock_occupied(target, dst) && return target, false
        target = xor(target, one(target) << dst)
    end
    return target, true
end

function bf_nbody_projected!(cache, mask, pf)
    # Building the matrix in increasing spin-orbital order includes the
    # canonical parity correction required for general orbitals.
    cfg = gc_config!(cache, mask)
    n = count_ones(mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    bf_slater!(cache, cfg, n, cache.data.modpara.nsite)
    info, ip = bf_dump_ip!(pf, cache, view(cfg.ele_idx, 1:n))
    info == 0 || error("BackFlow N-body oracle could not factor the occupied matrix")
    psi = exp(log_proj_val(cfg.ele_proj_cnt, cache.data)) * ip
    isfinite(psi) || error("Nonfinite BackFlow N-body oracle amplitude")
    return psi
end

function bf_nbody_occupation(io, mask, sites)
    for i in 0:(2sites-1)
        print(io, fock_occupied(mask, i) ? " 1" : " 0")
    end
end

function bf_nbody_sample!(io, probe, direct, pf, mask, sample)
    d = probe.data
    sites = d.modpara.nsite
    ref = bf_green_reference!(probe, (; mask))
    isfinite(ref.amplitude[1]) && !iszero(ref.amplitude[1]) || return
    base = bf_nbody_projected!(direct, mask, pf)
    iszero(base) && error("Zero BackFlow N-body oracle base amplitude")
    for (source, terms) in (('g', d.nbody_g), ('h', d.nbody_inter_all))
        for (k, term) in enumerate(terms)
            value = gc_nbody(probe, mask, ref.amplitude, term)
            isfinite(value) || error("Nonfinite BackFlow N-body Green function")
            bf_green_unchanged(probe, mask, ref) ||
                error("BackFlow N-body evaluation changed the accepted state")
            target, valid = bf_nbody_target(mask, term.factors, sites)
            valid || iszero(value) || error("Nonzero BackFlow N-body value for a blocked move")
            psi = valid ? bf_nbody_projected!(direct, target, pf) : zero(ComplexF64)
            # Once all contractions have been removed, each remaining hop
            # changes exactly two occupation bits.
            order = valid ? count_ones(xor(mask, target)) ÷ 2 : 0
            coefficient = source == 'g' ? one(ComplexF64) : term.value
            print(io, "sample ", sample, " source ", source, " term ", k-1,
                  " n ", length(term.factors), " status ", Int(iszero(value)),
                  " reduced_order ", order, " base_occ")
            bf_nbody_occupation(io, mask, sites)
            print(io, " target_valid ", Int(valid), " target_occ")
            bf_nbody_occupation(io, target, sites)
            for (key, v) in (("base_psi", base), ("target_psi", psi),
                             ("value", value), ("coeff", coefficient))
                print(io, " ", key)
                bf_dump_value(io, v)
            end
            println(io)
        end
    end
end

function bf_nbody_oracle!(cache::GrandCanonicalCache{K}, ctx, path, visits, sequence) where {K}
    # The solver still measures the histogram in its original insertion
    # order. Diagnostics use the per-rank slice of the original sequence.
    samples = local_visits(sequence, ctx)
    collective_stage(ctx, "BackFlow N-body oracle") do
        for (mask, weight) in sequence
            visits[mask] = get(visits, mask, 0.0) + weight
        end
        name = ctx.size0 == 1 ? path : path * @sprintf(".rank%04d", ctx.rank0)
        ncodeunits(name) < 1024 || throw(ArgumentError("BackFlow N-body oracle path too long"))
        start, _ = split_loop(cache.data.modpara.nvmc_sample, ctx.rank1, ctx.size1)
        mode = cache.backflow.updates === nothing ? :canonical : cache.anti ? :legacy : :fsz
        probe = bf_dump_cache(K, cache.data; bf_path = mode)
        direct = bf_dump_cache(K, cache.data)
        pf = similar(gc_weights(cache))
        open(name, "w") do io
            for (i, (mask, _)) in enumerate(samples)
                bf_nbody_sample!(io, probe, direct, pf, mask, start+i-1)
            end
        end
    end
    return nothing
end

# The state switch is stricter than the atoi-style sampler flags. All
# injected failures address a zero-based index in either operator list.
function bf_nbody_options(d)
    flag = get(ENV, "MVMC_BF_NBODY_STATE_CHECK", "0")
    flag in ("0", "1") || throw(ArgumentError("invalid MVMC_BF_NBODY_STATE_CHECK environment value"))
    raw = get(ENV, "MVMC_BF_NBODY_INJECT_STAGE", nothing)
    term = get(ENV, "MVMC_BF_NBODY_INJECT_TERM", nothing)
    stage, index = :none, -1
    if raw !== nothing || term !== nothing
        raw in ("workspace", "candidate", "pfaffian") ||
            throw(ArgumentError("invalid MVMC_BF_NBODY_INJECT_STAGE environment value"))
        parsed = term !== nothing && occursin(r"\A[0-9]+\z", term) ? tryparse(Cint, term) : nothing
        parsed !== nothing && parsed < max(length(d.nbody_g), length(d.nbody_inter_all)) ||
            throw(ArgumentError("invalid MVMC_BF_NBODY_INJECT_TERM environment value"))
        stage, index = Symbol(raw), Int(parsed)
    end
    flag == "0" && stage === :none && return nothing
    check = flag == "1" ? BFUpdateCheck(d, BFCheckOptions()) : nothing
    return (; check, stage, index)
end

bf_nbody_near(a, b) =
    isfinite(a) && isfinite(b) && abs(a-b) <= 1e-11 * (1 + abs(a) + abs(b))

function bf_nbody_snapshot!(check, cache, mask, amplitude)
    u = cache.backflow.updates
    u === nothing || bf_check_snapshot!(check, u, cache, mask, false)
    bf_check_rebuild!(check, mask)
    cfg = check.config
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, check.data)
    ip = zero(ComplexF64)
    for q in eachindex(check.pf)
        ip += gc_weights(check)[q] * check.pf[q]
    end
    bf_nbody_near(ip, amplitude[1]) &&
        bf_nbody_near(log_proj_val(cfg.ele_proj_cnt, check.data), amplitude[2]) ||
        error("Stale BackFlow N-body base amplitude")
    if u !== nothing && u.regular
        check.old_reference == cfg.ele_num &&
            check.old_labels == view(cfg.ele_idx, eachindex(check.old_labels)) &&
            all(check.regular) &&
            all(i -> bf_nbody_near(check.pf[i], u.pf[i]), eachindex(u.pf)) &&
            all(i -> bf_nbody_near(check.inverse[i], u.inverse[i]), eachindex(u.inverse)) ||
            error("Stale BackFlow N-body base matrix")
    end
    return nothing
end

function bf_nbody_inject(cache, mask, ops, stage, index, kind)
    if stage !== :workspace
        # Pauli zeros and scalar contractions return before either an
        # electron candidate or a Pfaffian workspace is needed.
        target, _ = fock_apply(mask, ops)
        target == mask && return
    end
    status, code = stage === :workspace ? (3, 8) : stage === :candidate ? (2, 3) : (4, 6)
    layout = cache.anti ? "" : "FSZ "
    error("BackFlow $layout$kind evaluation failed: status=$status term=$index " *
          "stage=$stage($code) detail=injected(4).")
end

function bf_checked_nbody!(cache, mask, amplitude, ops, index, kind)
    opts = cache.backflow.nbody
    check = opts.check
    check === nothing || bf_nbody_snapshot!(check, cache, mask, amplitude)
    if index >= 0 && index == opts.index
        bf_nbody_inject(cache, mask, ops, opts.stage, index, kind)
    end
    value = gc_green(cache, mask, amplitude, ops)
    if check !== nothing
        u = cache.backflow.updates
        u === nothing || bf_check_reject!(check, u, mask)
        gc_amplitude!(cache, mask) == amplitude ||
            error("BackFlow N-body evaluation changed the base amplitude")
    end
    return value
end
