# Fixed-particle sampling for projected sectors and configuration-dependent pairing.
include("sector_updates.jl")
include("sector_measurement.jl")
include("backflow_replay.jl")
include("backflow_transactions.jl")
include("backflow_multiqp.jl")
include("lanczos_rejections.jl")

function validate_sector(d)
    p = d.modpara
    allowed =
        p.nex_update_path==6 ? p.nelec<p.nsite :
        2p.nelec <= p.nsite - (p.nex_update_path==4)
    allowed &&
    p.nelec>0 &&
    (d.i_flg_orbital_general == 0 ? p.two_sz == 0 :
        p.nex_update_path != 6 && (p.two_sz == -1 ||
            (iseven(p.two_sz) && abs(p.two_sz) <= 2p.nelec))) &&
    !p.grand_canonical &&
    p.nlocspin==0 &&
    p.lanczos_mode in (0, 1, 2) &&
    !p.stabilized_lanczos &&
    p.lanczos_step==1 &&
    (p.lanczos_guide_eps == 0 || (d.i_flg_orbital_general == 0 && !get_all_complex_flag(d))) &&
    !has_rbm_terms(d) &&
    d.update_weights===nothing ||
        throw(ArgumentError("Invalid particle count or unsupported projected sector"))
    if p.lanczos_mode>0
        all(t->t.spin1==t.spin2, d.transfer_terms) && isempty(d.nbody_inter_all) || throw(
            ArgumentError(
                "Projected Lanczos requires spin-conserving Trans and no NBodyInterAll",
            ),
        )
    end
    validate_nbody(d)
end

function empty_site(cfg, L, rng)
    for _ = 0:(L^2)
        j=rng_mod(rng, L)
        cfg[j+1]<0 && cfg[j+L+1]<0 && return j
    end
    rng_mod(rng, L) # C draws once more before testing its retry limit
    return -1
end

function canonical_chain(cache::GrandCanonicalCache{K}, rng) where {K}
    p=cache.data.modpara
    L, m=p.nsite, p.nelec
    idx=zeros(Int, 2m)
    cfg=fill(-1, 2L)
    num=zeros(Int, 2L)
    loc=get_loc_spn_array(cache.data)
    spin=zeros(Int, 2m)
    for _ = 1:100
        fill!(cfg, -1)
        fill!(num, 0)
        mask=zero(K)
        up=m+(p.two_sz == -1 ? 0 : p.two_sz÷2)
        for label = 0:(2m-1)
            s=Int(label>=up)
            spin[label+1]=s
            i=p.nex_update_path==6 && s==1 ? idx[label-m+1] : rng_mod(rng, L)
            while cfg[i+s*L+1]>=0 || (p.nex_update_path in (4, 5) && cfg[i+1]>=0)
                i=rng_mod(rng, L)
            end
            idx[label+1]=i
            cfg[i+s*L+1]=cache.anti ? label-s*m : label
            num[i+s*L+1]=1
            mask|=one(K)<<(i+s*L)
        end
        updates = cache.backflow === nothing ? nothing : cache.backflow.updates
        if updates !== nothing && updates.permute_labels
            bf_permute_particle_labels!(idx, cfg, spin, L)
        end
        iszero(first(gc_amplitude!(cache, mask))) && continue
        bf_singular_components(cache, mask) && !bf_full_inverse_ok!(cache, mask, idx) && continue
        return mask, (idx, cfg, num, loc, spin)
    end
    error("Could not initialize canonical sampler with a nonzero amplitude")
end

function canonical_log_amplitude(cache, mask)
    psi, projection = gc_amplitude!(cache, mask)
    magnitude = abs(psi)
    eps = cache.data.modpara.lanczos_guide_eps
    if eps > 0
        magnitude = max(magnitude, sqrt(eps)*get(cache.envelopes, mask, 0.0))
    end
    return log(magnitude) + projection
end

function canonical_trial!(::Nothing, cache, mask, proposed, logold, rng, hop, spin=0, ranks=1, tx=nothing)
    lognew = canonical_log_amplitude(cache, proposed)
    uniform = rng_real2(rng)
    draw = log(uniform)
    accepted = draw < 2*(lognew-logold)
    check = cache.backflow === nothing ? nothing : cache.backflow.green_check
    if check !== nothing && check.zero_first
        # The prepared candidate retains all projections. A provisional
        # rejection stands, and a provisional accept must pass the full
        # decision with the very same random number.
        ip, projection = bf_zero_first!(cache, proposed, ranks)
        accepted &= draw < 2*(log(abs(ip))+projection-logold)
    end
    tx === nothing && return lognew, accepted
    return bf_transaction_decide!(tx, proposed, hop, uniform, lognew, accepted)
end

function canonical_trial!(updates, cache, mask, proposed, logold, rng, hop, spin=0, ranks=1, tx=nothing)
    check = updates.check
    legacy_check = check !== nothing && cache.anti && (hop || check.options.check_pf)
    force_reject = check !== nothing && check.options.check_reject
    if legacy_check || force_reject
        bf_check_snapshot!(check, updates, cache, mask, hop)
    end
    psi, proj = bf_trial!(updates, cache, mask, proposed; sampling=true)
    optimized = updates.path === :optimized
    lognew = log(abs(psi)) + proj
    # The rejection diagnostic consumes the same uniform deviate as the
    # sampler, then checks that the accepted reference stayed intact.
    uniform = rng_real2(rng)
    accepted = log(uniform) < 2*(lognew-logold) && !force_reject
    if tx !== nothing
        lognew, accepted = bf_transaction_decide!(tx, proposed, hop, uniform, lognew, accepted)
    end
    accepted && bf_accept!(updates, cache, proposed)
    if legacy_check || force_reject
        accepted || bf_check_reject!(check, updates, mask)
        legacy_check && bf_check_legacy!(check, updates, proposed, psi, hop, accepted, optimized)
    end
    if check !== nothing && check.selection !== nothing
        bf_selection_step!(check, mask, proposed, spin)
        accepted || bf_selection_step!(check, proposed, mask, spin)
    end
    return lognew, accepted
end

function canonical_sample!(
    cache::GrandCanonicalCache{K},
    state,
    rng,
    step,
    burn,
    samples = nothing,
    drift = nothing,
    dumps = nothing,
    ranks = 1,
    test = nothing,
    world = 0,
) where {K}
    p=cache.data.modpara
    L, m=p.nsite, p.nelec
    profile = cache.backflow === nothing ? nothing : cache.backflow.timer.profile
    updates = cache.backflow === nothing ? nothing : cache.backflow.updates
    profile === nothing || (profile.sampling = true)
    mask, chain=burn===nothing ? canonical_chain(cache, rng) : burn
    idx, cfg, num, loc, spin=chain
    tx = bf_transaction(cache, mask, idx, ranks, world)
    zero_proposals = recoveries = 0
    audit = bf_multiqp_audit(cache, chain)
    if updates !== nothing && updates.check !== nothing && updates.check.selection !== nothing
        bf_selection_start!(updates.check, mask)
    end
    sector = sector_updates(cache, state, chain)
    logold = sector === nothing ? canonical_log_amplitude(cache, mask) :
                                  sector_rebuild!(sector, cache, mask)
    visits=Dict{K,Float64}()
    counter = cache.counter
    fill!(@view(counter[1:6]), 0)
    warmup=step==0 ? p.nvmc_warmup : 1
    for sweep = 1:(warmup+p.nvmc_sample)
        for _ = 1:(p.nvmc_interval*L)
            if !cache.anti
                if p.nex_update_path == 5 && rng_real2(rng) < 0.5
                    counter[3] += 1
                    a, i, j, s, reject = make_candidate_exchange_fsz(idx, cfg, num, spin, loc, L, 2m, rng)
                    reject && continue
                    t = 1 - s
                    b = cfg[j+1+t*L]
                    change = (one(K)<<i) | (one(K)<<j)
                    proposed = xor(mask, change | (change<<L))
                    lognew, accepted = sector === nothing ?
                        canonical_trial!(nothing, cache, mask, proposed, logold, rng, false) :
                        sector_trial!(sector, cache, chain, proposed, logold, rng, a, s, i, j, b, t)
                    if accepted
                        counter[4] += 1
                        update_ele_config_fsz!(a, i, j, s, s, idx, cfg, num, spin, L)
                        update_ele_config_fsz!(b, j, i, t, t, idx, cfg, num, spin, L)
                        mask, logold = proposed, lognew
                    end
                    continue
                end
                flip = p.two_sz == -1 && rng_real2(rng)>=0.5
                counter[flip ? 5 : 1] += 1
                if flip
                    a, i, j, s, t, reject=make_candidate_local_spin_flip_conduction(
                        idx,
                        cfg,
                        num,
                        spin,
                        loc,
                        L,
                        2m,
                        rng,
                    )
                else
                    a, i, j, s, t, reject=make_candidate_hopping_fsz(
                        idx,
                        cfg,
                        num,
                        spin,
                        loc,
                        L,
                        2m,
                        p.two_sz,
                        rng,
                        p.nex_update_path in (4, 5),
                    )
                end
                reject && continue
                proposed=xor(mask, (one(K)<<(i+s*L))|(one(K)<<(j+t*L)))
                lognew, accepted = sector === nothing ?
                    canonical_trial!(updates, cache, mask, proposed, logold, rng, true) :
                    sector_trial!(sector, cache, chain, proposed, logold, rng, a, s, i, j, -1, t)
                if accepted
                    counter[flip ? 6 : 2] += 1
                    update_ele_config_fsz!(a, i, j, s, t, idx, cfg, num, spin, L)
                    mask, logold=proposed, lognew
                end
                continue
            end
            path=p.nex_update_path
            pair=path==6
            hop=path==4 ||
                (path==5 && rng_real2(rng)>=0.5) ||
                (path<4 && get_update_type(path, 0, rng)==HOPPING)
            # C counts doublon moves as exchanges. Include rejected proposals.
            counter[hop ? 1 : 3] += 1
            if pair || (hop && path>=4)
                a=rng_mod(rng, m)
                s=pair || rng_real2(rng)<0.5 ? 0 : 1
                i=idx[a+s*m+1]
                j=empty_site(cfg, L, rng)
                j<0 && continue
                b=cfg[i+L+1]
                t=1
                reject=0
            elseif hop
                a, i, j, s, reject=make_candidate_hopping(idx, cfg, L, m, loc, rng)
                b=t=0
            else
                a, i, b, j, s, t, reject=make_candidate_exchange(idx, cfg, L, m, num, rng)
            end
            if reject != 0
                profile === nothing || bf_profile_move!(cache.backflow, hop, false, false)
                continue
            end
            change=(one(K)<<i)|(one(K)<<j)
            proposed=xor(mask, hop ? change<<(s*L) : change|(change<<L))
            tx === nothing || bf_candidate_labels!(tx.candidate, idx, m, hop, a, i, j, s, b, t)
            lognew, accepted = if audit !== nothing
                bf_multiqp_trial!(audit, cache, chain, mask, proposed, logold, rng, hop, ranks, tx)
            elseif sector === nothing
                canonical_trial!(updates, cache, mask, proposed, logold, rng, hop, s, ranks, tx)
            else
                sector_trial!(sector, cache, chain, proposed, logold, rng, a, s, i, j, hop ? -1 : b, t)
            end
            zero_proposals += lognew == -Inf
            if accepted && tx === nothing && bf_singular_components(cache, proposed)
                labels = bf_candidate_labels!(similar(idx), idx, m, hop, a, i, j, s, b, t)
                bf_full_inverse_ok!(cache, proposed, labels) || bf_recovery_error("accept full inverse")
                recoveries += 1
            end
            profile === nothing || bf_profile_move!(cache.backflow, hop, true, accepted)
            if accepted
                counter[hop ? 2 : 4] += 1
                update_ele_config!(a, i, j, s, idx, cfg, num, L, m)
                if pair
                    update_ele_config!(b, i, j, t, idx, cfg, num, L, m)
                elseif !hop
                    update_ele_config!(b, j, i, t, idx, cfg, num, L, m)
                end
                mask, logold=proposed, lognew
            end
            audit === nothing || bf_multiqp_commit!(audit, chain, mask, accepted, hop, a, i, j, s, b, t)
        end
        sweep<=warmup && continue
        sample = sweep - warmup
        measured, labels, stored = test === nothing ? (mask, idx, 2logold) :
            bf_test_visit!(test, cache, mask, idx, sample, logold)
        dumps === nothing || bf_dump_visit!(dumps, measured, labels, spin, sample-1)
        if samples isa Vector{<:SectorVisit}
            push!(samples, sector_visit(measured, labels, spin, L, stored/2))
            continue
        end
        weight = 1.0
        if p.reweight == 1 || drift !== nothing
            # Re-evaluate the full amplitude for the drift and reweighting
            # even when the accepted proposal used a low-rank update.
            psi, x = gc_amplitude!(cache, measured)
            logip = test === nothing ? log(abs(psi)) : reference_log(reference_abs(psi))
            if drift !== nothing
                drift.stored[sample] = stored
                record_drift!(drift, logip, x, stored)
            end
            if p.reweight == 1
                change = 2(logip + x) - stored
                weight = test === nothing ? exp(change) : reference_exp(change)
            end
            isfinite(weight) || error("Nonfinite measurement weight")
        end
        if samples === nothing
            visits[measured] = get(visits, measured, 0.0) + weight
        else
            push!(samples, measured => weight)
        end
    end
    if cache.backflow !== nothing && cache.anti
        bf_recovery_report(tx, zero_proposals, recoveries)
    end
    test === nothing || bf_record_labels(test)
    if updates !== nothing
        updates.check === nothing || bf_check_report(stderr, updates.check)
        updates.anchor = nothing
    end
    audit === nothing || bf_multiqp_report(stderr, audit, ranks)
    profile === nothing || (profile.sampling = false)
    return visits, (mask, chain)
end

# Each split chain has a single sampler. Other ranks must learn about
# initialization failures before waiting for the sequence or histogram.
function canonical_sample_chain!(cache::GrandCanonicalCache{K}, state, rng, ctx, step, burn,
                                 samples=nothing, drift=nothing, test=nothing) where {K}
    result = collective_stage(ctx, "Canonical sampling") do
        ctx.rank1 == 0 || return Dict{K,Float64}(), burn
        dumps = bf_measurement_dumps(cache, ctx)
        world = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
        canonical_sample!(cache, state, rng, step, burn, samples, drift, dumps, ctx.size1, test, world)
    end
    bf_dump_weights(test) && bcast!(ctx, test.logs; which=:comm1)
    updates = cache.backflow === nothing ? nothing : cache.backflow.updates
    if updates !== nothing && updates.check !== nothing && !isempty(updates.check.options.dump)
        bf_write_rebuild!(ctx, updates.check)
    end
    return result
end

function canonical_phys!(
    cache::GrandCanonicalCache{K},
    state,
    rng,
    ctx,
    dir,
    callback,
    summary_dir = dir,
) where {K}
    d=cache.data
    burn=nothing
    oracle = cache.backflow === nothing ? "" : bf_nbody_oracle_path()
    profile_visits = bf_c2_profile(cache) !== nothing
    rejections = if d.modpara.lanczos_mode == 1 && (!cache.anti || cache.backflow !== nothing)
        collective_stage(ctx, "Lanczos rejection settings") do
            lanczos_rejections(cache, ctx)
        end
    end
    drift = cache.backflow === nothing ? nothing : sampler_repair(d, ctx; backflow = true)
    for bin = 0:(d.modpara.n_data_qty_smp-1)
        drift === nothing || reset_repair_bin!(drift, bin)
        reset_phys_quantities!(state)
        clear_phys_quantity!(state; clear_sr = false)
        # Repeated occupations can have different running amplitudes. Send
        # the weight with each sample, as for stored SR columns.
        # The C2 census is per invocation. Preserve repeated visits and
        # their assignment to the original rank when profiling.
        test = bf_measurement_test(cache, ctx)
        ordered = profile_visits || bf_dump_weights(test)
        sequence = d.modpara.lanczos_mode > 0 || !isempty(oracle) || ordered ?
            Pair{K,Float64}[] : nothing
        visits, burn = canonical_sample_chain!(cache, state, rng, ctx, bin, burn, sequence, drift, test)
        if d.modpara.lanczos_mode == 0
            isempty(oracle) || bf_nbody_oracle!(cache, ctx, oracle, visits, sequence)
            visits = local_visits(ordered ? sequence : visits, ctx)
        else
            if ctx.size1 > 1
                sequence = MPI.bcast(sequence, 0, ctx.comm1)::Vector{Pair{K,Float64}}
            end
            lo, hi = split_loop(length(sequence), ctx.rank1, ctx.size1)
            guide = d.modpara.lanczos_guide_eps > 0 ? lanczos_sampling(d, ctx) : nothing
            checked, rejected = collective_stage(ctx, "Canonical Lanczos measurement") do
                canonical_lanczos!(
                    cache, state.phys_quantities, sequence, (lo+1):hi, visits, guide, drift, burn,
                    rejections, test,
                )
            end
            if profile_visits
                rows = state.phys_quantities.lanczos_samples
                visits = [first(sequence[i]) => real(rows[4i-3]) for i in lo+1:hi
                          if !iszero(rows[4i-3])]
            end
            # C records the surviving local vectors even on an aborted bin.
            dump_lanczos_oracle!(d, state, ctx, guide, sequence)
            if rejections !== nothing
                counts = allreduce_sum!(ctx, [checked, rejected])
                try
                    check_backflow_rejections(counts[1], counts[2], is_output_rank(ctx),
                                              cache.anti ? "BackFlow" : "FSZ")
                catch
                    drift === nothing || finish_lanczos_sampling!(drift, d, ctx, bin, summary_dir; failed=true)
                    rethrow()
                end
            end
            if guide !== nothing
                collective_stage(ctx, "Lanczos guide output") do
                    finish_lanczos_sampling!(guide, d, ctx, bin, dir)
                end
            end
        end
        collective_stage(ctx, "Canonical measurement") do
            number=zeros(2)
            for (i, (mask, count)) in enumerate(visits)
                energy = gc_measure!(cache, mask, Float64(count), state, number, nothing)
                d.modpara.lanczos_mode == 0 && bf_weight_row!(test, i, count, energy)
            end
            bf_write_weights!(test)
        end
        weight_average_we!(ctx, state)
        weight_average_green_func!(ctx, state)
        reduce_counter!(ctx, state)
        # Only the output rank runs the support check. Keep the stopped
        # bin's local Q/Z/R/B rows on every rank, without a completion row.
        try
            collective_stage(ctx, "Canonical output") do
                is_output_rank(ctx) && output_data_phys!(d, state, bin; output_dir = dir)
            end
        catch
            drift === nothing || finish_lanczos_sampling!(drift, d, ctx, bin, summary_dir; failed=true)
            rethrow()
        end
        collective_stage(ctx, "Canonical bin finalization") do
            drift === nothing || finish_lanczos_sampling!(drift, d, ctx, bin, summary_dir)
            callback === nothing || callback(bin, d, state.energy.etot, 0)
        end
    end
    return 0
end

function canonical_opt_step!(cache::GrandCanonicalCache{K}, state, rng, ctx, step, burn;
                             legacy_bf_sr = false) where {K}
    d = cache.data
    p = d.modpara
    test = bf_measurement_test(cache, ctx)
    if p.nsrcg != 0 || p.nstore_o != 0 || cache.backflow !== nothing
        visits = SectorVisit{K}[]
        ctx.rank1 == 0 && sizehint!(visits, p.nvmc_sample)
        _, burn = canonical_sample_chain!(cache, state, rng, ctx, step, burn, visits, nothing, test)
    else
        visits, burn = canonical_sample_chain!(cache, state, rng, ctx, step, burn)
    end
    samples = local_visits(visits, ctx)
    collective_stage(ctx, "Canonical SR measurement") do
        sampled_sr_moments!(cache, state, samples, zeros(2); legacy_bf_sr, test)
        bf_write_weights!(test)
    end
    return burn
end

function sampled_sr_moments!(cache::GrandCanonicalCache{K}, state, samples, number;
                             legacy_bf_sr = false, test = nothing) where {K}
    d = cache.data
    p = d.modpara
    store = p.nsrcg != 0 || p.nstore_o != 0
    clear_phys_quantity!(state)
    sr = state.sr_opt
    work = similar(cache.matrix)
    vt = Vector{ComplexF64}(undef, 2p.nsite)
    all_complex = get_all_complex_flag(d)
    labelled = eltype(samples) <: SectorVisit
    workspace = if labelled
        if cache.backflow === nothing
            sector_scratch(d, state, all_complex)
        elseif cache.anti
            BFPairSR(cache, legacy_bf_sr)
        else
            BFFSZSR(cache)
        end
    end
    Key = labelled ? Vector{Int} : K
    previous = Dict{Key,Tuple{Int,ComplexF64}}()
    reuse = store && !bf_dump_weights(test) && !(labelled && p.reweight == 1) && bf_c2_profile(cache) === nothing &&
            cache.stats.fault === nothing
    if store
        # Only the SR columns owned by this rank are needed. The configuration
        # workspace can stay small even for a long chain.
        width = sr.sr_opt_size * (all_complex ? 2 : 1)
        buffer = all_complex ? sr.sr_opt_o_store : sr.sr_opt_o_store_real
        resize!(buffer, Base.checked_mul(width, length(samples)))
    end
    if cache.backflow===nothing
        orbital, sign = cache.anti ? build_orbital_idx_sgn_matrices(d) :
            (d.orbital_idx_matrix, d.orbital_sgn)
        trans, phase = canonical_translations(d)
    else
        gradient = zeros(ComplexF64, length(d.bf_params)+MVMCExpertModeParsers.count_orbital_parameters(d))
    end
    for (index, visit) in enumerate(samples)
        config, w = labelled ? (visit.mask, 1.0) : visit
        # Only reuse an unweighted column for an identical particle order.
        key = labelled ? visit.orbitals : config
        cached = reuse ? get(previous, key, nothing) : nothing
        if cached !== nothing
            prior, energy = cached
            gc_accumulate_energy!(state, config, p.nsite, w, number, energy, !p.grand_canonical)
            _reuse_sr_sample!(sr, prior, index-1, w, energy, sr.sr_opt_size, all_complex)
            continue
        end
        result = if labelled
            if cache.backflow === nothing
                sector_measure!(cache, state, visit, workspace, all_complex)
            elseif cache.anti
                bf_pair_measure!(cache, state, visit, workspace, all_complex)
            else
                bf_fsz_measure!(cache, state, visit, workspace)
            end
        end
        if result !== nothing
            energy, w = result
        else
            amplitude = gc_measure_amplitude!(cache, config, index)
            if labelled && p.reweight == 1
                w = gc_reweight(amplitude, visit.log_amplitude)
            end
            energy = gc_local_energy(cache, config, amplitude)
            if cache.backflow===nothing
                gc_gradient!(
                    sr.sr_opt_o,
                    cache,
                    config,
                    amplitude[1],
                    orbital,
                    sign,
                    trans,
                    phase,
                    d.qp_weights,
                    work,
                    vt,
                )
            else
                bf_gradient!(sr.sr_opt_o, cache, config, amplitude[1], gradient, work, vt;
                             legacy_sr = legacy_bf_sr)
            end
        end
        gc_accumulate_energy!(state, config, p.nsite, w, number, energy, !p.grand_canonical)
        bf_weight_row!(test, index, w, energy)
        _accumulate_sr_sample!(sr, sr.sr_opt_o, w, energy, index - 1, sr.sr_opt_size,
                               all_complex, store, false)
        reuse && w == 1 && (previous[key] = (index-1, energy))
    end
    store && _finish_sr_samples!(sr, sr.sr_opt_size, 0, length(samples), all_complex, p)
    return nothing
end

function power_transition(cache, tables, mask, order, ops)
    next, sgn=fock_apply(mask, ops)
    iszero(sgn) && return zero(ComplexF64)
    p=cache.data.modpara
    # The projection applies after a whole row, including between factors of H².
    if p.nex_update_path in 4:6
        doubles=count_ones(next & (next>>p.nsite))
        doubles==(p.nex_update_path==6 ? p.nelec : 0) || return zero(ComplexF64)
    end
    return sgn*fock_power!(cache, tables, next, order-1)
end

# Build H^k ψ without dividing by ψ at intermediate nodes.
function fock_power!(cache, tables, mask, order)::ComplexF64
    table=tables[order+1]
    cached=get(table, mask, nothing)
    cached===nothing || return cached
    if order==0
        psi, x=gc_amplitude!(cache, mask)
        value=conj(psi)*exp(x)
    else
        d=cache.data
        n=d.modpara.nsite
        diag=_lanczos_hamiltonian0(d, gc_config!(cache, mask))
        value=diag*fock_power!(cache, tables, mask, order-1)
        for term in d.transfer_terms
            ops=gc_pair(n, term.site1, term.spin1, term.site2, term.spin2)
            value-=term.value*power_transition(cache, tables, mask, order, ops)
        end
        for t in d.pair_hop_terms
            i, j=t.site1+1, t.site2+1
            value+=t.value*power_transition(cache, tables, mask, order, (i, -j, i+n, -j-n))
        end
        for t in d.exchange_terms
            i, j=t.site1+1, t.site2+1
            value+=t.value*(
                power_transition(cache, tables, mask, order, (i, -j, j+n, -i-n)) +
                power_transition(cache, tables, mask, order, (i+n, -j-n, j, -i))
            )
        end
        for t in d.inter_all_terms
            ops=(
                gc_pair(n, t.site0, t.spin0, t.site1, t.spin1)...,
                gc_pair(n, t.site2, t.spin2, t.site3, t.spin3)...,
            )
            value+=t.value*power_transition(cache, tables, mask, order, ops)
        end
    end
    isfinite(value) || error("Nonfinite Lanczos amplitude")
    return table[mask]=value
end

function canonical_lanczos!(cache, phys, sequence::Vector{Pair{K,Float64}}, owned,
                            visits, guide, drift, burn=nothing, rejections=nothing,
                            test=nothing) where {K}
    rejections === nothing || (rejections.warnings = 0)
    tables=ntuple(_->Dict{K,ComplexF64}(), 3)
    local_h2 = rejections === nothing ? nothing : Dict{K,ComplexF64}()
    checked = rejected = 0
    rows=resize!(phys.lanczos_samples, 4length(sequence))
    all_complex=get_all_complex_flag(cache.data)
    check_state = (!cache.anti || cache.backflow !== nothing) &&
                  lanczos_check_enabled("MVMC_BF_LANCZOS_STATE_CHECK")
    chain = check_state ? capture_lanczos_state!(nothing, lanczos_chain_state(cache, burn)) : nothing
    saved = nothing
    # The support estimator gathers equal-size arrays and skips zero weights.
    # Clear unowned rows on every bin, even on ranks without any samples.
    fill!(rows, 0)
    for i in owned
        mask, weight = sequence[i]
        if guide !== nothing
            guide.stats[1] += 1
            sampled = 2canonical_log_amplitude(cache, mask)
            amplitude, projection = gc_amplitude!(cache, mask)
            weight = guide_weight!(guide, abs(amplitude), cache.envelopes[mask],
                                   projection, sampled, cache.data, i)
        end
        iszero(weight) && continue
        if length(tables[1]) > 65536
            foreach(empty!, tables)
            local_h2 === nothing || empty!(local_h2)
        end
        if check_state
            saved = capture_lanczos_state!(saved, canonical_lanczos_state(cache, mask))
        end
        psi=fock_power!(cache, tables, mask, 0)
        check = cache.backflow === nothing ? nothing : cache.backflow.green_check
        if check !== nothing && check.zero_first
            h1, h2 = bf_green_lanczos!(cache, mask)
        else
            h1=fock_power!(cache, tables, mask, 1)/psi
            h2 = local_h2 === nothing ? fock_power!(cache, tables, mask, 2)/psi :
                lanczos_local_h2!(local_h2, cache, tables, mask, psi, h1)
        end
        if check_state
            check_lanczos_state(saved, canonical_lanczos_state(cache, mask), i-1)
            check_lanczos_state(chain, lanczos_chain_state(cache, burn), i-1)
        end
        checked += isfinite(h1)
        if rejections !== nothing
            if !isfinite(h1)
                lanczos_reject!(rejections, drift, cache, mask, i, weight, h1, 0)
                continue
            end
            rebuild = lanczos_rebuild_failure!(rejections, cache, tables, mask)
            if rebuild || i-1 == rejections.sample || !isfinite(h2)
                rejected += 1
                lanczos_reject!(rejections, drift, cache, mask, i, weight, h1, rebuild ? 1 : 2)
                continue
            end
        end
        visits[mask] = get(visits, mask, 0.0) + weight
        accumulate_lanczos_qqqq!(phys, weight, h1, h2; all_complex)
        cache.data.modpara.lanczos_mode == 2 &&
            canonical_lanczos_green!(cache, tables, mask, phys, psi, h1, weight)
        bf_dump_weights(test) && bf_weight_row!(test, i-test.offset, weight, h1)
        rows[4i-3]=weight
        rows[4i-2]=h1
        rows[4i-1]=h2
        rows[4i]=0
    end
    return checked, rejected
end

# The two rows are <ψ|G|x> and <ψ|HG|x>, normalized by <ψ|x>.
function canonical_lanczos_green!(cache, tables, mask, phys, psi, h1, weight)
    d = cache.data
    n = d.modpara.nsite
    one_body = phys.cis_ajs_idx
    factored = phys.cis_ajs_ckt_alt_idx
    direct = d.green_two_terms
    values = Matrix{ComplexF64}(undef, length(one_body), 2)
    for (i, pair) in enumerate(one_body), q in 1:2
        values[i,q] = power_transition(cache, tables, mask, q, gc_pair(n, pair...)) / psi
    end
    for q in 1:2, p in 1:2
        block = p-1 + 2*(q-1)
        right = p == 1 ? one(h1) : h1
        for i in eachindex(one_body)
            phys.phys_lanczos_qcisajsq[i+block*length(one_body)] +=
                weight*conj(values[i,q])*right
        end
        for (i,(a,b)) in enumerate(factored)
            phys.phys_lanczos_qcisajscktaltq[i+block*length(factored)] +=
                weight*conj(values[a,q])*values[b,p]
        end
        for (i,t) in enumerate(direct)
            ops = (gc_pair(n, t.site1, t.spin1==:down, t.site2, t.spin2==:down)...,
                   gc_pair(n, t.site3, t.spin3==:down, t.site4, t.spin4==:down)...)
            value = power_transition(cache, tables, mask, q, ops) / psi
            phys.phys_lanczos_qcisajscktaltq_dc[i+block*length(direct)] += weight*right*value
        end
    end
end

# OptTrans acts on sites before the momentum projection, including both
# boundary signs. The momentum index runs fastest within each OptTrans row.
function canonical_translations(data)
    trans, _, phase, opt, sign = build_qp_trans_matrices(data)
    isempty(data.opt_trans) && return trans, phase
    sites = [trans[t][opt[o] .+ 1] for o in eachindex(opt) for t in eachindex(trans)]
    phases = [phase[t][opt[o] .+ 1] .* sign[o] for o in eachindex(opt) for t in eachindex(trans)]
    return sites, phases
end
