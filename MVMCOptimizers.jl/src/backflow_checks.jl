# The legacy C oracle reports cumulative counts after each sampling call.
# Keep these counters across bins and SR iterations, while refreshing the
# independent amplitudes and channel parameters for each new wavefunction.
Base.@kwdef mutable struct BFPfCounts
    proposals::Int = 0
    accepts::Int = 0
    rejects::Int = 0
    warnings::Int = 0
    maxdev::Float64 = 0.0
end

struct BFCheckOptions
    rank::Int
    check_pf::Bool
    dump::String
    hopping::BFPfCounts
    exchange::BFPfCounts
end

bf_debug_switch(name) = occursin(r"^\s*[+-]?0*[1-9]", get(ENV, name, ""))

function bf_check_options(ctx, path)
    path === :legacy || return nothing
    dump = get(ENV, "MVMC_BF_SAMPLER_REBUILD_CHECK", "")
    flags = Int(bf_debug_switch("MVMC_BF_PF_UPDATE_CHECK")) + 2Int(!isempty(dump))
    flags = bcast_scalar(ctx, flags)
    iszero(flags) && return nothing
    if flags < 2
        dump = ""
    elseif ctx.size0 > 1
        dump = MPI.bcast(dump, 0, ctx.comm0)::String
    end
    rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    return BFCheckOptions(rank, isodd(flags), dump, BFPfCounts(), BFPfCounts())
end

Base.@kwdef mutable struct BFRebuildStats
    proposals::Int = 0
    accepts::Int = 0
    candidate_slater::Float64 = 0.0
    candidate_pf::Float64 = 0.0
    accepted_inverse::Float64 = 0.0
    accepted_pf::Float64 = 0.0
    rejected_slater::Float64 = 0.0
    rejected_inverse::Float64 = 0.0
    rows::Int = 0
    partial_rows::Int = 0
end

# Keep the oracle separate from both the channel cache and the low-rank
# workspace. No trial or check may alter the accepted inverse on rejection.
mutable struct BFUpdateCheck
    options::BFCheckOptions
    data::ExpertModeData
    anti::Bool
    config::LanczosElectronConfig
    backflow::BackflowBasis{typeof(CTIMER_DISABLED),Nothing}
    slater::Vector{ComplexF64}
    matrix::Matrix{ComplexF64}
    pivots::Vector{Int}
    original::Matrix{ComplexF64}
    inverse::Array{ComplexF64,3}
    pf::Vector{ComplexF64}
    regular::BitVector
    old_reference::Vector{Int}
    old_labels::Vector{Int}
    old_pf::Vector{ComplexF64}
    old_inverse::Array{ComplexF64,3}
    old_slater::Vector{ComplexF64}
    rebuild::BFRebuildStats
end

function BFUpdateCheck(data, options)
    n = 2data.modpara.nelec
    m = 2data.modpara.nsite
    nq = length(data.qp_weights.qp_full_weight)
    counts = zeros(Int, MVMCExpertModeParsers.projection_layout(data).n_proj)
    cfg = LanczosElectronConfig(zeros(Int, m), Int[], zeros(Int, m), counts)
    return BFUpdateCheck(options, data, data.i_flg_orbital_general == 0, cfg,
        BackflowBasis(data), zeros(ComplexF64, nq*m*m), zeros(ComplexF64, n, n),
        zeros(Int, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n, nq),
        zeros(ComplexF64, nq), falses(nq), zeros(Int, m), zeros(Int, n),
        zeros(ComplexF64, nq), zeros(ComplexF64, n, n, nq),
        zeros(ComplexF64, isempty(options.dump) ? 0 : nq*m*m), BFRebuildStats())
end

function bf_check_snapshot!(check, u, cache, mask, hop)
    bf_anchor!(u, cache, mask, cache.data.modpara.nsite)
    copyto!(check.old_reference, u.reference)
    copyto!(check.old_labels, u.labels)
    copyto!(check.old_pf, u.pf)
    copyto!(check.old_inverse, u.inverse)
    if hop && !isempty(check.old_slater)
        cfg = gc_config!(check, mask)
        bf_slater!(check, cfg, length(u.labels), cache.data.modpara.nsite)
        copyto!(check.old_slater, check.slater)
    end
    return nothing
end

function bf_check_reject!(check, u, mask)
    u.anchor == mask && u.reference == check.old_reference && u.labels == check.old_labels &&
        isequal(u.pf, check.old_pf) && isequal(u.inverse, check.old_inverse) ||
        error("BackFlow rejection changed the accepted configuration, Pfaffian or inverse")
    return nothing
end

function bf_check_rebuild!(check, proposed)
    n = length(check.old_labels)
    cfg = gc_config!(check, proposed)
    bf_slater!(check, cfg, n, check.data.modpara.nsite)
    for q in eachindex(check.pf)
        check.pf[q], check.regular[q] = gc_component!(check, cfg.ele_idx, n, q, check)
    end
    return nothing
end

function bf_check_warn!(counts, stage, dev)
    dev <= 1e-6 && return
    counts.warnings += 1
    counts.warnings <= 20 && println(stderr, "warning: BF pf-update check $stage deviation=$dev")
    return nothing
end

function bf_check_legacy!(check, u, proposed, psi, hop, accepted, optimized)
    bf_check_rebuild!(check, proposed)
    if hop && !isempty(check.old_slater)
        bf_record_rebuild!(check, u, proposed, psi, accepted, optimized)
    end
    check.options.check_pf || return
    counts = hop ? check.options.hopping : check.options.exchange
    counts.proposals += 1
    counts.accepts += accepted
    counts.rejects += !accepted
    # The only legacy component is the positive identity translation.
    pf = only(check.pf)
    if iszero(pf)
        accepted && error("BackFlow accepted a singular candidate")
        return
    end
    scale = max(abs(pf), abs(only(check.old_pf)))
    dev = abs(psi - only(gc_weights(check))*pf) / scale
    counts.maxdev = max(counts.maxdev, dev)
    bf_check_warn!(counts, "proposal Pfaffian", dev)
    # A fallback invalidates the anchor. The next move rebuilds it in full.
    accepted && u.anchor == proposed || return
    bf_check_warn!(counts, "accepted Pfaffian", abs(only(u.pf)-pf)/scale)
    if only(check.regular)
        scale = max(1.0, maximum(abs, check.inverse))
        dev = maximum(i -> abs(u.inverse[i]-check.inverse[i]), eachindex(u.inverse))
        bf_check_warn!(counts, "accepted inverse", dev / scale)
    end
    return nothing
end

function bf_check_report(io, check)
    check.options.check_pf && check.options.rank == 0 || return
    label = get_all_complex_flag(check.data) ? "complex" : "real"
    h, e = check.options.hopping, check.options.exchange
    @printf(io, "info: BF pf-update check (%s, rank=0): hopping proposal=%d accept=%d reject=%d maxdev=%.3e; exchange proposal=%d accept=%d reject=%d maxdev=%.3e (tolerance warnings hopping=%d exchange=%d)\n",
        label, h.proposals, h.accepts, h.rejects, h.maxdev,
        e.proposals, e.accepts, e.rejects, e.maxdev, h.warnings, e.warnings)
    return nothing
end

bf_check_reldiff(a, b) = abs(a-b) / max(1.0, abs(b))

# Compare in the candidate's label order. The optimized sampler stores
# changed columns only, so unchanged pairs come from the saved matrix.
function bf_check_columns!(check, u, stats)
    L = check.data.modpara.nsite
    for (r, a) in enumerate(u.trial)
        j = u.positions[a+1]
        changes = 0
        for (i, b) in enumerate(u.trial)
            k = u.positions[b+1]
            old = check.old_slater[a*2L+b+1]
            trial = j != 0 ? u.columns[i,j,1] : k != 0 ? -u.columns[r,k,1] : old
            full = gc_slater(check, 1, a, b)
            stats.candidate_slater = max(stats.candidate_slater, abs(trial-full))
            if j != 0 && u.trial[r] == check.old_labels[r] && check.old_reference[b+1] != 0
                changes += old != trial
            end
        end
        stats.rows += changes > 0
        stats.partial_rows += 0 < changes < check.data.modpara.nelec
    end
end

function bf_record_rebuild!(check, u, proposed, psi, accepted, optimized)
    stats = check.rebuild
    stats.proposals += 1
    stats.accepts += accepted
    pf = only(check.pf)
    iszero(pf) && error("BackFlow sampler rebuild check failed on a singular candidate")
    optimized && bf_check_columns!(check, u, stats)
    d = bf_check_reldiff(psi, only(gc_weights(check))*pf)
    stats.candidate_pf = max(stats.candidate_pf, d)
    if accepted
        u.anchor == proposed || return
        stats.accepted_pf = max(stats.accepted_pf, bf_check_reldiff(only(u.pf), pf))
        only(check.regular) || return
        for i in eachindex(u.inverse)
            d = bf_check_reldiff(u.inverse[i], check.inverse[i])
            stats.accepted_inverse = max(stats.accepted_inverse, d)
        end
    else
        # Reconstruct the retained state from its labels and occupations.
        # Trial channels and pending materialization can still be scratch.
        cfg = check.config
        copyto!(cfg.ele_num, u.reference)
        copyto!(cfg.ele_idx, 1, u.labels, 1, length(u.labels))
        L = check.data.modpara.nsite
        bf_slater!(check, cfg, length(u.labels), L)
        for a in u.labels, b in u.labels
            d = abs(gc_slater(check, 1, a, b)-check.old_slater[a*2L+b+1])
            stats.rejected_slater = max(stats.rejected_slater, d)
        end
        for i in eachindex(u.inverse)
            d = bf_check_reldiff(u.inverse[i], check.old_inverse[i])
            stats.rejected_inverse = max(stats.rejected_inverse, d)
        end
    end
    return nothing
end

function bf_write_rebuild!(ctx, check)
    # Only the leader samples a split chain. Share the bin summary after
    # that stage succeeds, then propagate any failure to append a rank log.
    s = check.rebuild
    ctx.size1 > 1 && (s = MPI.bcast(s, 0, ctx.comm1)::BFRebuildStats)
    collective_stage(ctx, "BackFlow sampler rebuild dump") do
        rank = check.options.rank
        label = get_all_complex_flag(check.data) ? "complex" : "real"
        nq = length(check.pf)
        lo, hi = split_loop(nq, ctx.rank1, ctx.size1)
        # Empty QP ranges still have the global Slater matrix diagnostics.
        local_error(x) = lo < hi ? x : 0.0
        open("$(check.options.dump).rank$rank", "a") do io
            @printf(io, "path %s world_rank %d comm_rank %d comm_size %d ", label, rank, ctx.rank1, ctx.size1)
            @printf(io, "qp_start %d qp_end %d qp_count %d nqp_full %d ", lo, hi, hi-lo, nq)
            @printf(io, "proposals %d accepts %d rejects %d ", s.proposals, s.accepts, s.proposals-s.accepts)
            @printf(io, "max_candidate_slater_diff %.17e max_candidate_pf_reldiff %.17e ",
                s.candidate_slater, local_error(s.candidate_pf))
            @printf(io, "max_accept_inv_reldiff %.17e max_accept_pf_reldiff %.17e ",
                local_error(s.accepted_inverse), local_error(s.accepted_pf))
            @printf(io, "max_reject_slater_diff %.17e max_reject_inv_reldiff %.17e ",
                s.rejected_slater, local_error(s.rejected_inverse))
            @printf(io, "row_select_adds %d row_select_low_count_adds %d\n", s.rows, s.partial_rows)
        end
    end
    check.rebuild = BFRebuildStats()
    return nothing
end
