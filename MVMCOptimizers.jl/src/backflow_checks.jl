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

Base.@kwdef struct BFCheckOptions
    rank::Int = 0
    check_pf::Bool = false
    check_inverse::Bool = false
    check_affected::Bool = false
    check_columns::Bool = false
    check_green::Bool = false
    check_reject::Bool = false
    pf_arguments::Bool = false
    inverse_arguments::Bool = false
    column_arguments::Bool = false
    explicit_pf::Bool = false
    explicit_inverse::Bool = false
    multi_move::Bool = false
    c2_state::Bool = false
    c2_buffer::Bool = false
    c2_zero::Bool = false
    force_pf::Bool = false
    force_sample_pf::Bool = force_pf
    force_inverse::Bool = false
    permute_labels::Bool = false
    dump::String = ""
    hopping::BFPfCounts = BFPfCounts()
    exchange::BFPfCounts = BFPfCounts()
end

bf_debug_switch(name) = occursin(r"^\s*[+-]?0*[1-9]", get(ENV, name, ""))

function bf_fsz_setting(name, default)
    raw = get(ENV, "MVMC_BF_FSZ_" * name, nothing)
    raw === nothing && return default
    return Int(ccall(:atoi, Cint, (Cstring,), raw))
end

function bf_fsz_fallbacks(ctx, force_pf, force_inverse)
    # C selects a world rank for the Pfaffian test, but a split rank
    # for the inverse test. Green measurements belong to the local rank.
    world = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    pf_rank = bf_fsz_setting("PF_UPDATE_INJECT_RANK", -1)
    status = bf_fsz_setting("PF_UPDATE_INJECT_STATUS", 0)
    local_pf = force_pf || (1 <= status <= 3 && (pf_rank < 0 || pf_rank == world))
    inv_rank = bf_fsz_setting("INV_UPDATE_INJECT_RANK", -1)
    stage = bf_fsz_setting("INV_UPDATE_INJECT_STAGE", 0)
    local_inv = (force_inverse || 1 <= stage <= 5) && (inv_rank < 0 || inv_rank == ctx.rank1)
    # The leader samples one chain for all its projection slices. Rebuild
    # the shared trial if any slice needs recovery, including an empty slice.
    flags = allreduce_sum!(ctx, [Int(local_pf), Int(local_inv)]; which=:comm1)
    return local_pf, flags[1] != 0, flags[2] != 0
end

function bf_fsz_check_options(ctx)
    names = ("PF_UPDATE_CHECK", "INV_UPDATE_CHECK", "AFFECTED_CHECK",
             "MATRIX_FREE_CHECK", "GREEN_REBUILD_CHECK", "SAMPLING_REJECT_CHECK",
             "PF_UPDATE_FORCE_FALLBACK", "INV_UPDATE_FORCE_FALLBACK",
             "PERMUTE_PARTICLE_LABELS", "PF_UPDATE_ARGUMENT_CHECK",
             "INV_UPDATE_ARGUMENT_CHECK", "MATRIX_FREE_ARGUMENT_CHECK",
             "PF_UPDATE_EXPLICIT_STATE_CHECK", "INV_UPDATE_EXPLICIT_STATE_CHECK",
             "MULTI_MOVE_ROW_CHECK", "C2_STATE_CHECK", "C2_BUFFER_CHECK",
             "C2_FORCE_SECTOR_ZERO")
    flags = Int[bf_debug_switch("MVMC_BF_FSZ_" * name) for name in names]
    bcast!(ctx, flags)
    local_pf, sample_pf, inverse = bf_fsz_fallbacks(ctx, Bool(flags[7]), Bool(flags[8]))
    all(iszero, flags) && !sample_pf && !inverse && return nothing
    return BFCheckOptions(check_pf=Bool(flags[1]), check_inverse=Bool(flags[2]),
        check_affected=Bool(flags[3]), check_columns=Bool(flags[4] | flags[12]),
        check_green=Bool(flags[5]), check_reject=Bool(flags[6]),
        force_pf=local_pf, force_sample_pf=sample_pf, force_inverse=inverse,
        permute_labels=Bool(flags[9]), pf_arguments=Bool(flags[10]),
        inverse_arguments=Bool(flags[11]), column_arguments=Bool(flags[12]),
        explicit_pf=Bool(flags[13]), explicit_inverse=Bool(flags[14]),
        multi_move=Bool(flags[15]), c2_state=Bool(flags[16]),
        c2_buffer=Bool(flags[17]), c2_zero=Bool(flags[18]))
end

# The FSZ sampler selects particles by label. Reassign both the particle
# records and their zero-based inverse map, leaving all occupations intact.
function bf_permute_particle_labels!(idx, cfg, spin, L)
    other = isempty(spin) ? nothing : findfirst(!=(spin[1]), spin)
    isnothing(other) && error("failed to permute BF-FSZ particle labels for check")
    idx[1], idx[other] = idx[other], idx[1]
    spin[1], spin[other] = spin[other], spin[1]
    cfg[idx[1]+spin[1]*L+1] = 0
    cfg[idx[other]+spin[other]*L+1] = other-1
    return nothing
end

function bf_check_options(ctx, path)
    path === :fsz && return bf_fsz_check_options(ctx)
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
    return BFCheckOptions(; rank, check_pf=isodd(flags), dump)
end

bf_check_rows(opts) = opts.check_affected || opts.check_columns || opts.check_green

function bf_check_workspace(data, opts)
    opts === nothing && return nothing
    opts.check_pf || opts.check_inverse || opts.check_reject ||
        opts.pf_arguments || opts.inverse_arguments || opts.column_arguments ||
        opts.explicit_pf || opts.explicit_inverse ||
        opts.multi_move || opts.c2_state || opts.c2_buffer || opts.c2_zero ||
        bf_check_rows(opts) || !isempty(opts.dump) || return nothing
    return BFUpdateCheck(data, opts)
end

include("backflow_row_selection.jl")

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
    backflow::BackflowBasis{typeof(CTIMER_DISABLED),Nothing,Nothing}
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
    old_pair::Matrix{ComplexF64}
    old_slater::Vector{ComplexF64}
    selection::Union{Nothing,BFRowSelection}
    rebuild::BFRebuildStats
    probed_pf::Bool
    probed_inverse::Bool
    probed_multi::Bool
end

function BFUpdateCheck(data, options)
    n = 2data.modpara.nelec
    m = 2data.modpara.nsite
    nq = length(data.qp_weights.qp_full_weight)
    counts = zeros(Int, MVMCExpertModeParsers.projection_layout(data).n_proj)
    cfg = LanczosElectronConfig(zeros(Int, m), Int[], zeros(Int, m), counts)
    k = data.i_flg_orbital_general == 0 ? n÷2 : 0
    return BFUpdateCheck(options, data, data.i_flg_orbital_general == 0, cfg,
        BackflowBasis(data), zeros(ComplexF64, nq*m*m), zeros(ComplexF64, n, n),
        zeros(Int, n), zeros(ComplexF64, n, n), zeros(ComplexF64, n, n, nq),
        zeros(ComplexF64, nq), falses(nq), zeros(Int, m), zeros(Int, n),
        zeros(ComplexF64, nq), zeros(ComplexF64, n, n, nq),
        zeros(ComplexF64, k, k),
        zeros(ComplexF64, isempty(options.dump) && !bf_check_rows(options) && !options.c2_buffer ? 0 : nq*m*m),
        isempty(options.dump) || k == 0 ? nothing : BFRowSelection(m÷2), BFRebuildStats(),
        false, false, false)
end

function bf_save_reference!(check, u)
    copyto!(check.old_reference, u.reference)
    copyto!(check.old_labels, u.labels)
    copyto!(check.old_pf, u.pf)
    copyto!(check.old_inverse, u.inverse)
    u.pair === nothing || copyto!(check.old_pair, u.pair.reference)
    return nothing
end

function bf_check_snapshot!(check, u, cache, mask, hop)
    bf_anchor!(u, cache, mask, cache.data.modpara.nsite)
    bf_save_reference!(check, u)
    if hop && !isempty(check.options.dump)
        cfg = gc_config!(check, mask)
        bf_slater!(check, cfg, length(u.labels), cache.data.modpara.nsite)
        copyto!(check.old_slater, check.slater)
    end
    return nothing
end

function bf_check_reject!(check, u, mask)
    u.anchor == mask && u.reference == check.old_reference && u.labels == check.old_labels &&
        isequal(u.pf, check.old_pf) && isequal(u.inverse, check.old_inverse) &&
        (u.pair === nothing || isequal(u.pair.reference, check.old_pair)) ||
        error("BackFlow rejection changed the accepted configuration, Pfaffian or inverse")
    return nothing
end

function bf_check_rebuild!(check, proposed)
    cfg = gc_config!(check, proposed)
    bf_slater!(check, cfg, length(check.old_labels), check.data.modpara.nsite)
    return bf_check_factor!(check)
end

function bf_check_factor!(check)
    n = length(check.old_labels)
    for q in eachindex(check.pf)
        check.pf[q], check.regular[q] = gc_component!(check, check.config.ele_idx, n, q, check)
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
    check.anti && check.options.check_pf && check.options.rank == 0 || return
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
        for (i, b) in enumerate(u.trial)
            k = u.positions[b+1]
            old = check.old_slater[a*2L+b+1]
            trial = j != 0 ? u.columns[i,j,1] : k != 0 ? -u.columns[r,k,1] : old
            full = gc_slater(check, 1, a, b)
            stats.candidate_slater = max(stats.candidate_slater, abs(trial-full))
        end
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

# FSZ proposals are evaluated in the original label order. Check the
# selected columns and all omitted entries against independent Slater
# tables before a trial can overwrite the accepted labels.
function bf_check_fsz_columns!(check, u, current, proposed)
    n, L = length(u.labels), check.data.modpara.nsite
    opts = check.options
    compare_unchanged = opts.check_affected || opts.check_green
    if compare_unchanged
        cfg = gc_config!(check, current)
        bf_slater!(check, cfg, n, L)
        copyto!(check.old_slater, check.slater)
    end
    cfg = gc_config!(check, proposed)
    bf_slater!(check, cfg, n, L)
    for q in eachindex(u.pf), (r, a) in enumerate(u.trial)
        j = u.positions[a+1]
        for (i, b) in enumerate(u.trial)
            full = gc_slater(check, q, a, b)
            if j != 0 && (opts.check_green || opts.check_columns)
                u.columns[i,j,q] == full ||
                    error("BackFlow FSZ trial column mismatch qp=$(q-1) row=$(i-1) column=$(r-1)")
            elseif j == 0 && compare_unchanged && u.positions[b+1] == 0
                before = check.old_slater[((q-1)*2L+a)*2L+b+1]
                before == full ||
                    error("BackFlow FSZ omitted a changed pair qp=$(q-1) row=$(i-1) column=$(r-1)")
            end
        end
    end
    return nothing
end

function bf_check_fsz_pfs(pf, ref)
    for q in eachindex(pf, ref)
        err = bf_check_reldiff(pf[q], ref[q])
        err <= 1e-10 || error("BackFlow FSZ Pfaffian mismatch qp=$(q-1) error=$err")
    end
    return nothing
end

function bf_check_fsz_trial!(check, u, current, proposed, psi, force_pf=u.force_pf, profile=nothing)
    opts = check.options
    if bf_profile_enabled(profile) && (bf_check_rows(opts) ||
            (psi !== nothing && opts.check_pf && !force_pf))
        bf_materialize!(profile, profile.sampling ? 7 : 3)
    end
    bf_check_rows(opts) && bf_check_fsz_columns!(check, u, current, proposed)
    psi === nothing && return
    (opts.check_pf && !force_pf) || opts.check_columns || return
    if bf_check_rows(opts)
        # The column oracle has already materialized the candidate.
        bf_check_factor!(check)
    else
        bf_check_rebuild!(check, proposed)
    end
    bf_check_fsz_pfs(u.candidate, check.pf)
    if opts.check_pf && !force_pf
        full = zero(ComplexF64)
        for q in eachindex(check.pf)
            full += gc_weights(check)[q]*check.pf[q]
        end
        err = bf_check_reldiff(psi, full)
        err <= 1e-10 || error("BackFlow FSZ projected amplitude mismatch error=$err")
    end
    return nothing
end

function bf_check_fsz_inverse!(check, u, proposed, profile=nothing)
    # If both checks are active the independent inverse already belongs
    # to this trial. No other probe runs between proposal and acceptance.
    if (!check.options.check_pf || u.path === :pf_retry) && !check.options.check_columns
        bf_materialize!(profile, 7)
        bf_check_rebuild!(check, proposed)
    end
    bf_check_fsz_pfs(u.pf, check.pf)
    for q in eachindex(u.pf)
        check.regular[q] || error("BackFlow FSZ inverse reference is singular qp=$(q-1)")
        for j in axes(u.inverse,2), i in axes(u.inverse,1)
            err = bf_check_reldiff(u.inverse[i,j,q], check.inverse[i,j,q])
            err <= 1e-9 || error(
                "BackFlow FSZ inverse mismatch qp=$(q-1) row=$(i-1) column=$(j-1) error=$err",
            )
        end
    end
    return nothing
end

include("backflow_fsz_checks.jl")
