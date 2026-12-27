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
    hopping::BFPfCounts
    exchange::BFPfCounts
end

bf_debug_switch(name) = occursin(r"^\s*[+-]?0*[1-9]", get(ENV, name, ""))

function bf_check_options(ctx, path)
    path === :legacy || return nothing
    bcast_scalar(ctx, Int(bf_debug_switch("MVMC_BF_PF_UPDATE_CHECK"))) == 1 || return nothing
    rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    return BFCheckOptions(rank, BFPfCounts(), BFPfCounts())
end

# Keep the oracle separate from both the channel cache and the low-rank
# workspace. No trial or check may alter the accepted inverse on rejection.
struct BFUpdateCheck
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
        zeros(ComplexF64, nq), zeros(ComplexF64, n, n, nq))
end

function bf_check_snapshot!(check, u, cache, mask)
    bf_anchor!(u, cache, mask, cache.data.modpara.nsite)
    copyto!(check.old_reference, u.reference)
    copyto!(check.old_labels, u.labels)
    copyto!(check.old_pf, u.pf)
    copyto!(check.old_inverse, u.inverse)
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

function bf_check_legacy!(check, u, proposed, psi, hop, accepted)
    counts = hop ? check.options.hopping : check.options.exchange
    counts.proposals += 1
    counts.accepts += accepted
    counts.rejects += !accepted
    bf_check_rebuild!(check, proposed)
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
    check.options.rank == 0 || return
    label = get_all_complex_flag(check.data) ? "complex" : "real"
    h, e = check.options.hopping, check.options.exchange
    @printf(io, "info: BF pf-update check (%s, rank=0): hopping proposal=%d accept=%d reject=%d maxdev=%.3e; exchange proposal=%d accept=%d reject=%d maxdev=%.3e (tolerance warnings hopping=%d exchange=%d)\n",
        label, h.proposals, h.accepts, h.rejects, h.maxdev,
        e.proposals, e.accepts, e.rejects, e.maxdev, h.warnings, e.warnings)
    return nothing
end
