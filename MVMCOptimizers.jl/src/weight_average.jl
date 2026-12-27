"""
Weighted Average Functions

Calculate weighted averages for energy and SR optimization data.
"""

# Wc is stored as a complex number. A rounded reciprocal obtained from
# its squared norm can change SR-CG convergence for a reweighted chain.
inverse_sample_weight(wc) = _ordinary_complex_divide(one(ComplexF64), wc)

"""
    weight_average_we!(state::VMCOptimizationState)

Calculate weighted average of energy.
Equivalent to C's `WeightAverageWE()`.

Normalizes Wc, Etot, Etot2, Sztot, Sztot2 by Wc.
"""
function weight_average_we!(state::VMCOptimizationState)
    if abs(state.energy.wc) < 1e-15
        @warn "Weight Wc is too small: $(state.energy.wc), etot=$(state.energy.etot)"
        return
    end

    # Debug: Check if etot is zero before normalization
    if abs(state.energy.etot) < 1e-15
        @warn "Etot is zero before normalization: wc=$(state.energy.wc), etot=$(state.energy.etot)" maxlog=3
    end

    inv_w = inverse_sample_weight(state.energy.wc)
    state.energy.etot *= inv_w
    state.energy.etot2 *= inv_w
    state.energy.sztot *= inv_w
    state.energy.sztot2 *= inv_w
end

"""
    weight_average_we!(ctx, state)

C `WeightAverageWE(comm_parent)`: rank-local `Wc`, `Etot`, `Etot2`, `Sztot`,
`Sztot2` を comm0 で allreduce してから、全 rank が global `Wc` で正規化する。
serial context では既存の `weight_average_we!(state)` と同一経路。
"""
function weight_average_we!(
    ctx::ParallelContext,
    state::VMCOptimizationState,
    diag_timer::CTimer = CTIMER_DISABLED,
)
    ctx.is_mpi || return weight_average_we!(state)
    buf = ComplexF64[
        state.energy.wc,
        state.energy.etot,
        state.energy.etot2,
        state.energy.sztot,
        state.energy.sztot2,
    ]
    ctimer_start!(diag_timer, 961)
    allreduce_sum!(ctx, buf; which = :comm0)
    ctimer_stop!(diag_timer, 961)
    ctimer_start!(diag_timer, 962)
    state.energy.wc = buf[1]
    if abs(state.energy.wc) < 1e-15
        is_output_rank(ctx) &&
            @warn "Weight Wc is too small after MPI allreduce: $(state.energy.wc), etot=$(buf[2])"
        ctimer_stop!(diag_timer, 962)
        return
    end
    inv_w = inverse_sample_weight(state.energy.wc)
    state.energy.etot = buf[2] * inv_w
    state.energy.etot2 = buf[3] * inv_w
    state.energy.sztot = buf[4] * inv_w
    state.energy.sztot2 = buf[5] * inv_w
    ctimer_stop!(diag_timer, 962)
    return
end

# C places HO directly after the active OO entries. MPI can change its
# reduction order with the message length, even if every local sum is equal.
# SROptData reserves two extra columns in OO. Exchange one with HO to get
# the same chunk boundaries without copying the whole overlap matrix.
function _swap_sr_ho!(oo, offset, ho)
    for i in eachindex(ho)
        oo[offset+i], ho[i] = ho[i], oo[offset+i]
    end
    return nothing
end

function _weight_average_sr!(ctx, state, diag_timer; all_complex, nsrcg)
    wc = state.energy.wc
    if abs(wc) < 1e-15
        is_output_rank(ctx) && @warn "Weight Wc is too small: $wc"
        return
    end
    sr = state.sr_opt
    oo = all_complex ? sr.sr_opt_oo : sr.sr_opt_oo_real
    ho = all_complex ? sr.sr_opt_ho : sr.sr_opt_ho_real
    n = active_sr_opt_oo_length(sr; all_complex, nsrcg)
    if ctx.is_mpi && ctx.size0 > 1
        ctimer_start!(diag_timer, 964)
        _swap_sr_ho!(oo, n, ho)
        ctimer_stop!(diag_timer, 964)
        ctimer_start!(diag_timer, 963)
        try
            allreduce_sum!(ctx, @view(oo[1:(n + length(ho))]); which = :comm0)
        finally
            ctimer_stop!(diag_timer, 963)
            ctimer_start!(diag_timer, 964)
            _swap_sr_ho!(oo, n, ho)
            ctimer_stop!(diag_timer, 964)
        end
    end
    ctimer_start!(diag_timer, 965)
    inv_w = real(inverse_sample_weight(wc))
    @views oo[1:n] .*= inv_w
    ho .*= inv_w
    ctimer_stop!(diag_timer, 965)
    return nothing
end

"""
    weight_average_sr_opt!([ctx,] state[, diag_timer]; nsrcg = false)

Normalize the active complex OO and HO sums by the global weight. With MPI,
reduce them together on comm0 as in C `WeightAverageSROpt`. SR-CG uses only
two columns of OO. Leave the remaining workspace and SROptO unchanged.
"""
weight_average_sr_opt!(state::VMCOptimizationState; nsrcg::Bool = false) =
    weight_average_sr_opt!(serial_context(), state; nsrcg)

function weight_average_sr_opt!(
    ctx::ParallelContext,
    state::VMCOptimizationState,
    diag_timer::CTimer = CTIMER_DISABLED;
    nsrcg::Bool = false,
)
    return _weight_average_sr!(ctx, state, diag_timer; all_complex = true, nsrcg)
end

"""
    weight_average_sr_opt_real!([ctx,] state[, diag_timer]; nsrcg = false)

Real-valued counterpart of `weight_average_sr_opt!`, following C
`WeightAverageSROpt_real`.
"""
weight_average_sr_opt_real!(state::VMCOptimizationState; nsrcg::Bool = false) =
    weight_average_sr_opt_real!(serial_context(), state; nsrcg)

function weight_average_sr_opt_real!(
    ctx::ParallelContext,
    state::VMCOptimizationState,
    diag_timer::CTimer = CTIMER_DISABLED;
    nsrcg::Bool = false,
)
    return _weight_average_sr!(ctx, state, diag_timer; all_complex = false, nsrcg)
end

"""
    weight_average_green_func!(state::VMCOptimizationState)

Calculate weighted average of Green's functions.
Equivalent to C's `WeightAverageGreenFunc()` in average.c.

Normalizes all Green's function arrays by Wc.
"""
function weight_average_green_func!(state::VMCOptimizationState)
    if state.phys_quantities === nothing
        return  # No physical quantities to average
    end

    if abs(state.energy.wc) < 1e-15
        @warn "Weight Wc is too small: $(state.energy.wc), cannot normalize Green's functions"
        return
    end

    phys = state.phys_quantities
    inv_w = inverse_sample_weight(state.energy.wc)

    # Normalize all Green's function arrays
    phys.phys_cis_ajs .*= inv_w
    phys.phys_cis_ajs_ckt_alt .*= inv_w
    phys.phys_cis_ajs_ckt_alt_dc .*= inv_w
    phys.phys_nbody .*= inv_w
    phys.phys_twist .*= inv_w
    phys.phys_lanczos_qqqq .*= inv_w
    phys.phys_lanczos_qcisajsq .*= inv_w
    phys.phys_lanczos_qcisajscktaltq .*= inv_w
    phys.phys_lanczos_qcisajscktaltq_dc .*= inv_w
end

"""
    weight_average_green_func!(ctx, state)

C `WeightAverageGreenFunc(comm_parent)`: Green-function accumulators are reduced
to rank0 only and normalized by global `Wc` there. Non-root ranks keep
unspecified local values, matching the C contract that only rank0 writes output.
"""
function weight_average_green_func!(ctx::ParallelContext, state::VMCOptimizationState)
    ctx.is_mpi || return weight_average_green_func!(state)
    state.phys_quantities === nothing && return
    if abs(state.energy.wc) < 1e-15
        is_output_rank(ctx) &&
            @warn "Weight Wc is too small: $(state.energy.wc), cannot normalize Green's functions"
        return
    end

    phys = state.phys_quantities
    reduce_sum_to_root!(ctx, phys.phys_cis_ajs; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_cis_ajs_ckt_alt; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_cis_ajs_ckt_alt_dc; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_nbody; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_twist; root = 0, which = :comm0)
    if !isempty(phys.lanczos_samples)
        # Each independent chain has a separate sample sequence. Keep rank
        # order for the block error estimate, including any skipped rows.
        samples = MPI.Gather(phys.lanczos_samples, ctx.comm0; root = 0)
        is_output_rank(ctx) && (phys.lanczos_samples = samples)
    end
    reduce_sum_to_root!(ctx, phys.phys_lanczos_qqqq; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_lanczos_qcisajsq; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_lanczos_qcisajscktaltq; root = 0, which = :comm0)
    reduce_sum_to_root!(ctx, phys.phys_lanczos_qcisajscktaltq_dc; root = 0, which = :comm0)

    if is_output_rank(ctx)
        inv_w = inverse_sample_weight(state.energy.wc)
        phys.phys_cis_ajs .*= inv_w
        phys.phys_cis_ajs_ckt_alt .*= inv_w
        phys.phys_cis_ajs_ckt_alt_dc .*= inv_w
        phys.phys_nbody .*= inv_w
        phys.phys_twist .*= inv_w
        phys.phys_lanczos_qqqq .*= inv_w
        phys.phys_lanczos_qcisajsq .*= inv_w
        phys.phys_lanczos_qcisajscktaltq .*= inv_w
        phys.phys_lanczos_qcisajscktaltq_dc .*= inv_w
    end
    return
end
