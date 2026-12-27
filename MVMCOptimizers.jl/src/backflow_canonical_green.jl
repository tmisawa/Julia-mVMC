# CalculateBFCanonicalPf is used by canonical antiparallel proposals and
# Green functions. The prepared state, reference amplitudes and independent
# N-body contractions always retain every projection.
struct BFCanonicalGreen
    complex::Bool
    energy_order::Int
    observable_order::Int
    zero_first::Bool
end

function bf_canonical_green(data, updates)
    data.i_flg_orbital_general == 0 && updates === nothing || return nothing
    target = get(ENV, "MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE", "")
    zero_first = haskey(ENV, "MVMC_BF_CANONICAL_PF_INJECT_ZERO")
    complex_order = target == "complex1" ? 1 : target == "complex2" ? 2 : 0
    real_order = target == "real1" ? 1 : target == "real2" ? 2 : 0
    zero_first || complex_order != 0 || real_order != 0 || return nothing
    complex = get_all_complex_flag(data)
    # The observable loop in C uses complex arithmetic for both modes.
    return BFCanonicalGreen(complex, complex ? complex_order : real_order, complex_order,
                            zero_first)
end

function bf_green_failure(check, kind, order, index, size)
    target = kind === :observable ? check.observable_order : check.energy_order
    order == target || return
    context = if kind === :observable
        "observable Green function"
    elseif kind === :diagnostic
        "Green$size diagnostic"
    else
        arithmetic = check.complex ? "complex" : "real"
        terms = size == 1 ? "Transfer" : "two-body"
        "Hamiltonian $arithmetic $terms"
    end
    error("BackFlow canonical Green evaluation failed: context=$context status=3 term=$index")
end

# Materialize only the surviving projections. Neither read nor replace the
# ordinary amplitude for this mask, which is shared by other estimators.
function bf_zero_first!(cache, next, ranks=1)
    n = count_ones(next)
    L = cache.data.modpara.nsite
    weights = gc_weights(cache)
    if length(weights) <= ranks || gc_projected_zero(cache, next, n)
        return zero(ComplexF64), 0.0
    end
    cfg = gc_config!(cache, next)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    bf_slater!(cache, cfg, n, L)
    ip = zero(ComplexF64)
    # Sampling distributes the projections. Green functions always use
    # one full range. Skip the first component of each nonempty range.
    for rank in 0:ranks-1
        lo, hi = split_loop(length(weights), rank, ranks)
        for q in lo+2:hi
            pf, _ = bf_pair_factor!(cache.backflow.pair, cache.slater, cfg.ele_idx, L, q)
            ip += weights[q]*pf
        end
    end
    return ip, log_proj_val(cfg.ele_proj_cnt, cache.data)
end

# In H² the outer hop is a full rebuild. Only the inner local-energy Green
# functions are subject to the zero-component injection.
function bf_green_lanczos!(cache, mask)
    d = cache.data
    base = gc_amplitude!(cache, mask)
    h1 = gc_local_energy(cache, mask, base)
    h2 = _lanczos_hamiltonian0(d, gc_config!(cache, mask))*h1
    for t in d.transfer_terms
        ops = gc_pair(d.modpara.nsite, t.site1, t.spin1, t.site2, t.spin2)
        next, sign = fock_apply(mask, ops)
        iszero(sign) && continue
        outer = if next == mask
            h1
        else
            candidate = gc_amplitude!(cache, next)
            iszero(candidate[1]) && return h1, complex(NaN)
            ratio = sign*conj(exp(candidate[2]-base[2])*candidate[1]/base[1])
            ratio*gc_local_energy(cache, next, candidate)
        end
        h2 -= t.value*outer
    end
    return h1, h2
end
