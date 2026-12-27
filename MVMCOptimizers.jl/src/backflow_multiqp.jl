# Canonical non-FSZ sampling caches the projected amplitude in sorted
# Fock order. Its Slater table is scratch, not an accepted inverse. Audit
# the persistent state (labels, occupations and cached amplitudes) against
# an independent full factorization for each valid trial.
mutable struct BFMultiQPAudit
    reference::BFUpdateCheck
    labels::Vector{Int}
    positions::Vector{Int}
    inject::Bool
    checked::Int
    accepted::Int
    injected::Int
    failures::Int
end

function bf_multiqp_audit(cache, chain)
    cache.anti && cache.backflow !== nothing && cache.backflow.updates === nothing ||
        return nothing
    inject = get(ENV, "MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE", "") == "1"
    inject || get(ENV, "MVMC_BF_MULTI_QP_STATE_CHECK", "") == "1" || return nothing
    reference = BFUpdateCheck(cache.data, BFCheckOptions())
    return BFMultiQPAudit(reference, copy(chain[1]), similar(chain[2]), inject, 0, 0, 0, 0)
end

# Compare both directions of the site/particle map. A consistent mask
# alone would not detect a permuted particle label on a rejected move.
function bf_multiqp_state(audit, chain, mask)
    idx, cfg, num, _, spin = chain
    idx == audit.labels || return false
    pos = fill!(audit.positions, -1)
    L, m = length(cfg)÷2, length(idx)÷2
    for (a, i) in enumerate(idx)
        s = (a-1)÷m
        0 <= i < L && spin[a] == s || return false
        pos[i+1+s*L] == -1 || return false
        pos[i+1+s*L] = (a-1)%m
    end
    cfg == pos || return false
    return all(i -> num[i] == (pos[i] >= 0) == fock_occupied(mask, i-1), eachindex(num))
end

function bf_multiqp_rebuild!(audit, mask)
    ref = audit.reference
    cfg = gc_config!(ref, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, ref.data)
    bf_slater!(ref, cfg, length(audit.labels), ref.data.modpara.nsite)
    bf_check_factor!(ref)
    ip = zero(ComplexF64)
    for (q, weight) in enumerate(gc_weights(ref))
        ip += weight*ref.pf[q]
    end
    return ip, log_proj_val(cfg.ele_proj_cnt, ref.data)
end

function bf_multiqp_trial!(audit, cache, chain, mask, proposed, logold, rng, hop, ranks, tx=nothing)
    audit.checked += 1
    if hop && audit.inject && iszero(audit.injected)
        # Fail the first completed hopping proposal. Drop the trial
        # and repeat the full calculation before taking a single draw.
        gc_amplitude!(cache, proposed)
        delete!(cache.amplitudes, proposed)
        audit.injected += 1
    end
    reference = bf_multiqp_rebuild!(audit, proposed)
    lognew, accepted = canonical_trial!(nothing, cache, mask, proposed, logold, rng, hop, 0, ranks, tx)
    trial = gc_amplitude!(cache, proposed)
    if !bf_multiqp_state(audit, chain, mask) || trial != reference ||
       canonical_log_amplitude(cache, mask) != logold
        audit.failures += 1
    end
    return lognew, accepted
end

function bf_multiqp_commit!(audit, chain, mask, accepted, hop, a, i, j, s, b, t)
    if accepted
        audit.accepted += 1
        m = length(audit.labels)÷2
        audit.labels[a+1+s*m] = j
        hop || (audit.labels[b+1+t*m] = i)
    end
    bf_multiqp_state(audit, chain, mask) || (audit.failures += 1)
    return nothing
end

function bf_multiqp_report(io, audit, ranks)
    # Julia samples a split chain once. C reports totals over the ranks
    # executing those same proposals, including ranks with no local QP.
    checked = audit.checked
    accepted = audit.accepted
    rejected = checked - accepted
    @printf(io, "BF multi-QP sample state audit checked:%d accepted:%d rejected:%d injected:%d failures:%d\n",
            checked*ranks, accepted*ranks, rejected*ranks, audit.injected*ranks,
            audit.failures*ranks)
    accepted > 0 && rejected > 0 && iszero(audit.failures) &&
        (!audit.inject || audit.injected > 0) || error("BackFlow multi-QP sampler state audit failed")
    return nothing
end
