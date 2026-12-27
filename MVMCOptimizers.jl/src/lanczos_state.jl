# C mVMC's state checks use local worker buffers and treat every nonempty
# setting other than "0" as enabled. Preserve signed zeros and NaN payloads.
lanczos_check_enabled(name) = get(ENV, name, "") ∉ ("", "0")

function capture_lanczos_state!(saved, current)
    saved === nothing && return map(copy, current)
    for (name, values) in pairs(current)
        copyto!(saved[name], values)
    end
    return saved
end

function check_lanczos_state(saved, current, sample)
    for (name, values) in pairs(current)
        before = saved[name]
        size(before) == size(values) &&
            reinterpret(UInt8, vec(before)) == reinterpret(UInt8, vec(values)) ||
            error("Lanczos changed $name at sample $sample")
    end
    return nothing
end

function lanczos2_state(idx, cfg, num, counts, slater, complex_mode)
    pf = complex_mode ? slater.pf_m : slater.pf_m_real
    inverse = complex_mode ? slater.inv_m : slater.inv_m_real
    return (; idx, cfg, num, counts, pf, inverse)
end

# The canonical sampler stores masks. Reconstruct the occupied rows after
# visiting intermediate states, since unoccupied rows are scratch space.
function canonical_lanczos_state(cache, mask)
    data = cache.data
    L = data.modpara.nsite
    n = count_ones(mask)
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, data)
    basis = cache.backflow
    basis === nothing || bf_slater!(cache, cfg, n, L)
    idx = view(cfg.ele_idx, 1:n)
    pairing = [cache.slater[(q-1)*(2L)^2 + i*2L + j+1]
               for i in idx, j in idx, q in eachindex(gc_weights(cache))]
    channels = basis === nothing ? Bool[] : collect(basis.active)
    return (; idx, num=cfg.ele_num, counts=cfg.ele_proj_cnt, channels, pairing)
end

# Only the leader retains the chain for the next bin. Its stored particles
# and any persistent update matrices must survive the entire measurement.
function lanczos_chain_state(cache, burn)
    burn === nothing && return NamedTuple()
    idx, cfg, num, _, spin = last(burn)
    state = (; idx, cfg, num, spin)
    u = cache.backflow === nothing ? nothing : cache.backflow.updates
    u === nothing && return state
    return (; state..., labels=u.labels, reference=u.reference, pf=u.pf, inverse=u.inverse)
end
