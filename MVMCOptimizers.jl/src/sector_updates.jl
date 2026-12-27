# Fixed-particle t-J and doublon-only proposals and stored SR measurements
# use the same Pfaffian kernels and particle order as the ordinary sampler.
mutable struct SectorUpdates{T}
    state::VMCOptimizationState
    pf::Vector{T}
    idx::Vector{Int}
    spin::Vector{Int}
    counts::Vector{Int}
    logip::Float64
    accepted::Int
    regular::Bool
end

function sector_updates(cache, state, chain)
    d = cache.data
    p = d.modpara
    p.nex_update_path in 4:6 && iszero(p.lanczos_guide_eps) || return nothing
    # The small-system amplitude cache already covers the configuration space,
    # except that reweighting needs an independent running amplitude.
    2p.nsite <= GC_CACHE_BITS && p.reweight == 0 && return nothing
    idx, _, num, _, spin = chain
    m = state.slater_matrix
    if !get_all_complex_flag(d)
        copy_complex_realpart!(m.slater_elm_real, m.slater_elm, length(m.slater_elm))
    end
    counts = similar(cache.config.ele_proj_cnt)
    make_proj_cnt!(counts, num, d)
    pf = similar(get_all_complex_flag(d) ? m.pf_m : m.pf_m_real)
    return SectorUpdates(state, pf, copy(idx), copy(spin), counts, -Inf, 0, false)
end

function sector_logip(pf::Vector{T}, d) where {T}
    ip = T === Float64 ? calculate_ip_real(pf, 1, length(pf)+1, d) :
                         calculate_ip_fcmp(pf, 1, length(pf)+1, d)
    return T === Float64 ? reference_log(abs(ip)) : real(reference_clog(ip))
end

function sector_matrix!(cache, state, idx, spins, stop, ::Type{T}) where {T}
    if cache.anti
        f = T === Float64 ? calculate_m_all_real! : calculate_m_all_fcmp!
        info = f(idx, 1, stop, cache.data, state)
    else
        f = T === Float64 ? calculate_m_all_fsz_real! : calculate_m_all_fsz!
        info = f(idx, spins, 1, stop, cache.data, state)
    end
    m = state.slater_matrix
    pf = T === Float64 ? m.pf_m_real : m.pf_m
    return iszero(info) && all(x -> isfinite(x) && !iszero(x), pf)
end

function sector_rebuild!(u::SectorUpdates{T}, cache, mask) where {T}
    d = cache.data
    u.accepted = 0
    u.regular = sector_matrix!(cache, u.state, u.idx, u.spin, length(u.pf)+1, T)
    m = u.state.slater_matrix
    pf = T === Float64 ? m.pf_m_real : m.pf_m
    if u.regular
        u.logip = sector_logip(pf, d)
        u.regular = isfinite(u.logip)
        u.regular && return u.logip + log_proj_val(u.counts, d)
    end
    # A singular component need not make the projected wave function vanish.
    # Use a full amplitude until another accepted state has regular inverses.
    return canonical_log_amplitude(cache, mask)
end

function sector_candidate!(u::SectorUpdates{T}, cache, a, s, b, t) where {T}
    stop = length(u.pf)+1
    d = cache.data
    if cache.anti
        if b < 0
            f = T === Float64 ? calculate_new_pf_m2_real! : calculate_new_pf_m2!
            f(a, s, u.pf, u.idx, 1, stop, d, u.state)
        else
            f = T === Float64 ? calculate_new_pf_m_two2_real! : calculate_new_pf_m_two2!
            f(a, s, b, t, u.pf, u.idx, 1, stop, d, u.state)
        end
    elseif b < 0
        f = T === Float64 ? calculate_new_pf_m2_fsz_real! : calculate_new_pf_m_fsz!
        f(a, t, u.pf, u.idx, u.spin, 1, stop, d, u.state)
    else
        f = T === Float64 ? calculate_new_pf_m_two2_fsz_real! : calculate_new_pf_m_two_fsz!
        f(a, s, b, t, u.pf, u.idx, u.spin, 1, stop, d, u.state)
    end
    return sector_logip(u.pf, d)
end

# The accepted inverse update computes the persistent Pfaffians. The
# candidate values supply the Metropolis ratio and stored log amplitude.
function sector_accept!(u::SectorUpdates{T}, cache, a, s, b, t, i, j) where {T}
    stop = length(u.pf)+1
    d = cache.data
    if cache.anti
        if b < 0
            f = T === Float64 ? update_m_all_real! : update_m_all!
            f(a, s, u.idx, 1, stop, d, u.state)
        else
            # A pair starts at one site. An exchange starts at two sites.
            f = T === Float64 ? update_m_all_two_real! : update_m_all_two!
            f(a, s, b, t, i, d.modpara.nex_update_path == 6 ? i : j,
              u.idx, 1, stop, d, u.state)
        end
    elseif b < 0
        f = T === Float64 ? update_m_all_fsz_real! : update_m_all_fsz!
        f(a, t, u.idx, u.spin, 1, stop, d, u.state)
    else
        f = T === Float64 ? update_m_all_two_fsz_real! : update_m_all_two_fsz!
        f(a, s, b, t, i, j, u.idx, u.spin, 1, stop, d, u.state)
    end
    return nothing
end

function sector_trial!(u, cache, chain, proposed, logold, rng, a, s, i, j, b=-1, t=s)
    d = cache.data
    p = d.modpara
    copyto!(u.idx, chain[1])
    if cache.anti
        u.idx[a+s*p.nelec+1] = j
        b < 0 || (u.idx[b+t*p.nelec+1] = p.nex_update_path == 6 ? j : i)
    else
        copyto!(u.spin, chain[5])
        u.idx[a+1] = j
        if b < 0
            u.spin[a+1] = t
        else
            u.idx[b+1] = i
        end
    end
    cfg = gc_config!(cache, proposed)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, d)
    logip = u.regular ? sector_candidate!(u, cache, a, s, b, t) : -Inf
    incremental = isfinite(logip) && all(x -> isfinite(x) && !iszero(x), u.pf)
    if incremental
        change = log_proj_ratio(cfg.ele_proj_cnt, u.counts, d) + logip - u.logip
    else
        change = canonical_log_amplitude(cache, proposed) - logold
    end
    ratio = exp(2change)
    draw = rng_real2(rng)
    isfinite(ratio) && ratio > draw || return logold, false
    copyto!(u.counts, cfg.ele_proj_cnt)
    u.accepted += 1
    if !incremental || u.accepted > p.nsite
        return sector_rebuild!(u, cache, proposed), true
    end
    sector_accept!(u, cache, a, s, b, t, i, j)
    u.logip = logip
    return logip + log_proj_val(u.counts, d), true
end
