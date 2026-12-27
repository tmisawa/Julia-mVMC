# NLanczosStep=2. Work in the canonical occupation basis, with all up-spin
# orbitals preceding down-spin orbitals. Cache H^k ψ, never H^k ψ / ψ at
# intermediate configurations. Even an exact node can have nonzero Hψ.
function validate_lanczos2(data)
    p = data.modpara
    p.vmc_calc_mode == 1 && p.lanczos_mode == 1 ||
        throw(ArgumentError("NLanczosStep=2 requires PhysCal and NLanczosMode=1"))
    p.nex_update_path in (0, 2) || throw(ArgumentError("unsupported Lanczos2 update path"))
    !has_rbm_terms(data) &&
    isempty(data.pair_hop_terms) &&
    isempty(data.inter_all_terms) &&
    isempty(data.nbody_inter_all) &&
    isempty(data.nbody_g) || throw(
        ArgumentError("Lanczos2 does not support RBM, PairHop, InterAll or N-body terms"),
    )
    if p.nex_update_path == 2
        p.nsite == p.nlocspin == 2p.nelec &&
        p.two_sz == 0 &&
        isempty(data.transfer_terms) &&
        (p.lanczos_step == 1 || get_n_qp_full(data) == 1) || throw(
            ArgumentError("Lanczos2 Exchange requires pure spins, 2Sz=0 and NQPFull=1"),
        )
    elseif !isempty(data.exchange_terms)
        throw(ArgumentError("Lanczos2 Exchange requires NExUpdatePath=2"))
    end
end

struct LanczosPowerCache{K}
    powers::NTuple{4,Dict{K,ComplexF64}}
    config::LanczosElectronConfig
    reference::Vector{Int}
    # Bits that must be full, must be empty, and determine fermion parity.
    moves::Vector{Tuple{K,K,K,ComplexF64}}
end

function LanczosPowerCache(data)
    n = data.modpara.nsite
    K = n <= 32 ? UInt64 : n <= 64 ? UInt128 : BigInt
    cfg, moves = _power_setup(K, data)
    return LanczosPowerCache(ntuple(_ -> Dict{K,ComplexF64}(), 4), cfg,
                             copy(cfg.ele_proj_cnt), moves)
end

function _power_setup(::Type{K}, data) where {K}
    n = data.modpara.nsite
    moves = Tuple{K,K,K,ComplexF64}[]
    bit(i) = one(K) << i
    between(i, j) = i == j ? zero(K) : bit(max(i, j)) - bit(min(i, j)+1)
    for t in data.transfer_terms, s in _lanczos_transfer_spins(t)
        i, j = t.site1+s*n, t.site2+s*n
        push!(moves, (bit(j), i == j ? zero(K) : bit(i), between(i, j), -t.value))
    end
    for t in data.exchange_terms, (i, j) in ((t.site1, t.site2), (t.site2, t.site1))
        parity = between(i, j)
        push!(
            moves,
            (bit(j) | bit(i+n), bit(i) | bit(j+n), parity | (parity << n), t.value),
        )
    end
    counts = zeros(Int, MVMCExpertModeParsers.projection_layout(data).n_proj)
    cfg = LanczosElectronConfig(
        zeros(Int, 2data.modpara.nelec),
        Int[],
        zeros(Int, 2n),
        counts,
    )
    return cfg, moves
end

function _power_config!(cache, mask, n)
    cfg = cache.config
    label = 0
    for i = 0:(2n-1)
        occupied = fock_occupied(mask, i)
        cfg.ele_num[i+1] = occupied
        if occupied
            label += 1
            cfg.ele_idx[label] = i < n ? i : i - n
        end
    end
    return cfg
end

function _power_overlap!(cfg, data, state, all_complex)
    ws = state.workspace
    sm = state.slater_matrix
    work = ws.pfapack_workspace.workspaces[1]
    if all_complex
        pf = ws.pf_m_temp
        _full_pfaffians!(
            pf,
            work.buf_m_complex,
            sm.slater_elm,
            work.iwork,
            cfg.ele_idx,
            data.modpara.nsite,
        )
        return calculate_ip_fcmp(pf, 1, length(pf)+1, data; reduce = :none), pf
    else
        pf = ws.pf_m_real_temp
        _full_pfaffians!(
            pf,
            work.buf_m_real,
            sm.slater_elm_real,
            work.iwork,
            cfg.ele_idx,
            data.modpara.nsite,
        )
        return calculate_ip_real(pf, 1, length(pf)+1, data; reduce = :none), pf
    end
end

function _power_amplitude!(cache, cfg, data, state, all_complex)
    _lanczos_recompute_proj_cnt!(cfg, data)
    z = proj_ratio(cfg.ele_proj_cnt, cache.reference, data)
    ip, _ = _power_overlap!(cfg, data, state, all_complex)
    return z * conj(ip)
end

function _power!(cache, mask, order, data, state, all_complex)::ComplexF64
    table = cache.powers[order+1]
    cached = get(table, mask, nothing)
    cached === nothing || return cached
    cfg = _power_config!(cache, mask, data.modpara.nsite)
    if order == 0
        value = _power_amplitude!(cache, cfg, data, state, all_complex)
    else
        # Only read cfg before recursing. Children reuse the same scratch.
        diagonal = _lanczos_hamiltonian0(data, cfg)
        value = diagonal * _power!(cache, mask, order-1, data, state, all_complex)
        for (src, dst, parity, coefficient) in cache.moves
            mask & src == src && iszero(mask & dst) || continue
            next = iszero(dst) ? mask : xor(mask, src | dst)
            signed = isodd(count_ones(mask & parity)) ? -coefficient : coefficient
            value += signed * _power!(cache, next, order-1, data, state, all_complex)
        end
    end
    isfinite(value) || error("Nonfinite power-Lanczos amplitude")
    table[mask] = value
    return value
end

include("lanczos2_audit.jl")

function lanczos_powers!(
    cache::LanczosPowerCache{K},
    num,
    data,
    state,
    all_complex,
    audit=nothing,
    ip=nothing,
    energy=nothing,
) where {K}
    mask = zero(K)
    for i in eachindex(num)
        num[i] == 1 && (mask |= one(K) << (i-1))
    end
    # Bound storage between samples. Reference counts cancel in all ratios.
    if length(cache.powers[1]) > 65536
        foreach(empty!, cache.powers)
    end
    if isempty(cache.powers[1])
        make_proj_cnt!(cache.reference, num, data)
    end
    psi = _power!(cache, mask, 0, data, state, all_complex)
    iszero(psi) && error("Zero amplitude at a sampled Lanczos configuration")
    h2 = _power!(cache, mask, 2, data, state, all_complex) / psi
    h3 = _power!(cache, mask, 3, data, state, all_complex) / psi
    if audit !== nothing
        audit.guard && lanczos2_guard!(audit, cache, mask, ip, data, state, all_complex)
        audit.exchange && lanczos2_exchange!(audit, cache, mask, ip, psi, (energy, h2, h3),
                                              data, state, all_complex)
    end
    return h2, h3
end

include("lanczos_moments.jl")
