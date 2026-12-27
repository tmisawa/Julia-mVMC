# Scaled fixed-number Krylov vectors. The conventional second-step
# estimator has its own unscaled tables and continues to use _power!.
struct FixedPowerCache{K}
    config::LanczosElectronConfig
    moves::Vector{Tuple{K,K,K,ComplexF64}}
    tables::NTuple{4,Dict{K,KrylovAmplitude}}
    components::Vector{KrylovAmplitude}
    rows::NTuple{3,PowerRow{K}}
end

function fixed_power_cache(data)
    n = data.modpara.nsite
    K = n <= 32 ? UInt64 : n <= 64 ? UInt128 : BigInt
    config, moves = _power_setup(K, data)
    return FixedPowerCache(
        config, moves, ntuple(_ -> Dict{K,KrylovAmplitude}(), 4),
        Vector{KrylovAmplitude}(undef, length(data.qp_weights.qp_full_weight)),
        ntuple(_ -> PowerRow(K), 3),
    )
end

function fixed_scaled_base!(cache, cfg, data, state, all_complex)
    _lanczos_recompute_proj_cnt!(cfg, data)
    projection = log_proj_val(cfg.ele_proj_cnt, data)
    isfinite(projection) || error("Nonfinite Lanczos projection")
    work = state.workspace.pfapack_workspace.workspaces[1]
    sm = state.slater_matrix
    if all_complex
        matrix, slater = work.buf_m_complex, sm.slater_elm
    else
        matrix, slater = work.buf_m_real, sm.slater_elm_real
    end
    weights = data.qp_weights.qp_full_weight::Vector{ComplexF64}
    for q in eachindex(weights, cache.components)
        _fill_full_slater!(matrix, slater, cfg.ele_idx, data.modpara.nsite, q)
        all(isfinite, matrix) || error("Nonfinite Lanczos Slater element")
        pf = power_pfaffian!(matrix, work.iwork)
        cache.components[q] = power_product(power_polar(weights[q]), pf)
    end
    return power_projection(power_sum(cache.components), projection)
end

function fixed_scaled_power!(cache, mask, order, data, state, all_complex)::KrylovAmplitude
    table = cache.tables[order+1]
    cached = get(table, mask, nothing)
    cached === nothing || return cached
    cfg = _power_config!(cache, mask, data.modpara.nsite)
    if order == 0
        return table[mask] = fixed_scaled_base!(cache, cfg, data, state, all_complex)
    end
    row = cache.rows[order]
    empty!(row.moves)
    diagonal = _lanczos_hamiltonian0(data, cfg)
    iszero(diagonal) || push!(row.moves, (mask, diagonal))
    for (src, dst, parity, coefficient) in cache.moves
        mask & src == src && iszero(mask & dst) || continue
        next = iszero(dst) ? mask : xor(mask, src | dst)
        signed = isodd(count_ones(mask & parity)) ? -coefficient : coefficient
        push!(row.moves, (next, signed))
    end
    value = power_apply!(row) do next
        fixed_scaled_power!(cache, next, order-1, data, state, all_complex)
    end
    return table[mask] = value
end
