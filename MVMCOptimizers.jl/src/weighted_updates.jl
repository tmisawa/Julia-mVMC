function validate_update_weights(data)
    weights = data.update_weights
    weights === nothing && return
    p = data.modpara
    p.nex_update_path == 2 ||
        throw(ArgumentError("InUpdateWeight requires NExUpdatePath=2"))
    if weights[2] > 0 || weights[3] > 0
        p.two_sz == -1 && data.i_flg_orbital_general != 0 ||
            throw(ArgumentError("spin flips require 2Sz=-1 and general orbitals"))
    end
    if weights[3] > 0
        p.nsite >= 2 &&
        p.nsite == p.nlocspin == 2 * p.nelec &&
        all(==(1), get_loc_spn_array(data)) || throw(
            ArgumentError("PairSpinFlip requires a spin-1/2 model with one spin per site"),
        )
    end
end

@inline function weighted_update(weights, draw)
    draw < weights[1] && return EXCHANGE
    draw < weights[1] + weights[2] && return LOCALSPINFLIP
    # The normalized sum can round below one. Never select a zero-weight move.
    weights[3] > 0 && return PAIRSPINFLIP
    return weights[2] > 0 ? LOCALSPINFLIP : EXCHANGE
end

function try_pair_spin_flip!(
    data,
    state,
    pf::Vector{T},
    new_counts,
    old,
    first,
    stop,
    rng,
    ctx,
    block = nothing,
) where {T}
    ec = state.electron_config
    ec.counter[7] += 1
    idx, cfg, num, spn = ec.tmp_ele_idx, ec.tmp_ele_cfg, ec.tmp_ele_num, ec.tmp_ele_spn
    n = data.modpara.nsite
    a = rng_mod(rng, n)
    b = rng_mod(rng, n)
    while a == b
        b = rng_mod(rng, n)
    end
    s = spn[a+1]
    spn[b+1] == s || return false, old
    t = 1 - s
    i, j = idx[a+1], idx[b+1]
    # Both sites remain singly occupied, so charge projection counts are unchanged.
    update_ele_config_fsz!(a, i, i, s, t, idx, cfg, num, spn, n)
    spin = !isempty(data.spinjastrow_params)
    spin && update_proj_cnt_fsz!(i, i, s, t, new_counts, ec.tmp_ele_proj_cnt, num, data)
    update_ele_config_fsz!(b, j, j, s, t, idx, cfg, num, spn, n)
    spin && update_proj_cnt_fsz!(j, j, s, t, new_counts, new_counts, num, data)
    if block === nothing
        propose! =
            T === Float64 ? calculate_new_pf_m_two2_fsz_real! : calculate_new_pf_m_two_fsz!
        propose!(a, t, b, t, pf, idx, spn, first, stop, data, state)
    else
        block_propose!(block, pf, idx, spn, a + 1)
    end
    log_ip = T === Float64 ? calculate_log_ip_real : calculate_log_ip_fcmp
    candidate = log_ip(pf, first, stop, data; ctx, reduce = :comm1)
    log_ratio = spin ? log_proj_ratio(new_counts, ec.tmp_ele_proj_cnt, data) : 0.0
    weight = _sampler_exp(2 * (log_ratio + real(candidate - old)))
    draw = rng_real2(rng)
    if isfinite(weight) && weight > draw
        status = if block === nothing
            # The ordinary exchange update assumes unchanged spin labels.
            rebuild! = T === Float64 ? calculate_m_all_fsz_real! : calculate_m_all_fsz!
            rebuild!(idx, spn, first, stop, data, state)
        else
            block_accept!(block, pf)
            0
        end
        # Empty projection slices have no block but join the same collective.
        _comm1_max_status(ctx, status) == 0 || error("PairSpinFlip factorization failed")
        spin && copyto!(ec.tmp_ele_proj_cnt, new_counts)
        ec.counter[8] += 1
        return true, candidate
    end
    revert_ele_config_fsz!(b, j, j, s, t, idx, cfg, num, spn, n)
    revert_ele_config_fsz!(a, i, i, s, t, idx, cfg, num, spn, n)
    return false, old
end
