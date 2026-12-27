function validate_nbody(data)
    isempty(data.nbody_g) && isempty(data.nbody_inter_all) && return
    (isempty(data.nbody_inter_all) || data.modpara.lanczos_mode == 0) ||
        throw(ArgumentError("Lanczos with N-body terms requires run_mvmc_150"))
    isempty(data.nbody_inter_all) ||
        get_all_complex_flag(data) ||
        throw(ArgumentError("NBodyInterAll requires complex variational parameters"))
    data.i_flg_orbital_general != 0 && return
    for term in Iterators.flatten((data.nbody_g, data.nbody_inter_all))
        all(pair -> pair[2] == pair[4], term.factors) ||
            throw(ArgumentError("spin-changing N-body factors require general orbitals"))
    end
end

# Apply the rightmost factor first. Carry electron labels through every hop:
# exchanging two electrons permutes Pfaffian rows and columns, supplying the
# fermion sign even when the final occupation matches the initial one.
function nbody_green(term, ip, idx, cfg, num, proj, data, state, all_complex, spins=nothing)::ComplexF64
    nsite = data.modpara.nsite
    ne = data.modpara.nelec
    original = LanczosElectronConfig(idx, cfg, num, proj)
    moved = original
    for (i, s, j, t) in Iterators.reverse(term.factors)
        src = j + t * nsite + 1
        dst = i + s * nsite + 1
        moved.ele_num[src] == 1 || return 0
        src == dst && continue
        moved.ele_num[dst] == 0 || return 0
        if moved === original
            work = state.workspace.nbody_config
            if work === nothing
                work = _copy_lanczos_config(original)
                state.workspace.nbody_config = work
            else
                copyto!(work.ele_idx, idx)
                copyto!(work.ele_cfg, cfg)
                copyto!(work.ele_num, num)
            end
            if spins !== nothing
                # FSZ labels span both spins. Store the full spin-orbital index.
                for k in eachindex(idx)
                    work.ele_idx[k] += spins[k] * nsite
                end
            end
            moved = work
        end
        label = moved.ele_cfg[src]
        if spins === nothing
            moved.ele_idx[label+s*ne+1] = i
        else
            moved.ele_idx[label+1] = dst - 1
        end
        moved.ele_cfg[src] = -1
        moved.ele_cfg[dst] = label
        moved.ele_num[src] = 0
        moved.ele_num[dst] = 1
    end
    moved === original && return 1
    spins === nothing && moved.ele_idx == idx && return 1
    sector_state_allowed(data.modpara, moved.ele_num) || return 0
    _lanczos_recompute_proj_cnt!(moved, data)
    z = proj_rbm_ratio(moved.ele_proj_cnt, proj, moved.ele_num, num, data)
    ws = state.workspace
    sm = state.slater_matrix
    work = ws.pfapack_workspace.workspaces[1]
    stop = get_n_qp_full(data) + 1
    if spins !== nothing
        _full_pfaffians!(ws.pf_m_temp, work.buf_m_complex, sm.slater_elm,
                         work.iwork, moved.ele_idx, nsite, true)
        ip_new = calculate_ip_fcmp(ws.pf_m_temp, 1, stop, data; reduce = :none)
    elseif all_complex
        nbody_pfaffians!(
            ws.pf_m_temp,
            work.buf_m_complex,
            sm.slater_elm,
            work.iwork,
            moved.ele_idx,
            idx,
            data,
            state,
        )
        ip_new = calculate_ip_fcmp(ws.pf_m_temp, 1, stop, data; reduce = :none)
    else
        nbody_pfaffians!(
            ws.pf_m_real_temp,
            work.buf_m_real,
            sm.slater_elm_real,
            work.iwork,
            moved.ele_idx,
            idx,
            data,
            state,
        )
        ip_new = calculate_ip_real(ws.pf_m_real_temp, 1, stop, data; reduce = :none)
    end
    return conj(z * ip_new / ip)
end

# The number of distinct moved labels can be much smaller than the order.
# Use the existing one/two-hop updates, otherwise factor without an inverse.
function nbody_pfaffians!(pf::Vector{T}, mat, slater, piv, idx, old, data, state) where {T}
    ne = data.modpara.nelec
    a = findfirst(i -> idx[i] != old[i], eachindex(idx))
    b = findnext(i -> idx[i] != old[i], eachindex(idx), a + 1)
    stop = length(pf) + 1
    if b === nothing
        update = T === Float64 ? calculate_new_pf_m2_real! : calculate_new_pf_m2!
        s, ma = divrem(a - 1, ne)
        update(ma, s, pf, idx, 1, stop, data, state)
    elseif !any(i -> idx[i] != old[i], (b+1):length(idx))
        update2 = T === Float64 ? calculate_new_pf_m_two2_real! : calculate_new_pf_m_two2!
        s, ma = divrem(a - 1, ne)
        t, mb = divrem(b - 1, ne)
        update2(ma, s, mb, t, pf, idx, 1, stop, data, state)
    else
        _full_pfaffians!(pf, mat, slater, piv, idx, data.modpara.nsite)
    end
    return pf
end

function _fill_full_slater!(mat, slater, idx, sites, q, full_indices=false)
    ne = full_indices ? length(idx) : length(idx) ÷ 2
    n = length(idx)
    offset = (q - 1) * (2sites)^2
    for i = 1:n
        ri = idx[i] + (i > ne ? sites : 0)
        for j = 1:n
            rj = idx[j] + (j > ne ? sites : 0)
            mat[j, i] = -slater[offset+ri*2sites+rj+1]
        end
    end
    return mat
end

function _full_pfaffians!(pf::Vector{T}, mat, slater, piv, idx, sites, full_indices=false) where {T}
    n = length(idx)
    factor! = T === Float64 ? _ordinary_dsktf2_c_order! : _ordinary_zsktf2_c_order!
    for q in eachindex(pf)
        _fill_full_slater!(mat, slater, idx, sites, q, full_indices)
        # A singular projection component contributes zero to the sum.
        pf[q] = _full_skew_usable(factor!(mat, piv), mat) ? utu2pfa(n, mat, n, piv) : zero(T)
    end
    return pf
end
