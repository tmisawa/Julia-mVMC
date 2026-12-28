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
function nbody_green(term, ip, idx, cfg, num, proj, data, state, all_complex, spins=nothing;
                     measurement=false)::ComplexF64
    nsite = data.modpara.nsite
    ne = data.modpara.nelec
    order = length(term.factors)
    if measurement
        # A number operator at the right end acts on the unmodified ket.
        # Stop at two factors so GreenFunc2 handles coinciding indices.
        while order > 2
            i, s, j, t = term.factors[order]
            (i == j && s == t) || break
            num[1+i+s*nsite] == 1 || return 0
            order -= 1
        end
        if 1 <= order <= 2
            return _nbody_short_green(term.factors, order, ip, idx, cfg, num, proj,
                                      data, state, all_complex, spins)
        end
    end
    # When the sources and targets are disjoint the order of the factors
    # also gives the order of the rows in the small Pfaffian update.
    disjoint = measurement && all_complex && 2order <= length(idx)
    original = LanczosElectronConfig(idx, cfg, num, proj)
    moved = original
    for k in order:-1:1
        i, s, j, t = term.factors[k]
        src = j + t * nsite + 1
        dst = i + s * nsite + 1
        moved.ele_num[src] == 1 || return 0
        disjoint &= num[src] == 1 && num[dst] == 0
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
    if disjoint && all(!iszero, sm.pf_m)
        _nbody_disjoint_pfaffians!(ws, sm, term.factors, order, moved.ele_idx,
                                   cfg, nsite, spins !== nothing)
        ip_new = calculate_ip_fcmp(ws.pf_m_temp, 1, stop, data; reduce = :none)
    elseif spins !== nothing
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

# C measures these operators with the ordinary one- and two-body kernels.
# Preserve the input factor order even if electron labels are permuted.
function _nbody_short_green(factors, order, ip, idx, cfg, num, proj, data, state, all_complex, spins)
    i, s, j, t = factors[1]
    if order == 1
        if spins === nothing
            return green_func1(i, j, s, ip, idx, cfg, num, proj, data, state;
                               all_complex, measurement=true)
        elseif s == t
            return green_func1_fsz(i, j, s, ip, idx, cfg, num, proj, spins, data, state)
        end
        return green_func1_fsz2(i, j, s, t, ip, idx, cfg, num, proj, spins, data, state)
    end
    k, u, l, v = factors[2]
    if spins === nothing
        return green_func2(i, j, k, l, s, u, ip, idx, cfg, num, proj, data, state;
                           all_complex, measurement=true)
    elseif s == t && u == v
        return green_func2_fsz(i, j, k, l, s, u, ip, idx, cfg, num, proj, spins, data, state)
    end
    return green_func2_fsz2(i, j, k, l, s, t, u, v, ip, idx, cfg, num, proj, spins, data, state)
end

# For m disjoint hops the Pfaffian ratio is a 2m by 2m skew update.
# Use the free inverse workspace for the proposed rows V and M⁻¹V. A
# shared source or target needs the general label bookkeeping above.
function _nbody_disjoint_pfaffians!(ws, sm, factors, m, idx, cfg, ns, fsz)
    n = length(idx)
    work = ws.pfapack_workspace.workspaces[1]
    B = view(work.buf_m_complex, 1:2m, 1:2m)
    V = view(ws.inv_m_temp, :, 1:m, 1)
    Y = view(ws.inv_m_temp, :, m+1:2m, 1)
    orbital(i) = fsz ? idx[i] : idx[i] + (i > n÷2 ? ns : 0)
    function label(k)
        _, _, j, t = factors[k]
        return cfg[1+j+t*ns] + 1 + (fsz ? 0 : t*(n÷2))
    end
    sign = isodd(m*(m-1)÷2) ? -1 : 1
    for q in eachindex(ws.pf_m_temp)
        base = (q-1)*n*n
        entry(i, j) = sm.inv_m[base+(i-1)*n+j]
        for k in 1:m
            row = (q-1)*(2ns)^2 + orbital(label(k))*(2ns)
            for i in 1:n
                V[i,k] = sm.slater_elm[row+orbital(i)+1]
            end
            for i in 1:n
                tmp = zero(ComplexF64)
                for j in 1:n
                    tmp += entry(i,j) * V[j,k]
                end
                Y[i,k] = tmp
            end
        end
        # Negate the upper triangle for the column-major factorization.
        # These contractions are transposes, without complex conjugation.
        for k in 1:m
            for l in k+1:m
                value = zero(ComplexF64)
                for i in 1:n
                    value += Y[i,l] * V[i,k]
                end
                B[k,l] = -(value + V[label(l),k])
                B[m+k,m+l] = -entry(label(k), label(l))
            end
            for l in 1:m
                B[k,l+m] = -Y[label(l),k]
            end
        end
        info = _ordinary_zsktf2_c_order!(B, work.iwork, Val(true))
        ratio = _full_skew_usable(info, B) ? utu2pfa(2m, B, 2m, work.iwork) : zero(ComplexF64)
        ws.pf_m_temp[q] = sign * ratio * sm.pf_m[q]
    end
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
