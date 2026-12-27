# A mask fixes the occupied orbitals but loses the label order of the
# Pfaffian. In SR-CG, even roundoff from permuting the rows can affect the
# stopping test. Store just the spin-orbital of each label and the sampled
# log magnitude. Reconstruct the other arrays in rank-local scratch.
struct SectorVisit{K}
    mask::K
    orbitals::Vector{Int}
    log_amplitude::Float64
end

function sector_visit(mask, idx, spins, nsite, log_amplitude)
    return SectorVisit(mask, idx .+ nsite .* spins, log_amplitude)
end

function sector_scratch(data, state, all_complex)
    if !all_complex
        m = state.slater_matrix
        copy_complex_realpart!(m.slater_elm_real, m.slater_elm, length(m.slater_elm))
    end
    return (VMCMainCalScratch(state), MVMCExpertModeParsers.count_orbital_parameters(data))
end

function sector_measure!(cache, state, visit::SectorVisit, workspace, all_complex)
    d = cache.data
    p = d.modpara
    scratch, norb = workspace
    idx, spin = scratch.sample_ele_idx, scratch.sample_ele_spn
    num, cfg, counts = scratch.sample_ele_num, scratch.sample_ele_cfg, scratch.sample_ele_proj_cnt
    fill!(num, 0)
    fill!(cfg, -1)
    for (label, orbital) in enumerate(visit.orbitals)
        s, site = divrem(orbital, p.nsite)
        idx[label] = site
        cache.anti || (spin[label] = s)
        cfg[orbital+1] = cache.anti ? label-1-s*p.nelec : label-1
        num[orbital+1] = 1
    end
    make_proj_cnt!(counts, num, d)
    stop = get_n_qp_full(d) + 1
    m = state.slater_matrix
    T = all_complex ? ComplexF64 : Float64
    # Return to the occupation/cofactor path if one projection is singular.
    sector_matrix!(cache, state, idx, spin, stop, T) || return nothing
    ip = if all_complex
        calculate_ip_fcmp(m.pf_m, 1, stop, d)
    else
        copy_real_to_complex!(m.inv_m, m.inv_m_real, length(idx)^2 * (stop-1))
        copy_real_to_complex!(m.pf_m, m.pf_m_real, stop-1)
        ComplexF64(calculate_ip_real(m.pf_m_real, 1, stop, d))
    end
    isfinite(ip) && !iszero(ip) || return nothing
    weight = 1.0
    if p.reweight == 1
        log_measured = reference_log(reference_abs(ip)) + log_proj_val(counts, d)
        weight = reference_exp(2 * (log_measured - visit.log_amplitude))
        isfinite(weight) || error("Nonfinite measurement weight")
    end
    energy = if cache.anti
        calculate_hamiltonian(ip, idx, cfg, num, counts, d, state;
                              all_complex, main_cal_scratch=scratch)
    else
        calculate_hamiltonian_fsz(ip, idx, cfg, num, counts, spin, d, state; all_complex)
    end
    o = state.sr_opt.sr_opt_o
    fill!(o, 0)
    set_projection_diff!(o, counts, length(counts))
    first = 2length(counts) + 3
    last = first + 2norb - 1
    if norb > 0
        slater = @view o[first:last]
        if cache.anti
            slater_elm_diff_fcmp!(slater, ip, idx, d, state, scratch; real_inverse=!all_complex)
        else
            slater_elm_diff_fsz!(slater, ip, idx, spin, d, state, scratch)
        end
    end
    if last < length(o)
        opt_trans_diff!(@view(o[last+1:end]), ip, d, state)
    end
    return energy, weight
end
