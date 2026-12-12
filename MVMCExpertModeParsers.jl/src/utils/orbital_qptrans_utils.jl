"""
Orbital and QPTrans Utilities

Helper functions for building OrbitalSgn matrices and QPTrans mappings.
"""

"""
    build_orbital_sgn_matrix!(data::ExpertModeData)

Build OrbitalIdx and OrbitalSgn matrices from orbital_terms.
Equivalent to C's GetInfoOrbitalAntiParallel/GetInfoOrbitalGeneral/GetInfoOrbitalParallel.

# Note
- For iFlgOrbitalGeneral == 0: OrbitalIdx/OrbitalSgn[Nsite][Nsite]
- For iFlgOrbitalGeneral == 1: OrbitalIdx/OrbitalSgn[2*Nsite][2*Nsite]
"""
function build_orbital_sgn_matrix!(data::ExpertModeData)
    n_site = data.modpara.nsite

    # Determine APFlag: APFlag = 1 if NMPTrans < 0 (anti-periodic boundary condition)
    ap_flag = (data.modpara.nmp_trans < 0) ? 1 : 0

    if data.i_flg_orbital_general == 0
        # sz-conserved case: OrbitalIdx/OrbitalSgn[Nsite][Nsite]
        orbital_idx_matrix = zeros(Int, n_site, n_site)
        orbital_sgn = zeros(Int, n_site, n_site)

        # Build from orbital_terms
        for term in data.orbital_terms
            site1 = term.site1
            site2 = term.site2
            idx = term.idx
            sign = term.sign

            if 0 <= site1 < n_site && 0 <= site2 < n_site
                # C uses 0-based indexing, Julia uses 1-based
                orbital_idx_matrix[site1+1, site2+1] = idx
                orbital_sgn[site1+1, site2+1] = sign
            end
        end

        # If APFlag == 0, set all signs to 1 (C implementation behavior)
        if ap_flag == 0
            for i = 1:n_site
                for j = 1:n_site
                    orbital_sgn[i, j] = 1
                end
            end
        end

        data.orbital_idx_matrix = orbital_idx_matrix
        data.orbital_sgn = orbital_sgn
    else
        # fsz case: OrbitalIdx/OrbitalSgn[2*Nsite][2*Nsite]
        orbital_idx_matrix = zeros(Int, 2 * n_site, 2 * n_site)
        orbital_sgn = zeros(Int, 2 * n_site, 2 * n_site)

        # Determine the number of anti-parallel orbitals
        # Anti-parallel orbitals are those with idx < n_orbital_anti_parallel
        # Need to figure out where anti-parallel ends and parallel begins
        # This depends on whether OrbitalGeneral or Orbital+OrbitalParallel is used

        if data.i_flg_orbital_general == 1 &&
           data.i_flg_orbital_parallel == 0 &&
           data.i_flg_orbital_anti_parallel == 0
            # Pure OrbitalGeneral case: site indices already include spin information
            for term in data.orbital_terms
                site1 = term.site1
                site2 = term.site2
                idx = term.idx
                sign = term.sign

                if 0 <= site1 < 2 * n_site && 0 <= site2 < 2 * n_site
                    orbital_idx_matrix[site1+1, site2+1] = idx
                    orbital_sgn[site1+1, site2+1] = sign
                    if site1 != site2
                        orbital_idx_matrix[site2+1, site1+1] = idx
                        orbital_sgn[site2+1, site1+1] = -sign
                    end
                end
            end
        else
            # Orbital + OrbitalParallel case: need to map to correct matrix positions
            # First, find the boundary between anti-parallel and parallel orbitals
            # Anti-parallel orbitals have sequential indices starting from 0
            # Parallel orbitals have interleaved indices starting from n_anti_parallel

            n_anti_parallel = 0
            for term in data.orbital_terms
                # Anti-parallel orbitals: site1, site2 in [0, Nsite-1], idx < some threshold
                # Find the largest idx among terms that look like anti-parallel
                # Anti-parallel terms have site1 < Nsite and site2 < Nsite
                if term.site1 < n_site && term.site2 < n_site
                    # Check if this could be anti-parallel (sequential idx)
                    # vs parallel (interleaved idx after n_anti_parallel)
                    # We'll determine n_anti_parallel by finding the max+1 of sequential indices
                    if term.idx >= n_anti_parallel && (
                        n_anti_parallel == 0 ||
                        term.idx == n_anti_parallel ||
                        term.idx < n_anti_parallel + 10
                    )
                        # Looks like anti-parallel (sequential)
                        # Actually, let's just count anti-parallel as idx where idx is not interleaved
                        pass = true
                    end
                end
            end

            if data.i_flg_orbital_anti_parallel == 1 && data.i_flg_orbital_parallel == 1
                # We have both Orbital and OrbitalParallel. The parallel block
                # begins exactly at NArrayAP, recorded at parse time, matching
                # C's iNOrbitalAntiParallel offset (readdef.c GetInfoOrbitalParallel).
                n_anti_parallel = data.n_orbital_anti_parallel
            else
                n_anti_parallel = 0
            end

            # Build the matrix
            for term in data.orbital_terms
                site1 = term.site1
                site2 = term.site2
                idx = term.idx
                sign = term.sign

                if idx < n_anti_parallel
                    # Anti-parallel orbital: F_{i↑, j↓}
                    # Goes to matrix[i][j + Nsite] and matrix[j + Nsite][i]
                    all_i = site1  # up-spin row
                    all_j = site2 + n_site  # down-spin column

                    orbital_idx_matrix[all_i+1, all_j+1] = idx
                    orbital_sgn[all_i+1, all_j+1] = sign
                    # F_{JI} = -F_{IJ}
                    orbital_idx_matrix[all_j+1, all_i+1] = idx
                    orbital_sgn[all_j+1, all_i+1] = -sign
                else
                    # Parallel orbital
                    rel_idx = idx - n_anti_parallel  # Relative index in parallel section
                    is_down_down = (rel_idx % 2 == 1)  # Odd indices are down-down

                    if is_down_down
                        # down-down: F_{i↓, j↓} at matrix[i + Nsite][j + Nsite]
                        all_i = site1 + n_site
                        all_j = site2 + n_site
                    else
                        # up-up: F_{i↑, j↑} at matrix[i][j]
                        all_i = site1
                        all_j = site2
                    end

                    orbital_idx_matrix[all_i+1, all_j+1] = idx
                    orbital_sgn[all_i+1, all_j+1] = sign
                    # F_{JI} = -F_{IJ}
                    if all_i != all_j
                        orbital_idx_matrix[all_j+1, all_i+1] = idx
                        orbital_sgn[all_j+1, all_i+1] = -sign
                    end
                end
            end
        end

        # If APFlag == 0, set signs according to C implementation
        if ap_flag == 0
            for i = 1:(2*n_site)
                for j = (i+1):(2*n_site)
                    orbital_sgn[i, j] = 1
                    orbital_sgn[j, i] = -1
                end
            end
        end

        data.orbital_idx_matrix = orbital_idx_matrix
        data.orbital_sgn = orbital_sgn
    end
end

"""
    build_qp_trans_mappings!(data::ExpertModeData, file_path::String)

Build QPTrans, QPTransInv, QPTransSgn, QPOptTrans, and QPOptTransSgn mappings from qptransidx.def.
Equivalent to C's GetInfoTransSym.

# Format
- NQPTrans coefficient rows with a transform index, real part and optional imaginary part.
- Nsite * NQPTrans rows with a transform, source, destination and sign.
  The sign is optional under periodic boundary conditions.
"""
function build_qp_trans_mappings!(data::ExpertModeData, file_path::String)
    p = data.modpara
    p.nsite > 0 || error("TransSym requires Nsite before $file_path")
    table = _read_projection(readlines(file_path), file_path, p.nsite, p.nmp_trans < 0, false)
    count = length(table.weights)
    1 <= abs(p.nmp_trans) <= count ||
        error("$file_path requires 1 <= abs(NMPTrans) <= NQPTrans ($count)")
    data.n_qp_trans = count
    data.qptrans_terms = _translation_terms(table.weights)
    data.para_qp_trans = table.weights
    data.qp_trans = table.forward
    data.qp_trans_inv = table.inverse
    data.qp_trans_sgn = table.signs
    if isempty(data.qp_opt_trans)
        nopt = max(1, data.n_qp_opt_trans)
        data.qp_opt_trans = [collect(0:(p.nsite-1)) for _ in 1:nopt]
        data.qp_opt_trans_sgn = [ones(Int, p.nsite) for _ in 1:nopt]
    end
    return data
end
