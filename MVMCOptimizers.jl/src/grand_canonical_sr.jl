# An individual projection component may vanish while the weighted sum is
# nonzero. Differentiate the Pfaffian via its minors, including at such nodes.
function gc_cofactor!(cache, idx, n, i, j, q, L)
    sign = isodd(i+j) ? 1.0 : -1.0
    n == 2 && return complex(sign)
    matrix = view(cache.matrix, 1:(n-2), 1:(n-2))
    off = (q-1)*(2L)^2
    for b = 1:(n-2)
        v = b+(b>=i)+(b>=j-1)
        for a = 1:(n-2)
            u = a+(a>=i)+(a>=j-1)
            matrix[a, b] = cache.slater[off+2L*idx[u]+idx[v]+1]
        end
    end
    _full_skew_usable(_ordinary_zsktf2_c_order!(matrix, cache.pivots), matrix) || return zero(ComplexF64)
    return sign*utu2pfa(n-2, matrix, n-2, cache.pivots)
end

# For a well-conditioned component, Pf(A) * inv(A)[j,i] gives all cofactors
# with a single factorization. Use minors if the solve is unreliable.
function gc_inverse_component!(cache, idx, n, q, L, work, vt)
    n < 4 && return nothing
    matrix = view(cache.matrix, 1:n, 1:n)
    off = (q-1)*(2L)^2
    for j = 1:n, i = 1:n
        matrix[i, j] = cache.slater[off+2L*idx[i]+idx[j]+1]
    end
    scale = maximum(abs, matrix)
    _full_skew_usable(_ordinary_zsktf2_c_order!(matrix, cache.pivots), matrix) || return nothing
    pf = utu2pfa(n, matrix, n, cache.pivots)
    isfinite(pf) && !iszero(pf) || return nothing
    any(i -> abs(matrix[i, i+1]) <= eps(Float64)*scale, 1:2:(n-1)) && return nothing
    _ordinary_utu2inv_complex_c_order!(
        n,
        matrix,
        2L,
        cache.pivots,
        vt,
        view(work, 1:n, 1:n),
        2L,
    )
    scale * maximum(abs, matrix) < inv(sqrt(eps(Float64))) || return nothing
    return pf
end

function gc_gradient!(o, cache, mask, psi, orbital, sign, trans, phase, weights, work, vt)
    d = cache.data
    L = d.modpara.nsite
    g = d.modpara.nsp_gauss_leg
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, d)
    np = length(cfg.ele_proj_cnt)
    fill!(o, 0)
    set_projection_diff!(o, cfg.ele_proj_cnt, np)
    n = count_ones(mask)
    for q in eachindex(weights.qp_full_weight)
        t, beta = divrem(q-1, g)
        cs = weights.spgl_cos_sin[beta+1]
        cc = weights.spgl_cos_cos[beta+1]
        ss = weights.spgl_sin_sin[beta+1]
        factor = weights.qp_full_weight[q]/psi
        pf = gc_inverse_component!(cache, cfg.ele_idx, n, q, L, work, vt)
        if !isempty(d.opt_trans)
            opt, fixed = divrem(q-1, length(weights.qp_fix_weight))
            component = pf
            if component === nothing
                # Expand the first row when the inverse was unavailable.
                component = zero(ComplexF64)
                offset = (q-1)*(2L)^2 + 2L*cfg.ele_idx[1]
                for j in 2:n
                    component += cache.slater[offset+cfg.ele_idx[j]+1] *
                        gc_cofactor!(cache, cfg.ele_idx, n, 1, j, q, L)
                end
            end
            k = length(o) - 2length(d.opt_trans) + 2opt + 1
            o[k] += weights.qp_fix_weight[fixed+1]*component/psi
        end
        for j = 2:n, i = 1:(j-1)
            s, x = divrem(cfg.ele_idx[i], L)
            r, y = divrem(cfg.ele_idx[j], L)
            a = trans[t+1][x+1]+1
            b = trans[t+1][y+1]+1
            if cache.anti
                c1, c2 = s==0 ? (r==0 ? (-cs, cs) : (cc, ss)) : (cs, -cs)
            else
                a += L*s
                b += L*r
                c1, c2 = 1.0, -1.0
            end
            iszero(c1) && iszero(c2) && continue
            cofactor =
                pf === nothing ? gc_cofactor!(cache, cfg.ele_idx, n, i, j, q, L) :
                pf*cache.matrix[j, i]
            z = factor*phase[t+1][x+1]*phase[t+1][y+1]*cofactor
            for (u, v, c) in ((a, b, c1), (b, a, c2))
                k = orbital[u, v]
                k<0 && continue
                o[2*(np+k)+3] += z*c*sign[u, v]
            end
        end
    end
    for i = (2np+3):2:length(o)
        o[i+1] = im*o[i]
    end
end

function gc_opt_step!(
    cache::GrandCanonicalCache{K},
    state,
    rng,
    ctx,
    step,
    burn,
    dir,
) where {K}
    d = cache.data
    p = d.modpara
    labels = burn === nothing ? zeros(Int, 2p.nsite) : burn[2]
    dump = gc_state_dump(ctx, cache, labels, burn === nothing ? zero(K) : burn[1], step)
    if ctx.rank1 != 0
        mask, logold = zero(K), 0.0
    elseif burn === nothing || iszero(first(gc_amplitude!(cache, burn[1])))
        restart = burn === nothing ? nothing : count_ones(burn[1])
        mask, logold = gc_start(cache, rng, labels, restart)
    else
        mask = burn[1]
        psi, proj = gc_amplitude!(cache, mask)
        logold = log(abs(psi))+proj
    end
    visits = Dict{K,Float64}()
    if ctx.rank1 == 0
        mask, logold = gc_sample_bin!(visits, cache, mask, logold, labels, rng, step, dump)
    end
    dump === nothing || finish_gc_dump!(dump, ctx)
    clear_phys_quantity!(state)
    orbital, sign =
        cache.anti ? build_orbital_idx_sgn_matrices(d) :
        (d.orbital_idx_matrix, d.orbital_sgn)
    trans, _, phase = build_qp_trans_matrices(d)
    # Reduce the weight sum with the two particle-number moments.
    number = zeros(3)
    sr = state.sr_opt
    work = similar(cache.matrix)
    vt = Vector{ComplexF64}(undef, 2p.nsite)
    for (config, w) in local_visits(visits, ctx)
        amplitude = gc_amplitude!(cache, config)
        energy = gc_local_energy(cache, config, amplitude)
        gc_accumulate_energy!(state, config, p.nsite, w, number, energy)
        gc_gradient!(
            sr.sr_opt_o,
            cache,
            config,
            amplitude[1],
            orbital,
            sign,
            trans,
            phase,
            d.qp_weights,
            work,
            vt,
        )
        calculate_oo!(sr.sr_opt_oo, sr.sr_opt_ho, sr.sr_opt_o, w, energy, sr.sr_opt_size)
    end
    number[3] = real(state.energy.wc)
    reduce_sum_to_root!(ctx, number)
    if is_output_rank(ctx)
        number[1] /= number[3]
        number[2] /= number[3]
        output_gc_number(number, step, dir)
    end
    return mask, labels
end

# C vmcmain.c DumpGCSROpt reads the normalized first row and HO before
# the solver modifies them. The first two entries are the constant operator.
function dump_gc_sr(ctx, step, sr, n_proj, n_store)
    gc_root_output(ctx, "MVMC_GC_SR_DUMP") do path
        n_para = sr.sr_opt_size - 1
        open(path, "a") do io
            println(
                io,
                "STEP $step NPARA $n_para SROPTSIZE $(sr.sr_opt_size) NPROJ $n_proj STOREO $n_store",
            )
            energy = real(sr.sr_opt_ho[1])
            for i = 3:(2 * sr.sr_opt_size)
                o = sr.sr_opt_oo[i]
                oh = sr.sr_opt_ho[i]
                gradient = 2 * (real(oh) - energy * real(o))
                @printf(
                    io,
                    "P %d %.17e %.17e %.17e %.17e %.17e\n",
                    i - 3,
                    real(o),
                    imag(o),
                    real(oh),
                    imag(oh),
                    gradient,
                )
            end
        end
    end
end
