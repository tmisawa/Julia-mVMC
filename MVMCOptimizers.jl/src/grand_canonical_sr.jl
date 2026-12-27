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

function gc_minor_slice!(work, cache, idx, n, q, L, team, slot)
    nt = gc_capacity(team)
    matrix, pivots = team.minors[slot]
    scratch = (; matrix, pivots, slater=cache.slater)
    done = 0
    for j in 2:n
        # Distribute the flattened upper triangle cyclically across slots.
        offset = (j-1)*(j-2)÷2
        start = mod(slot-1-offset, nt)+1
        for i in start:nt:(j-1)
            work[i,j] = gc_cofactor!(scratch, idx, n, i, j, q, L)
            done += 1
        end
    end
    team.audit && (team.counts[2, slot] += done)
end

# Only called when the inverse solve failed. Its work matrix is then
# available to hold the minors until the ordered gradient sum completes.
function gc_minor_table!(work, cache, idx, n, q, L, team)
    nt = gc_capacity(team)
    while length(team.minors) < nt
        push!(team.minors, (similar(cache.matrix), similar(cache.pivots)))
    end
    if nt == 1
        gc_minor_slice!(work, cache, idx, n, q, L, team, 1)
    else
        Threads.@threads :static for slot in 1:nt
            gc_minor_slice!(work, cache, idx, n, q, L, team, slot)
        end
    end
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
        minors = pf === nothing && n >= 4
        minors && (cache.stats.cofactor_gradient += 1)
        team = cache.stats.team
        table = minors && team !== nothing
        table && gc_minor_table!(work, cache, cfg.ele_idx, n, q, L, team)
        cofactor(i, j) = table ? work[i,j] : gc_cofactor!(cache, cfg.ele_idx, n, i, j, q, L)
        if !isempty(d.opt_trans)
            opt, fixed = divrem(q-1, length(weights.qp_fix_weight))
            component = pf
            if component === nothing
                # Expand the first row when the inverse was unavailable.
                component = zero(ComplexF64)
                offset = (q-1)*(2L)^2 + 2L*cfg.ele_idx[1]
                for j in 2:n
                    component += cache.slater[offset+cfg.ele_idx[j]+1] *
                        cofactor(1, j)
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
            value = pf === nothing ? cofactor(i, j) : pf*cache.matrix[j, i]
            z = factor*phase[t+1][x+1]*phase[t+1][y+1]*value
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
    stored = burn === nothing ? nothing : burn[1]
    visits = p.nstore_o == 0 && !cache.stats.ordered ? Dict{K,Float64}() : Pair{K,Float64}[]
    mask, dump = gc_sample_chain!(visits, cache, rng, ctx, labels, stored)
    assigned = local_visits(visits, ctx)
    # Reduce the weight sum with the two particle-number moments.
    number = zeros(3)
    gc_stage(ctx) do
        dump === nothing || finish_gc_dump!(dump, ctx)
        sampled_sr_moments!(cache, state, assigned, number)
    end
    number[3] = real(state.energy.wc)
    reduce_sum_to_root!(ctx, number)
    gc_stage(ctx) do
        is_output_rank(ctx) || return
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
