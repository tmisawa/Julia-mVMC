# Fixed-particle sampling for projected sectors and configuration-dependent pairing.
function validate_sector(d)
    p = d.modpara
    allowed =
        p.nex_update_path==6 ? p.nelec<p.nsite :
        2p.nelec <= p.nsite - (p.nex_update_path==4)
    allowed &&
    p.nelec>0 &&
    p.two_sz==0 &&
    !p.grand_canonical &&
    p.nlocspin==0 &&
    d.i_flg_orbital_general==0 &&
    p.nsrcg==0 &&
    p.nsplit_size==1 &&
    p.lanczos_mode in (0, 1) &&
    !p.stabilized_lanczos &&
    p.lanczos_step==1 &&
    p.lanczos_guide_eps==0 &&
    !has_rbm_terms(d) &&
    isempty(d.opt_trans) &&
    d.update_weights===nothing ||
        throw(ArgumentError("Invalid particle count or unsupported projected sector"))
    if p.lanczos_mode==1
        all(t->t.spin1==t.spin2, d.transfer_terms) && isempty(d.nbody_inter_all) || throw(
            ArgumentError(
                "Projected Lanczos requires spin-conserving Trans and no NBodyInterAll",
            ),
        )
    end
    validate_nbody(d)
end

function empty_site(cfg, L, rng)
    for _ = 0:(L^2)
        j=rng_mod(rng, L)
        cfg[j+1]<0 && cfg[j+L+1]<0 && return j
    end
    rng_mod(rng, L) # C draws once more before testing its retry limit
    return -1
end

function canonical_chain(cache::GrandCanonicalCache{K}, rng) where {K}
    p=cache.data.modpara
    L, m=p.nsite, p.nelec
    idx=zeros(Int, 2m)
    cfg=fill(-1, 2L)
    num=zeros(Int, 2L)
    loc=get_loc_spn_array(cache.data)
    spin=zeros(Int, 2m)
    for _ = 1:100
        fill!(cfg, -1)
        fill!(num, 0)
        mask=zero(K)
        up=m+(p.two_sz == -1 ? 0 : p.two_sz÷2)
        for label = 0:(2m-1)
            s=Int(label>=up)
            spin[label+1]=s
            i=p.nex_update_path==6 && s==1 ? idx[label-m+1] : rng_mod(rng, L)
            while cfg[i+s*L+1]>=0 || (p.nex_update_path in (4, 5) && cfg[i+1]>=0)
                i=rng_mod(rng, L)
            end
            idx[label+1]=i
            cfg[i+s*L+1]=cache.anti ? label-s*m : label
            num[i+s*L+1]=1
            mask|=one(K)<<(i+s*L)
        end
        !iszero(first(gc_amplitude!(cache, mask))) &&
            return mask, (idx, cfg, num, loc, spin)
    end
    error("Could not initialize canonical sampler with a nonzero amplitude")
end

function canonical_sample!(
    cache::GrandCanonicalCache{K},
    rng,
    step,
    burn,
    sequence = nothing,
) where {K}
    p=cache.data.modpara
    L, m=p.nsite, p.nelec
    mask, chain=burn===nothing ? canonical_chain(cache, rng) : burn
    idx, cfg, num, loc, spin=chain
    psi, x=gc_amplitude!(cache, mask)
    logold=log(abs(psi))+x
    visits=Dict{K,Float64}()
    warmup=step==0 ? p.nvmc_warmup : 1
    for sweep = 1:(warmup+p.nvmc_sample)
        for _ = 1:(p.nvmc_interval*L)
            if !cache.anti
                if p.two_sz == -1 && rng_real2(rng)>=0.5
                    a, i, j, s, t, reject=make_candidate_local_spin_flip_conduction(
                        idx,
                        cfg,
                        num,
                        spin,
                        loc,
                        L,
                        2m,
                        rng,
                    )
                else
                    a, i, j, s, t, reject=make_candidate_hopping_fsz(
                        idx,
                        cfg,
                        num,
                        spin,
                        loc,
                        L,
                        2m,
                        p.two_sz,
                        rng,
                    )
                end
                reject && continue
                proposed=xor(mask, (one(K)<<(i+s*L))|(one(K)<<(j+t*L)))
                psi, x=gc_amplitude!(cache, proposed)
                lognew=log(abs(psi))+x
                if log(rng_real2(rng)) < 2*(lognew-logold)
                    update_ele_config_fsz!(a, i, j, s, t, idx, cfg, num, spin, L)
                    mask, logold=proposed, lognew
                end
                continue
            end
            path=p.nex_update_path
            pair=path==6
            hop=path==4 ||
                (path==5 && rng_real2(rng)>=0.5) ||
                (path<4 && get_update_type(path, 0, rng)==HOPPING)
            if pair || (hop && path>=4)
                a=rng_mod(rng, m)
                s=pair || rng_real2(rng)<0.5 ? 0 : 1
                i=idx[a+s*m+1]
                j=empty_site(cfg, L, rng)
                j<0 && continue
                b=cfg[i+L+1]
                t=1
                reject=0
            elseif hop
                a, i, j, s, reject=make_candidate_hopping(idx, cfg, L, m, loc, rng)
                b=t=0
            else
                a, i, b, j, s, t, reject=make_candidate_exchange(idx, cfg, L, m, num, rng)
            end
            reject==0 || continue
            change=(one(K)<<i)|(one(K)<<j)
            proposed=xor(mask, hop ? change<<(s*L) : change|(change<<L))
            psi, x=gc_amplitude!(cache, proposed)
            lognew=log(abs(psi))+x
            if log(rng_real2(rng)) < 2*(lognew-logold)
                update_ele_config!(a, i, j, s, idx, cfg, num, L, m)
                if pair
                    update_ele_config!(b, i, j, t, idx, cfg, num, L, m)
                elseif !hop
                    update_ele_config!(b, j, i, t, idx, cfg, num, L, m)
                end
                mask, logold=proposed, lognew
            end
        end
        sweep<=warmup && continue
        sequence===nothing || push!(sequence, mask)
        weight=1.0
        if p.reweight==1
            # The histogram sampler already uses full Fock amplitudes.
            psi, x=gc_amplitude!(cache,mask)
            weight=exp(2*(log(abs(psi))+x-logold))
            isfinite(weight) || error("Nonfinite measurement weight")
        end
        visits[mask]=get(visits, mask, 0.0)+weight
    end
    return visits, (mask, chain)
end

function canonical_phys!(
    cache::GrandCanonicalCache{K},
    state,
    rng,
    ctx,
    dir,
    callback,
) where {K}
    d=cache.data
    burn=nothing
    for bin = 0:(d.modpara.n_data_qty_smp-1)
        reset_phys_quantities!(state)
        clear_phys_quantity!(state; clear_sr = false)
        sequence=d.modpara.lanczos_mode==1 ? K[] : nothing
        if ctx.size1 > 1 && sequence !== nothing
            # FSZ Lanczos uses a full Fock-space amplitude. Sample once per
            # chain, then distribute the expensive Hψ and H²ψ evaluations.
            if ctx.rank1 == 0
                _, burn = canonical_sample!(cache, rng, bin, burn, sequence)
            end
            sequence = MPI.bcast(sequence, 0, ctx.comm1)::Vector{K}
            lo, hi = split_loop(length(sequence), ctx.rank1, ctx.size1)
            owned = (lo+1):hi
            visits = Dict{K,Float64}()
            for i in owned
                mask = sequence[i]
                visits[mask] = get(visits, mask, 0.0) + 1.0
            end
            canonical_lanczos!(cache, state.phys_quantities, sequence, owned)
        else
            visits, burn=canonical_sample!(cache, rng, bin, burn, sequence)
            sequence===nothing || canonical_lanczos!(cache, state.phys_quantities, sequence)
        end
        number=zeros(2)
        for (mask, count) in visits
            gc_measure!(cache, mask, Float64(count), state, number, nothing)
        end
        weight_average_we!(ctx, state)
        weight_average_green_func!(ctx, state)
        is_output_rank(ctx) && output_data_phys!(d, state, bin; output_dir = dir)
        callback===nothing || callback(bin, d, state.energy.etot, 0)
    end
    return 0
end

function canonical_opt_step!(cache, state, rng, step, burn)
    d = cache.data
    p = d.modpara
    visits, burn=canonical_sample!(cache, rng, step, burn)
    clear_phys_quantity!(state)
    sr = state.sr_opt
    work = similar(cache.matrix)
    vt = Vector{ComplexF64}(undef, 2p.nsite)
    number = zeros(2)
    gradient = zeros(
        ComplexF64,
        length(d.bf_params)+MVMCExpertModeParsers.count_orbital_parameters(d),
    )
    all_complex = get_all_complex_flag(d)
    if cache.backflow===nothing
        orbital, sign=build_orbital_idx_sgn_matrices(d)
        trans, _, phase=build_qp_trans_matrices(d)
    end
    for (config, count) in visits
        w = Float64(count)
        amplitude = gc_amplitude!(cache, config)
        energy = gc_local_energy(cache, config, amplitude)
        gc_accumulate_energy!(state, config, p.nsite, w, number, energy, true)
        if cache.backflow===nothing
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
        else
            bf_gradient!(sr.sr_opt_o, cache, config, amplitude[1], gradient, work, vt)
        end
        if all_complex
            calculate_oo!(
                sr.sr_opt_oo,
                sr.sr_opt_ho,
                sr.sr_opt_o,
                w,
                energy,
                sr.sr_opt_size,
            )
        else
            for k in eachindex(sr.sr_opt_o_real)
                sr.sr_opt_o_real[k] = real(sr.sr_opt_o[2k-1])
            end
            calculate_oo_real!(
                sr.sr_opt_oo_real,
                sr.sr_opt_ho_real,
                sr.sr_opt_o_real,
                w,
                real(energy),
                sr.sr_opt_size,
            )
        end
    end
    return burn
end

function power_transition(cache, tables, mask, order, ops)
    next, sgn=fock_apply(mask, ops)
    iszero(sgn) && return zero(ComplexF64)
    p=cache.data.modpara
    # The projection applies after a whole row, including between factors of H².
    if p.nex_update_path in 4:6
        doubles=count_ones(next & (next>>p.nsite))
        doubles==(p.nex_update_path==6 ? p.nelec : 0) || return zero(ComplexF64)
    end
    return sgn*fock_power!(cache, tables, next, order-1)
end

# Build H^k ψ without dividing by ψ at intermediate nodes.
function fock_power!(cache, tables, mask, order)::ComplexF64
    table=tables[order+1]
    cached=get(table, mask, nothing)
    cached===nothing || return cached
    if order==0
        psi, x=gc_amplitude!(cache, mask)
        value=conj(psi)*exp(x)
    else
        d=cache.data
        n=d.modpara.nsite
        diag=_lanczos_hamiltonian0(d, gc_config!(cache, mask))
        value=diag*fock_power!(cache, tables, mask, order-1)
        for term in d.transfer_terms
            ops=gc_pair(n, term.site1, term.spin1, term.site2, term.spin2)
            value-=term.value*power_transition(cache, tables, mask, order, ops)
        end
        for t in d.pair_hop_terms
            i, j=t.site1+1, t.site2+1
            value+=t.value*power_transition(cache, tables, mask, order, (i, -j, i+n, -j-n))
        end
        for t in d.exchange_terms
            i, j=t.site1+1, t.site2+1
            value+=t.value*(
                power_transition(cache, tables, mask, order, (i, -j, j+n, -i-n)) +
                power_transition(cache, tables, mask, order, (i+n, -j-n, j, -i))
            )
        end
        for t in d.inter_all_terms
            ops=(
                gc_pair(n, t.site0, t.spin0, t.site1, t.spin1)...,
                gc_pair(n, t.site2, t.spin2, t.site3, t.spin3)...,
            )
            value+=t.value*power_transition(cache, tables, mask, order, ops)
        end
    end
    isfinite(value) || error("Nonfinite Lanczos amplitude")
    return table[mask]=value
end

function canonical_lanczos!(cache, phys, sequence::Vector{K}, owned=eachindex(sequence)) where {K}
    tables=ntuple(_->Dict{K,ComplexF64}(), 3)
    rows=resize!(phys.lanczos_samples, 4length(sequence))
    all_complex=get_all_complex_flag(cache.data)
    # The support estimator gathers equal-size arrays and skips zero weights.
    # Clear unowned rows on every bin, even on ranks without any samples.
    length(owned) == length(sequence) || fill!(rows, 0)
    for i in owned
        mask = sequence[i]
        length(tables[1])>65536 && foreach(empty!, tables)
        psi=fock_power!(cache, tables, mask, 0)
        h1=fock_power!(cache, tables, mask, 1)/psi
        h2=fock_power!(cache, tables, mask, 2)/psi
        accumulate_lanczos_qqqq!(phys, 1.0, h1, h2; all_complex)
        rows[4i-3]=1
        rows[4i-2]=h1
        rows[4i-1]=h2
        rows[4i]=0
    end
end
