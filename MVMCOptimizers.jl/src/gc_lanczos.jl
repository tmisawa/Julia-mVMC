include("gc_lanczos_trace.jl")

# Stabilized grand-canonical sampling has symmetric proposals. In contrast
# to ordinary GC sampling it draws from all sites, including null moves.
struct GCPowerCache{K,B}
    gc::GrandCanonicalCache{K,B}
    selected::Base.RefValue{Int}
    tables::NTuple{3,Dict{K,KrylovAmplitude}}
    components::Vector{KrylovAmplitude}
    rows::NTuple{2,PowerRow{K}}
end

function gc_power_cache(data, state)
    p=data.modpara
    p.lanczos_step==1 &&
    isempty(data.green_two_ex_terms) &&
    isempty(data.green_one_terms) &&
    isempty(data.green_two_terms) &&
    isempty(data.anomalous_g) &&
    isempty(data.anomalous_terms) &&
    isempty(data.inter_all_terms) &&
    isempty(data.pair_hop_terms) &&
    isempty(data.exchange_terms) &&
    isempty(data.nbody_g) &&
    isempty(data.nbody_inter_all) ||
        throw(ArgumentError("Unsupported GC Lanczos input. Use run_mvmc_150"))
    K=p.nsite<=32 ? UInt64 : p.nsite<=64 ? UInt128 : BigInt
    return GCPowerCache(
        GrandCanonicalCache(K, data, state; stats=GCComponentStats(team=gc_thread_work())),
        Ref(-1),
        ntuple(_->Dict{K,KrylovAmplitude}(), 3),
        Vector{KrylovAmplitude}(undef, length(data.qp_weights.qp_full_weight)),
        ntuple(_->PowerRow(K), 2),
    )
end

# Build every projected component in log space. Neither the Pfaffian
# product nor exp(projection) need be representable in binary64.
function gc_scaled_base!(c, mask)
    cache = c.gc
    n = count_ones(mask)
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    projection = log_proj_val(cfg.ele_proj_cnt, cache.data)
    isfinite(projection) || error("Nonfinite GC Lanczos projection")
    weights = gc_weights(cache)
    for q in eachindex(weights)
        a = gc_component_matrix!(cache, cfg.ele_idx, n, q)
        pf = power_pfaffian!(a, cache.pivots; negated=true)
        c.components[q] = power_product(power_polar(weights[q]), pf)
    end
    projected = power_sum(c.components)
    gc_projected_zero(cache, mask, n) && return POWER_ZERO
    return power_projection(projected, projection)
end

function gc_scaled_power!(c, mask, order)::KrylovAmplitude
    table = c.tables[order+1]
    cached = get(table, mask, nothing)
    cached === nothing || return cached
    order == 0 && return table[mask] = gc_scaled_base!(c, mask)

    data = c.gc.data
    row = c.rows[order]
    empty!(row.moves)
    diagonal = _lanczos_hamiltonian0(data, gc_config!(c.gc, mask))
    iszero(diagonal) || push!(row.moves, (mask, diagonal))
    for t in data.transfer_terms
        ops = gc_pair(data.modpara.nsite, t.site1, t.spin1, t.site2, t.spin2)
        next, sign = fock_apply(mask, ops)
        iszero(sign) || push!(row.moves, (next, -sign*t.value))
    end
    value = power_apply!(row) do next
        gc_scaled_power!(c, next, order-1)
    end
    return table[mask] = value
end

function power_spin_start(c::GCPowerCache{K}, rng, initial) where {K}
    p=c.gc.data.modpara
    L, S=p.nsite, p.nsp_stot
    sectors=gc_spin_sectors(c.gc, initial)
    chosen=c.selected[]
    chosen>=0 && filter!(==(chosen), sectors)
    for m in sectors, attempt = 1:100
        lo, hi=max(0, 2m-L), m-S
        doubles=lo==hi ? lo : lo+power_draw!(rng, hi-lo+1)
        mask=zero(K)
        unused=L
        for (k, up, down) in
            ((doubles, true, true), (m-doubles, true, false), (m-doubles, false, true))
            left=unused
            unused-=k
            for i = 0:(L-1)
                k==0 && break
                bit=one(K)<<i
                iszero(mask&(bit|(bit<<L))) || continue
                if k==left || power_draw!(rng, left)<k
                    up && (mask|=bit)
                    down && (mask|=bit<<L)
                    k-=1
                end
                left-=1
            end
        end
        if chosen>=0 || isfinite(gc_scaled_power!(c, mask, 0).logabs)
            c.selected[]=m
            return mask
        end
    end
    error("No valid finite-spin GC Lanczos initial state")
end

function power_start(::Type{K}, c::GCPowerCache, rng; global_draw = false) where {K}
    p=c.gc.data.modpara
    L=p.nsite
    mask=zero(K)
    if global_draw
        if c.gc.anti
            left=L
            for i = 0:(2L-1)
                take=power_draw!(rng, 2L-i)<left
                left-=take
                take==(i<L) && (mask|=one(K)<<i)
            end
        else
            for i = 0:(2L-2)
                power_draw!(rng, 2)==1 && (mask|=one(K)<<i)
            end
            isodd(count_ones(mask)) && (mask|=one(K)<<(2L-1))
        end
    else
        m=gc_initial_count(c.gc)
        gc_projected_spin(p)>0 && return power_spin_start(c, rng, m)
        width=c.gc.anti ? L : 2L
        for base = 0:width:(2L-1)
            left=c.gc.anti ? m÷2 : m
            for i = 0:(width-1)
                if power_draw!(rng, width-i)<left
                    mask|=one(K)<<(base+i)
                    left-=1
                end
            end
        end
    end
    return mask
end

function power_neighbor(mask, c::GCPowerCache, rng, trace=nothing)
    k=power_draw!(rng, 16)
    trace === nothing || (trace.kind = k == 0 ? 0 : 2)
    k==0 && return power_start(typeof(mask), c, rng; global_draw = true)
    L=c.gc.data.modpara.nsite
    function pair(n)
        a=power_draw!(rng, n)
        b=power_draw!(rng, n-1)
        return (one(mask)<<a)|(one(mask)<<(b+(b>=a)))
    end
    if !c.gc.anti
        return mask ⊻ pair(2L)
    elseif (c.gc.triplet || gc_projected_spin(c.gc.data.modpara)>0) && k<=8
        trace === nothing || (trace.kind = 1)
        L<2 && return mask
        flip=pair(L)|(pair(L)<<L)
        return count_ones(mask&flip) in (0, 4) ? mask ⊻ flip : mask
    elseif gc_projected_spin(c.gc.data.modpara)>0 && k<=10
        trace === nothing || (trace.kind = 3)
        up=mask&((one(mask)<<L)-1)
        down=mask>>L
        singles=up ⊻ down
        n=count_ones(singles)÷2
        n==0 && return mask
        i=gc_pick(singles&up, 0, L, true, power_draw!(rng, n))
        j=gc_pick(singles&down, 0, L, true, power_draw!(rng, n))
        flip=(one(mask)<<i)|(one(mask)<<j)
        return mask ⊻ (flip|(flip<<L))
    elseif power_draw!(rng, 2)==0
        flip=(one(mask)<<power_draw!(rng, L))|(one(mask)<<(L+power_draw!(rng, L)))
        return count_ones(mask&flip)==1 ? mask : mask ⊻ flip
    else
        spin=power_draw!(rng, 2)
        L<2 && return mask
        flip=pair(L)<<(spin*L)
        return count_ones(mask&flip)==1 ? mask ⊻ flip : mask
    end
end

function gc_power_number(path, p, chains, blocks, stats, coeff)
    L=p.nsite
    M=p.nvmc_sample
    N=M*chains
    width=N÷blocks
    block=reshape(real.(stats[(blocks+2):(3blocks+1)]), 2, blocks)
    hist=Int.(real.(stats[(3blocks+2):end]))
    means=sum(block; dims = 2)/N
    errors=[norm(block[k, :]/width .- means[k])/sqrt(blocks*(blocks-1)) for k = 1:2]
    v=max(0.0, means[2]-means[1]^2)
    a, b=coeff
    open(path, "w") do io
        println(
            io,
            "# gc_power_lanczos_number source=final error=conditional_fixed_coefficients sites=$L chains=$chains samples_per_chain=$M final_samples=$N blocks=$blocks",
        )
        println(io, "# c0_re=$(real(a)) c0_im=$(imag(a)) c1_re=$(real(b)) c1_im=$(imag(b))")
        println(io, "# summary N_mean N_se N2_mean N2_se N_var total_samples")
        println(io, "summary $(means[1]) $(errors[1]) $(means[2]) $(errors[2]) $v $N")
        println(io, "# hist N count")
        for i = 0:2L
            println(io, "hist $i $(hist[i+1])")
        end
        println(io, "# block global_block_id count sum_N sum_N2")
        for i = 1:blocks
            println(io, "block $(i-1) $width $(block[1,i]) $(block[2,i])")
        end
    end
end
