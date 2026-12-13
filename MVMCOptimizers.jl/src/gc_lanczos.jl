# Stabilized grand-canonical sampling has symmetric proposals. In contrast
# to ordinary GC sampling it draws from all sites, including null moves.
struct GCPowerCache{K,B}
    gc::GrandCanonicalCache{K,B}
    selected::Base.RefValue{Int}
    tables::NTuple{3,Dict{K,ComplexF64}}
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
        GrandCanonicalCache(K, data, state),
        Ref(-1),
        ntuple(_->Dict{K,ComplexF64}(), 3),
    )
end

function power_spin_start(c::GCPowerCache{K}, rng, initial) where {K}
    p=c.gc.data.modpara
    L, S=p.nsite, p.nsp_stot
    sectors=collect(S:(L-S))
    c.gc.triplet && filter!(m->iseven(m-S), sectors)
    p.gc_init_nelec>=0 && filter!(m->2m==initial, sectors)
    sort!(sectors; by = m->abs(2m-initial))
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
        if chosen>=0 || !iszero(first(gc_amplitude!(c.gc, mask)))
            c.selected[]=m
            return mask
        end
    end
    error("No valid finite-spin GC Lanczos initial state")
end

function power_start(::Type{K}, c::GCPowerCache, rng; global_draw = false) where {K}
    p=c.gc.data.modpara
    L=p.nsite
    m=2*((p.gc_init_nelec<0 ? L : p.gc_init_nelec)÷2)
    mask=zero(K)
    !global_draw && gc_projected_spin(p)>0 && return power_spin_start(c, rng, m)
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

function power_neighbor(mask, c::GCPowerCache, rng)
    k=power_draw!(rng, 16)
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
        L<2 && return mask
        flip=pair(L)|(pair(L)<<L)
        return count_ones(mask&flip) in (0, 4) ? mask ⊻ flip : mask
    elseif gc_projected_spin(c.gc.data.modpara)>0 && k<=10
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
