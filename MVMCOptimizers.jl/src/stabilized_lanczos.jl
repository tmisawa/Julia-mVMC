# The pilot, coefficient chain and final chain use deterministic SplitMix64
# streams independent of the ordinary SFMT sampler.
mutable struct PowerRNG
    state::UInt64
end
const POWER_GAMMA = 0x9e3779b97f4a7c15
function power_mix(x)
    x = (x ⊻ (x>>30))*0xbf58476d1ce4e5b9
    x = (x ⊻ (x>>27))*0x94d049bb133111eb
    return x ⊻ (x>>31)
end
function PowerRNG(seed, domain)
    initial = power_mix((seed ⊻ domain)+POWER_GAMMA)
    return PowerRNG(max(initial, UInt64(1)) ⊻ power_mix(domain+POWER_GAMMA))
end
power_word!(rng) = power_mix(rng.state += POWER_GAMMA)
function power_draw!(rng, n)
    threshold = -UInt64(n)%UInt64(n)
    while true
        v=power_word!(rng)
        v>=threshold && return Int(v%UInt64(n))
    end
end

function power_start(::Type{K}, p, rng) where {K}
    mask=zero(K)
    L=p.nsite
    for s = 0:1
        need=p.nelec
        for i = 0:(L-1)
            need==0 && break
            if need==L-i || power_draw!(rng, L-i)<need
                mask|=one(K)<<(s*L+i)
                need-=1
            end
        end
        if p.nex_update_path==2
            return mask | ((((one(K)<<L)-1) ⊻ mask)<<L)
        end
    end
    return mask
end

function power_neighbor(mask, p, rng)
    power_draw!(rng, 16)==0 && return power_start(typeof(mask), p, rng)
    L, m=p.nsite, p.nelec
    spin=p.nex_update_path==2
    count=m*(L-m)
    s, k=divrem(power_draw!(rng, spin ? count : 2count), count)
    src, dst=divrem(k, L-m)
    change=zero(mask)
    for i = (s*L):((s+1)*L-1)
        if fock_occupied(mask, i)
            src==0 && (change|=one(mask)<<i)
            src-=1
        else
            dst==0 && (change|=one(mask)<<i)
            dst-=1
        end
    end
    return mask ⊻ (spin ? change|(change<<L) : change)
end

function power_walk(mask, p, rng, n, logweight, trace=nothing)
    w=logweight(mask)
    isfinite(w) || error("Invalid initial Lanczos sampling weight")
    for _ = 1:n
        proposed = trace === nothing ? power_neighbor(mask, p, rng) : power_neighbor(mask, p, rng, trace)
        u=Float64(power_word!(rng)>>11)*0x1p-53
        v=logweight(proposed)
        isfinite(v) || v == -Inf || error("Nonfinite Lanczos sampling weight")
        accepted = reference_log(u) < v-w
        trace === nothing || gc_trace_step!(trace, mask, proposed, accepted)
        if accepted
            mask, w=proposed, v
        end
    end
    return mask
end

function power_tau(energy)
    n=length(energy)
    x=real.(energy)
    # Use the serial C mean before testing the centered variance. Even
    # constant energies can have a one-ulp residual after this reduction.
    x .-= foldl(+,x)/n
    function cov(k)
        s = 0.0
        for i in 1:n-k
            s += x[i]*x[i+k]
        end
        return s/n
    end
    var=cov(0)
    var==0 && return 0.5
    tau=0.0
    for k = 0:2:(n-1)
        pair=(cov(k)+cov(k+1))/var
        pair>0 || break
        tau+=pair
    end
    return max(tau-0.5, 0.5)
end

# Each group owns one Markov chain. Only its first rank contributes to
# reductions. Propagate failures before the next collective.
function power_stage!(f, ctx, buf=nothing)
    failure=nothing
    if ctx.rank1==0
        try
            f()
        catch err
            failure=err
        end
    end
    failed = allreduce_max_scalar(ctx, failure === nothing ? 0 : ctx.size0-ctx.rank0)
    if failed != 0
        if ctx.is_mpi
            first_rank = ctx.size0-failed
            reason = ctx.rank0 == first_rank ? sprint(showerror, failure) : ""
            reason = MPI.bcast(reason, ctx.comm0; root=first_rank)
            failure === nothing && error("Stabilized Lanczos failed on rank $first_rank. $reason")
        end
        throw(failure)
    end
    buf === nothing || allreduce_sum!(ctx, buf)
end

function power_block_count(samples)
    blocks=min(16, samples÷2)
    while blocks>=4 && samples%blocks!=0
        blocks-=1
    end
    return blocks>=4 ? blocks : 0
end

# vmcmain.c checks each chain before the driver partitions the pooled
# samples. Independent operators require only the minimum size per chain.
function power_sample_layout(samples, chains, independent)
    samples>=8 || throw(ArgumentError("Need NVMCSample >= 8 per Lanczos chain"))
    if !independent && power_block_count(samples)==0
        throw(ArgumentError("NVMCSample must form 4 to 16 equal blocks of at least two samples"))
    end
    total=Base.checked_mul(samples, chains)
    blocks=power_block_count(total)
    blocks>0 || throw(ArgumentError("Need 4 to 16 equal blocks of at least two samples"))
    return total, blocks
end

function stabilized_bin(
    cache::Union{FixedPowerCache{K},GCPowerCache{K},IndependentPower{K}},
    data,
    state,
    complex_mode,
    index,
    ctx,
    diagnostics,
) where {K}
    p=data.modpara
    M=p.nvmc_sample
    chains=cld(ctx.size0, p.nsplit_size)
    independent=cache isa IndependentPower
    N, blocks=power_sample_layout(M, chains, independent)
    width=N÷blocks
    d=p.lanczos_step+1
    p.nvmc_warmup>=0 || throw(ArgumentError("Lanczos requires NVMCWarmUp >= 0"))
    sweep=Base.checked_mul(p.nvmc_interval, p.nsite)
    warmup=Base.checked_mul(p.nvmc_warmup, sweep)
    seed=((p.rnd_seed%UInt64)<<32) ⊻ UInt64(index+1) ⊻
         (independent ? 0x494e444c414e4331 : 0x504c534c494d5631)
    seed=max(seed, UInt64(1)) ⊻ UInt64(ctx.group1)*POWER_GAMMA
    start=PowerRNG(seed, independent ? 0x494e44424f4f5431 : 0x504c424f4f545354)
    rng=PowerRNG(seed, independent ? 0x494e44434f454631 : 0x504c434f45464631)
    final=PowerRNG(seed, independent ? 0x494e4446494e4131 : 0x504c46494e414c31)
    gc=cache isa GCPowerCache
    model=gc ? cache : p
    trace = gc ? diagnostics.trace : nothing
    trace === nothing || gc_trace_stage!(trace, 1)
    gc && (cache.selected[]=-1)
    current=Ref(zero(K))
    function value(x, k)
        gc && return gc_scaled_power!(cache, x, k)
        independent && return independent_value!(cache, x, k, data, state)
        return fixed_scaled_power!(cache, x, k, data, state, complex_mode)
    end
    image(x, k) = value(x, independent ? k+1 : k)
    # Discard complete snapshots only between proposals. Keep the pilot
    # normalization and the selected coefficients across cache flushes.
    tables=independent ? cache.base.tables : cache.tables
    function trim_cache!()
        if length(tables[1])>=65536
            foreach(empty!, tables)
            independent && empty!(cache.counts)
        end
    end
    function pilot(x)
        trim_cache!()
        w = power_logadd(POWER_LOG_FLOOR, POWER_LOG_FLOOR + 2*value(x,0).logabs)
        for k in 1:d
            w = power_logadd(w, 2*value(x,k).logabs)
        end
        return w
    end
    scales=zeros(d+1)
    samples=min(256, M)
    if independent
        current[]=power_start(K, p, start)
    else
        peak = fill(-Inf, d+1)
        sums = zeros(d+1)
        if gc
            # Agree on the initial configuration before any other chain can
            # publish pilot samples. The leader represents its whole split.
            power_stage!(ctx) do
                current[] = power_start(K, model, start)
                if diagnostics.fault === :nonfinite && ctx.group1 == 1÷p.nsplit_size
                    gc_lanczos_failure(diagnostics, "coefficient-initial", current[])
                end
            end
        end
        power_stage!(ctx) do
            initial = gc ? current[] : power_start(K, model, start)
            trace === nothing || gc_trace_stage!(trace, 2)
            mask=power_walk(
                initial,
                model,
                rng,
                min(256, warmup),
                pilot,
                trace,
            )
            trace === nothing || gc_trace_stage!(trace, 3)
            for i = 1:samples
                mask=power_walk(mask, model, rng, 1, pilot, trace)
                trace === nothing || gc_trace_sample!(trace, i-1, mask)
                power_pilot_sample!(peak, sums, value, mask)
            end
            current[]=mask
        end
        power_basis_scales!(scales, peak, sums, samples*chains, ctx)
    end
    function guide(x)
        trim_cache!()
        return power_guide(value, x, scales, independent)
    end
    rows=Ref(0)
    matrices=zeros(ComplexF64, d, d, 3, blocks)
    power_stage!(ctx, matrices) do
        correction = zero(matrices)
        trace === nothing || gc_trace_stage!(trace, 4)
        mask=power_walk(current[], model, rng, warmup, guide, trace)
        trace === nothing || gc_trace_stage!(trace, 5)
        basis = Vector{KrylovAmplitude}(undef, d)
        images = similar(basis)
        for i = 0:(M-1)
            j=(ctx.group1*M+i)÷width+1
            mask=power_walk(mask, model, rng, sweep, guide, trace)
            trace === nothing || gc_trace_sample!(trace, i, mask)
            w=guide(mask)
            for k in 1:d
                basis[k] = value(mask, k-1)
                images[k] = image(mask, k)
            end
            power_moments!(matrices, correction, j, basis, images, scales, w)
            independent && (rows[]+=cache.counts[mask])
        end
        matrices .+= correction
    end
    total=dropdims(sum(matrices; dims = 4); dims = 4)
    sol=power_solve(total)
    coeff = power_coefficients(sol.c, scales)
    polar_coeff = power_polar.(coeff)
    scratch = similar(polar_coeff)
    wave(x, offset) = power_wave!(scratch, polar_coeff, value, x, independent ? 2offset : offset)
    function logdensity(x)
        trim_cache!()
        return 2*wave(x, 0).logabs
    end
    gc && (diagnostics.coefficient_energy = conj(sol.coefficient_energy))
    refinement = gc ? GCRefinement(cache, coeff, diagnostics) : nothing
    final_walk(x, n, sampling) = gc ?
        gc_final_walk(x, cache, final, n, trim_cache!, wave, refinement, sampling) :
        power_walk(x, model, final, n, logdensity)
    stats=zeros(ComplexF64, gc ? 3blocks+2+2p.nsite : blocks+1)
    power_stage!(ctx, stats) do
        if gc
            trace === nothing || gc_trace_stage!(trace, 6)
            mask = gc_final_start(K, cache, final, trim_cache!, wave, diagnostics)
        else
            mask=zero(K)
            for attempt = 1:1024
                mask=power_start(K, p, final)
                isfinite(logdensity(mask)) && break
            end
            isfinite(logdensity(mask)) || error("Zero final-state amplitude")
        end
        trace === nothing || gc_trace_stage!(trace, 7)
        mask=final_walk(mask, warmup, false)
        trace === nothing || gc_trace_stage!(trace, 8)
        energy=zeros(ComplexF64, M)
        for j = 1:M
            mask=final_walk(mask, sweep, true)
            energy[j] = gc && haskey(refinement.points, mask) ?
                power_ratio(refinement.points[mask].energy, POWER_ONE) :
                power_ratio(wave(mask, 1), wave(mask, 0))
            isfinite(energy[j]) || error("Nonfinite final Lanczos local energy")
            b=(ctx.group1*M+j-1)÷width+1
            stats[b]+=energy[j]
            if gc
                if trace !== nothing
                    gc_trace_sample!(trace, j-1, mask)
                    gc_trace_snapshot!(trace, j-1, mask, energy[j], value, wave, refinement)
                end
                n=count_ones(mask)
                stats[blocks+2b]+=n
                stats[blocks+2b+1]+=n*n
                stats[3blocks+2+n]+=1
            end
        end
        stats[blocks+1]=M/(2power_tau(energy))
    end
    # The reference runs the final chains before leave-one-block-out
    # validation, so even a rejected jackknife has chain diagnostics.
    leave=[power_solve(total-matrices[:, :, :, j]).second for j = 1:blocks]
    second_se=sqrt((blocks-1)/blocks)*norm(leave .- sum(leave)/blocks)
    # _power! follows the classic bra convention. The stabilized estimator
    # reports the local energy of the ket for Hermitian H.
    E=conj(sum(stats[1:blocks])/N)
    means=real.(stats[1:blocks])/width
    se=norm(means .- real(E))/sqrt(blocks*(blocks-1))
    variance=sol.second-E^2
    effective=real(stats[blocks+1])
    tau=N/(2effective)
    normalized=conj.(coeff)
    row = (
        real(E),
        se,
        real(variance),
        hypot(second_se, 2abs(E)*se),
        imag(E),
        imag(variance),
        tau,
        effective,
        sol.rank,
        sol.condition,
        sol.residual,
    )
    if independent
        count=only(allreduce_sum!(ctx, [rows[]]))
        return blocks, stats, normalized, (row..., count)
    end
    return blocks, stats, normalized, row
end

function power_report_energy(io, row, diagnostics)
    kind = diagnostics === nothing ? "" : " (grand canonical)"
    @printf(io, "Stabilized power-Lanczos%s: E=%.17g +/- %.6g, variance=%.17g +/- %.6g\n",
            kind, row[1], row[2], row[3], row[4])
    if diagnostics !== nothing && isfinite(diagnostics.coefficient_energy)
        z = diagnostics.coefficient_energy
        @printf(io, "GC Lanczos energy check: E_coeff=%.17g%+.17gi E_final=%.17g%+.17gi E_final-E_coeff=%.6g energy_se=%.6g\n",
                real(z), imag(z), row[1], row[5], row[1]-real(z), row[2])
    end
end

function stabilized_phys!(data, state, ctx, dir, callback, complex_mode)
    p=data.modpara
    isempty(data.green_two_ex_terms) || throw(ArgumentError("Stabilized Lanczos does not support TwoBodyGEx"))
    if !p.grand_canonical
        isempty(data.ls_terms) && validate_lanczos2(data)
        isempty(data.bf_params) &&
        data.i_flg_orbital_general==0 &&
        0<p.nelec<p.nsite &&
        (p.nlocspin==0 || p.nex_update_path==2) || throw(
            ArgumentError("Unsupported stabilized Lanczos combination. Use run_mvmc_150"),
        )
    end
    if p.grand_canonical
        hopping=Dict{Tuple{Int,Int,Int},ComplexF64}()
        for t in data.transfer_terms
            k=(t.site1, t.site2, t.spin1)
            hopping[k]=get(hopping, k, 0im)+t.value
        end
        for ((i, j, s), v) in hopping
            isapprox(v, conj(get(hopping, (j, i, s), 0im)); atol = 1e-12, rtol = 1e-12) ||
                throw(ArgumentError("GC Lanczos requires Hermitian Trans"))
        end
    end
    all(t->t.spin1==t.spin2, data.transfer_terms) ||
        throw(ArgumentError("Spin-changing transfer in stabilized Lanczos"))
    if !complex_mode
        sm = state.slater_matrix
        copy_complex_realpart!(
            sm.slater_elm_real,
            sm.slater_elm,
            length(sm.slater_elm_real),
        )
    end
    independent=!isempty(data.ls_terms)
    settings = p.grand_canonical ? gc_lanczos_settings(ctx) : nothing
    if settings !== nothing && settings.fault === :allocation
        is_output_rank(ctx) && println("GC Lanczos bootstrap: chains=0 attempts=0 exact_zero=0 numeric_zero=0 local_energy=0 exhausted=0")
        error("Error: stabilized power-Lanczos failed: allocation failure.")
    end
    cache=independent ? independent_cache(data, complex_mode) :
          p.grand_canonical ? gc_power_cache(data, state) : fixed_power_cache(data)
    M=p.nvmc_sample
    chains=cld(ctx.size0, p.nsplit_size)
    N=chains*M
    for bin = 0:(p.n_data_qty_smp-1)
        index=p.n_data_idx_start+bin
        diagnostics = settings === nothing ? nothing :
            GCFinalDiagnostics(; chain=ctx.group1, trace=gc_lanczos_trace(ctx, p), settings...)
        completed = false
        blocks, stats, coeff, row = try
            result = stabilized_bin(cache, data, state, complex_mode, index, ctx, diagnostics)
            completed = true
            result
        finally
            if diagnostics !== nothing
                diagnostics.trace === nothing || gc_trace_finish!(diagnostics.trace, completed)
                gc_report_final!(stdout, ctx, chains, diagnostics)
            end
        end
        power_stage!(ctx, Int[]) do
            is_output_rank(ctx) || return
            output_time!(data, state, bin + 1, dir)
            if p.grand_canonical
                number_file=@sprintf("%s_gc_pl_number_%03d.dat", p.c_data_file_head, index)
                gc_power_number(
                    _output_path(number_file, dir),
                    p,
                    chains,
                    blocks,
                    stats,
                    coeff,
                )
            end
            file=@sprintf("%s_pl_out_%03d.dat", p.c_data_file_head, index)
            open(_output_path(file, dir), "w") do io
                prefix=independent ?
                       "independent_power_lanczos version=2 basis={Psi,HprimePsi}" :
                       "stabilized_power_lanczos version=2 order=$(p.lanczos_step)"
                println(
                    io,
                    "# $prefix chains=$chains samples_per_chain=$M coefficient_samples=$N final_samples=$N blocks=$blocks",
                )
                println(
                    io,
                    "# energy energy_se variance variance_se energy_imag variance_imag tau_int effective_samples retained_rank condition gevp_residual" *
                    (independent ? " streamed_row_terms" : ""),
                )
                println(io, join(row, " "))
            end
            independent || power_report_energy(stdout, row, diagnostics)
            p.grand_canonical && gc_lanczos_summary(stdout, diagnostics, coeff, chains, blocks, stats)
        end
        callback===nothing || callback(bin, data, complex(row[1], row[5]), 0)
    end
    p.grand_canonical && gc_report_components!(stdout, ctx, cache.gc.stats)
    return 0
end
