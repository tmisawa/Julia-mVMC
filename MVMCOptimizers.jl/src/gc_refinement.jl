# Exact exponential sums for the final grand-canonical Lanczos chain.
# Convert the binary input, including the already rotated pairing matrices,
# directly to rationals. Equal projector exponents must cancel before exp.
const GCExpression = Dict{GCReal,GCExact}

function gc_exact_pfaffian!(a)
    n = size(a, 1)
    pf = one(GCExact)
    for j in 1:2:n
        k = j+1
        while k <= n && iszero(a[j,k])
            k += 1
        end
        k > n && return zero(GCExact)
        if k != j+1
            for l in 1:n
                a[l,k], a[l,j+1] = a[l,j+1], a[l,k]
            end
            for l in 1:n
                a[k,l], a[j+1,l] = a[j+1,l], a[k,l]
            end
            pf = -pf
        end
        pivot = a[j,j+1]
        pf *= pivot
        for i in j+2:n, l in i+1:n
            a[i,l] -= (a[j,i]*a[j+1,l] - a[j,l]*a[j+1,i])/pivot
            a[l,i] = -a[i,l]
        end
    end
    return pf
end

function gc_exact_base(cache, mask)
    d = cache.data
    L = d.modpara.nsite
    n = count_ones(mask)
    result = GCExpression()
    gc_projected_zero(cache, mask, n) && return result
    n <= 128 || error("GC refinement matrix exceeds 16384 entries")
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, d)
    layout = MVMCExpertModeParsers.projection_layout(d)
    exponent = zero(GCReal)
    for i in eachindex(cfg.ele_proj_cnt)
        exponent += GCReal(_projection_parameter_real(d, layout, i))*cfg.ele_proj_cnt[i]
    end
    a = Matrix{GCExact}(undef, n, n)
    total = zero(GCExact)
    for (q, weight) in enumerate(d.qp_weights.qp_full_weight)
        offset = (q-1)*(2L)^2
        for j in 1:n, i in 1:n
            a[i,j] = GCExact(cache.slater[offset+cfg.ele_idx[i]*2L+cfg.ele_idx[j]+1])
        end
        total += GCExact(weight)*gc_exact_pfaffian!(a)
    end
    iszero(total) || (result[exponent] = conj(total))
    return result
end

function gc_add_scaled!(dst, src, scale)
    iszero(scale) && return dst
    for (x, a) in src
        b = get(dst, x, zero(GCExact)) + scale*a
        iszero(b) ? delete!(dst, x) : (dst[x] = b)
    end
    length(dst) <= 8192 || error("GC refinement expression exceeds 8192 terms")
    return dst
end

Base.@kwdef mutable struct GCFinalDiagnostics
    calls::Int = 0
    accepted::Int = 0
    exact_zero::Int = 0
    max_precision::Int = 0
    attempts::Int = 0
    initial_exact_zero::Int = 0
    initial_numeric_zero::Int = 0
    initial_local_energy::Int = 0
    exhausted::Bool = false
    coefficient_energy::ComplexF64 = NaN + NaN*im
    chain::Int = 0
    fault::Symbol = :none
    forced::Int = 0
    summary::Bool = false
    bootstrap::Vector{Int} = Int[]
    trace::Union{Nothing,GCLanczosTrace} = nothing
end

const GC_LANCZOS_TEST_FAULTS = (
    "", "allocation:rank=1", "nonfinite:rank=1", "bootstrap_numeric",
    "bootstrap_exhausted", "final_numeric", "refine_final",
)

function gc_lanczos_settings(ctx)
    settings = zeros(Int, 2)
    if is_output_rank(ctx)
        raw = get(ENV, "MVMC_GC_LANCZOS_TEST_FAULT", "")
        settings[1] = something(findfirst(==(raw), GC_LANCZOS_TEST_FAULTS), 0)
        settings[2] = !isempty(get(ENV, "MVMC_GC_LANCZOS_TEST_SUMMARY", ""))
    end
    bcast!(ctx, settings)
    id = settings[1]
    iszero(id) && error("Error: unknown MVMC_GC_LANCZOS_TEST_FAULT value.")
    fault = (:none, :allocation, :nonfinite, :bootstrap_numeric,
             :bootstrap_exhausted, :final_numeric, :refine_final)[id]
    if fault in (:allocation, :nonfinite) && ctx.size0 == 1
        fault = :none
    end
    return (; fault, summary=Bool(settings[2]))
end

function gc_lanczos_failure(d, stage, mask)
    numeric = d.fault !== :nonfinite
    status = numeric ? "amplitude failure" : "nonfinite value"
    reason = numeric ?
        "amplitude_state=numeric_zero log_abs=-inf log_error_bound=-30 retry_reason=numeric_zero" :
        "amplitude_state=unavailable log_abs=nan log_error_bound=nan retry_reason=no_retry"
    error("Error: stabilized power-Lanczos failed: $status.\n" *
          "GC Lanczos failure: stage=$stage chain=$(d.chain) N=$(count_ones(mask)) " *
          "status=$status $reason")
end

function gc_lanczos_summary(io, d, coeff, chains, blocks, stats)
    d.summary || return
    @printf(io, "GC_LANCZOS_SUMMARY v1 c0=%.17e,%.17e c1=%.17e,%.17e ecoeff=%.17e,%.17e chains=%d bootstrap=",
            real(coeff[1]), imag(coeff[1]), real(coeff[2]), imag(coeff[2]),
            real(d.coefficient_energy), imag(d.coefficient_energy), chains)
    for i in 1:5:length(d.bootstrap)
        i == 1 || print(io, ';')
        print(io, join(view(d.bootstrap, i:i+4), ':'))
    end
    hist = @view stats[3blocks+2:end]
    println(io, " sectors=", join((Int(real(x)) for x in hist), ','))
    flush(io)
end

# Collect per-chain counts before writing. Concurrent println calls from
# different leaders can splice two diagnostics into a single output line.
function gc_report_final!(io, ctx, chains, d)
    # The reference summary retains the first 16 chains. Always include
    # every chain in the aggregate counts and the sector histogram.
    offset = 5 + 4*chains
    reported = d.summary ? min(chains, 16) : 0
    counts = zeros(Int, offset + 5*reported)
    if ctx.rank1 == 0
        counts[1:5] .= (d.attempts, d.initial_exact_zero, d.initial_numeric_zero,
                        d.initial_local_energy, Int(d.exhausted))
        if ctx.group1 < reported
            start = offset + 5*ctx.group1
            counts[start+1:start+5] .= view(counts, 1:5)
        end
        start = 5 + 4*ctx.group1
        counts[start+1:start+4] .= (d.calls, d.accepted, d.exact_zero, d.max_precision)
    end
    allreduce_sum!(ctx, counts)
    is_output_rank(ctx) || return
    d.summary && append!(d.bootstrap, view(counts, offset+1:length(counts)))
    for chain in 0:chains-1
        offset = 5 + 4*chain
        calls, accepted, nodes, bits = @view counts[offset+1:offset+4]
        iszero(calls) && continue
        println(io, "GC Lanczos refinement: chain=$chain calls=$calls accepted=$accepted ",
            "exact_zero=$nodes max_precision=$bits")
    end
    println(io, "GC Lanczos bootstrap: chains=$chains attempts=$(counts[1]) ",
        "exact_zero=$(counts[2]) numeric_zero=$(counts[3]) ",
        "local_energy=$(counts[4]) exhausted=$(Int(counts[5]>0))")
end

# The starting point must have both a resolved amplitude and a usable
# local energy. Alternate the initial-sector draw and a global draw.
function gc_final_start(::Type{K}, cache, final, trim_cache!, wave, d) where {K}
    for attempt in 1:1024
        mask = power_start(K, cache, final; global_draw=iseven(attempt))
        d.attempts += 1
        trim_cache!()
        phi = wave(mask, 0)
        if d.fault === :bootstrap_exhausted || (d.fault === :bootstrap_numeric && attempt == 1)
            d.initial_numeric_zero += 1
            if attempt == 1024
                d.exhausted = true
                gc_lanczos_failure(d, "final-bootstrap", mask)
            end
        elseif power_exact_zero(phi)
            d.initial_exact_zero += 1
        elseif phi.logabs == -Inf
            d.initial_numeric_zero += 1
        elseif !power_energy_available(wave(mask, 1), phi)
            d.initial_local_energy += 1
        else
            return mask
        end
    end
    d.exhausted = true
    error("No valid initial GC Lanczos final state after 1024 attempts")
end

struct GCRefinedPoint
    logweight::Float64
    energy::KrylovAmplitude
    snapshot::Union{Nothing,NTuple{5,KrylovAmplitude}}
end

struct GCRefinement{K,B}
    gc::GrandCanonicalCache{K,B}
    coeff::NTuple{2,GCExact}
    tables::NTuple{3,Dict{K,GCExpression}}
    points::Dict{K,GCRefinedPoint}
    nodes::Set{K}
    stats::GCFinalDiagnostics
end

function GCRefinement(cache::GCPowerCache{K}, c, stats) where {K}
    return GCRefinement(cache.gc, (GCExact(c[1]), GCExact(c[2])),
        ntuple(_ -> Dict{K,GCExpression}(), 3), Dict{K,GCRefinedPoint}(), Set{K}(), stats)
end

function gc_exact_power(r, mask, order)
    table = r.tables[order+1]
    haskey(table, mask) && return table[mask]
    length(table) >= 8192 && empty!(table)
    order == 0 && return table[mask] = gc_exact_base(r.gc, mask)
    d = r.gc.data
    L = d.modpara.nsite
    up(i) = Int(fock_occupied(mask, i))
    dn(i) = up(i+L)
    charge(i) = up(i)+dn(i)
    diag = zero(GCExact)
    for t in d.coulomb_intra_terms
        diag += GCExact(t.value)*up(t.site)*dn(t.site)
    end
    for t in d.coulomb_inter_terms
        diag += GCExact(t.value)*charge(t.site1)*charge(t.site2)
    end
    for t in d.hund_terms
        diag -= GCExact(t.value)*(up(t.site1)*up(t.site2)+dn(t.site1)*dn(t.site2))
    end
    result = GCExpression()
    gc_add_scaled!(result, gc_exact_power(r, mask, order-1), diag)
    for t in d.transfer_terms
        next, sign = fock_apply(mask, gc_pair(L, t.site1, t.spin1, t.site2, t.spin2))
        iszero(sign) && continue
        gc_add_scaled!(result, gc_exact_power(r, next, order-1), GCExact(-sign*t.value))
    end
    return table[mask] = result
end

function gc_exact_wave(r, mask, order)
    result = GCExpression()
    for i in 1:2
        gc_add_scaled!(result, gc_exact_power(r, mask, order+i-1), r.coeff[i])
    end
    return result
end

# Use explicit MPFR rounding per operation. Global rounding and precision
# changes would affect concurrent Julia tasks on older Julia versions.
function gc_exp_bound(x, bits, upper)
    iszero(x) && return one(GCReal)
    # x <= 0 after shifting. Avoid a huge denominator for exp(-large).
    x < -2bits && return upper ? (big(1)//(big(1)<<2bits)) : zero(GCReal)
    # Convert both integers exactly before rounding the quotient.
    exact(v) = BigFloat(v; precision=max(2, ndigits(v; base=2)))
    arg = BigFloat(0; precision=bits)
    ccall((:mpfr_div, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint), arg,
          exact(numerator(x)), exact(denominator(x)), upper ? 2 : 3)
    result = BigFloat(0; precision=bits)
    ccall((:mpfr_exp, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Cint), result, arg, upper ? 2 : 3)
    # Rational{BigInt}(::BigFloat) can round through ldexp at the task's
    # default precision. Extract the stored significand and exponent directly.
    significand = BigInt()
    exponent = ccall((:mpfr_get_z_2exp, Base.MPFR.libmpfr), Clong,
                     (Ref{BigInt}, Ref{BigFloat}), significand, result)
    return significand // (big(1) << -exponent)
end

function gc_enclose(expr, shift, bits)
    z = zero(GCExact)
    radius = zero(GCReal)
    for (x, a) in expr
        lo = gc_exp_bound(x-shift, bits, false)
        hi = gc_exp_bound(x-shift, bits, true)
        z += a*lo
        radius += (abs(real(a))+abs(imag(a)))*(hi-lo)
    end
    # | |z+δ|² - |z|² | <= (2|z| + |δ|)|δ|
    width = (2*(abs(real(z))+abs(imag(z)))+radius)*radius
    return (; z, radius, lo=abs2(z)-width, hi=abs2(z)+width)
end

function gc_exact_accept(x, y, u, stats=GCFinalDiagnostics())
    isempty(y) && return false
    isempty(x) && error("Exact zero in the current GC state")
    # A common exponent cancels. An exact rational rejection needs
    # no MPFR evaluation, even on the equality boundary.
    if length(x) == length(y) == 1 && only(keys(x)) == only(keys(y))
        abs2(only(values(y))) <= GCReal(u)*abs2(only(values(x))) && return false
    end
    shift = max(maximum(keys(x)), maximum(keys(y)))
    for bits in (128, 256, 512, 1024, 2048, 4096)
        stats.max_precision = max(stats.max_precision, bits)
        a = gc_enclose(x, shift, bits)
        b = gc_enclose(y, shift, bits)
        a.lo > 0 || continue
        b.hi <= GCReal(u)*a.lo && return false
        b.lo > GCReal(u)*a.hi && return true
    end
    error("GC acceptance unresolved at 4096 bits")
end

# Bound the relative error of each operand and each basis image. Requiring
# 82 bits on both operands leaves at least 80 bits on their quotient.
gc_narrow(a) = a.lo > 0 && a.radius^2 * (big(1)<<164) <= a.lo

# Export the certified center without converting exp(shift) or the absolute
# magnitude to Float64. The exported log is used on the next ordinary step.
function gc_export_center(z, shift, bits)
    iszero(z) && return POWER_ZERO
    scale = max(abs(real(z)), abs(imag(z)))
    phase = power_unit(ComplexF64(z/scale))
    magnitude = BigFloat(abs2(z); precision=bits)
    result = BigFloat(0; precision=bits)
    ccall((:mpfr_log, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Cint), result, magnitude, 0)
    ccall((:mpfr_div_2ui, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Culong, Cint), result, result, 1, 0)
    ccall((:mpfr_add, Base.MPFR.libmpfr), Cint,
          (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Cint),
          result, result, BigFloat(shift; precision=bits), 0)
    logabs = Float64(result)
    isfinite(logabs) || error("Nonfinite refined GC amplitude")
    return KrylovAmplitude(phase, logabs)
end

function gc_exact_point(y, h, basis, stats)
    isempty(y) && error("Exact zero in the current GC state")
    sy = maximum(keys(y))
    sh = isempty(h) ? sy : maximum(keys(h))
    for bits in (128, 256, 512, 1024, 2048, 4096)
        stats.max_precision = max(stats.max_precision, bits)
        a = gc_enclose(y, sy, bits)
        b = gc_enclose(h, sh, bits)
        gc_narrow(a) && (isempty(h) || gc_narrow(b)) || continue
        all(v -> isempty(v) || gc_narrow(gc_enclose(v, maximum(keys(v)), bits)), basis) ||
            continue
        phi = gc_export_center(a.z, sy, bits)
        logweight = 2*phi.logabs
        isfinite(logweight) || error("Nonfinite refined GC weight")
        energy = gc_export_center(b.z/a.z, sh-sy, bits)
        snapshot = nothing
        if stats.trace !== nothing && length(basis) == 3
            q = ntuple(3) do i
                v = basis[i]
                isempty(v) && return POWER_ZERO
                shift = maximum(keys(v))
                gc_export_center(gc_enclose(v, shift, bits).z, shift, bits)
            end
            snapshot = (q..., phi, gc_export_center(b.z, sh, bits))
        end
        return GCRefinedPoint(logweight, energy, snapshot)
    end
    error("GC local energy unresolved at 4096 bits")
end

function gc_exact_energy(y, h)
    point = gc_exact_point(y, h, (), GCFinalDiagnostics())
    return power_ratio(point.energy, POWER_ONE)
end

# Reuse the original proposal and uniform. Commit a move only after its
# probability and local energy are resolved. Count repeated node visits
# even when their exact evaluation is cached.
function gc_refined_step!(r, current, proposal, u)
    stats = r.stats
    stats.calls += 1
    if proposal in r.nodes
        stats.exact_zero += 1
        return false
    end
    y = gc_exact_wave(r, proposal, 0)
    if isempty(y)
        length(r.nodes) >= 65536 && empty!(r.nodes)
        push!(r.nodes, proposal)
        stats.exact_zero += 1
        return false
    end
    x = gc_exact_wave(r, current, 0)
    gc_exact_accept(x, y, u, stats) || return false
    if !haskey(r.points, proposal)
        h = gc_exact_wave(r, proposal, 1)
        basis = ntuple(i -> gc_exact_power(r, proposal, i-1), 3)
        point = gc_exact_point(y, h, basis, stats)
        length(r.points) >= 65536 && empty!(r.points)
        r.points[proposal] = point
    end
    stats.accepted += 1
    return true
end

function gc_final_walk(mask, cache, rng, n, trim_cache!, wave, r, sampling)
    d = r.stats
    w = haskey(r.points, mask) ? r.points[mask].logweight : 2*wave(mask, 0).logabs
    for _ in 1:n
        proposed = power_neighbor(mask, cache, rng, d.trace)
        u = Float64(power_word!(rng)>>11)*0x1p-53
        trim_cache!()
        phi = wave(proposed, 0)
        force = sampling && d.fault === :refine_final && d.forced < 128 &&
                gc_projected_spin(cache.gc.data.modpara) > 0
        force && (d.forced += 1)
        if force || phi.logabs == -Inf || !power_energy_available(wave(proposed, 1), phi)
            accepted = gc_refined_step!(r, mask, proposed, u)
            accepted && (w = r.points[proposed].logweight)
        else
            v = 2*phi.logabs
            accepted = reference_log(u) < v-w
            accepted && (w = v)
        end
        d.trace === nothing || gc_trace_step!(d.trace, mask, proposed, accepted)
        accepted && (mask = proposed)
        sampling && d.fault === :final_numeric && gc_lanczos_failure(d, "final-sample", proposed)
    end
    return mask
end
