# Exact exponential sums for the final grand-canonical Lanczos chain.
# Convert the binary input, including the already rotated pairing matrices,
# directly to rationals. Equal projector exponents must cancel before exp.
const GCReal = Rational{BigInt}
const GCExact = Complex{GCReal}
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
    spin = gc_projected_spin(d.modpara)
    if (cache.anti && 2count_ones(mask >> L) != n) ||
       n-2count_ones(mask & (mask >> L)) < 2spin ||
       (cache.triplet && isodd(n÷2-spin))
        return result
    end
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

struct GCRefinement{K,B}
    gc::GrandCanonicalCache{K,B}
    coeff::NTuple{2,GCExact}
    tables::NTuple{3,Dict{K,GCExpression}}
    energies::Dict{K,ComplexF64}
    nodes::Set{K}
end
function GCRefinement(cache::GCPowerCache{K}, c) where {K}
    return GCRefinement(cache.gc, (GCExact(c[1]), GCExact(c[2])),
        ntuple(_ -> Dict{K,GCExpression}(), 3), Dict{K,ComplexF64}(), Set{K}())
end

function gc_exact_power(r, mask, order)
    table = r.tables[order+1]
    haskey(table, mask) && return table[mask]
    length(table) >= 8192 && empty!(table)
    order == 0 && return table[mask] = gc_exact_base(r.gc, mask)
    d = r.gc.data
    L = d.modpara.nsite
    up(i) = Int(isodd(mask >> i))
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

function gc_exact_accept(x, y, u)
    isempty(y) && return false
    isempty(x) && error("Exact zero in the current GC state")
    shift = max(maximum(keys(x)), maximum(keys(y)))
    for bits in (128, 256, 512, 1024, 2048, 4096)
        a = gc_enclose(x, shift, bits)
        b = gc_enclose(y, shift, bits)
        a.lo > 0 || continue
        b.hi <= GCReal(u)*a.lo && return false
        b.lo > GCReal(u)*a.hi && return true
    end
    error("GC acceptance unresolved at 4096 bits")
end

function gc_exact_energy(y, h)
    isempty(y) && error("Exact zero in the current GC state")
    isempty(h) && return zero(ComplexF64)
    shift = max(maximum(keys(y)), maximum(keys(h)))
    for bits in (128, 256, 512, 1024, 2048, 4096)
        a = gc_enclose(y, shift, bits)
        b = gc_enclose(h, shift, bits)
        a.lo > 0 && b.lo > 0 || continue
        # Each operand has relative error below 2^-60.
        a.radius^2 * (big(1)<<120) < a.lo || continue
        b.radius^2 * (big(1)<<120) < b.lo || continue
        energy = ComplexF64(b.z/a.z)
        isfinite(energy) || error("Nonfinite refined GC local energy")
        return energy
    end
    error("GC local energy unresolved at 4096 bits")
end

# Reuse the original proposal and uniform. Only commit an accepted move
# after establishing a finite energy. A refined state may have a binary64
# density of zero, so subsequent proposals out of it use exact inputs too.
function gc_refined_step!(r, current, proposal, u)
    proposal in r.nodes && return false
    y = gc_exact_wave(r, proposal, 0)
    if isempty(y)
        length(r.nodes) >= 65536 && empty!(r.nodes)
        push!(r.nodes, proposal)
        return false
    end
    x = gc_exact_wave(r, current, 0)
    gc_exact_accept(x, y, u) || return false
    if !haskey(r.energies, proposal)
        energy = gc_exact_energy(y, gc_exact_wave(r, proposal, 1))
        length(r.energies) >= 65536 && empty!(r.energies)
        r.energies[proposal] = energy
    end
    return true
end

function gc_final_walk(mask, cache, rng, n, weight, wave, r)
    w = weight(mask)
    for _ in 1:n
        proposed = power_neighbor(mask, cache, rng)
        u = Float64(power_word!(rng)>>11)*0x1p-53
        v = weight(proposed)
        ordinary = u*w < v
        uncertain = !isfinite(v) || v <= eps(Float64)^2*w ||
            haskey(r.energies, mask) || haskey(r.energies, proposed) ||
            abs(u*w-v) <= 16eps(Float64)*max(u*w, v) ||
            (ordinary && !isfinite(wave(proposed, 1)/wave(proposed, 0)))
        if uncertain ? gc_refined_step!(r, mask, proposed, u) : ordinary
            mask, w = proposed, v
        end
    end
    return mask
end
