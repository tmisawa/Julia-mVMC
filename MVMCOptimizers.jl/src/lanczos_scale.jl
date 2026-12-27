# The stabilized estimator uses log magnitudes throughout sampling. In
# particular, the square of a representable amplitude may be zero or Inf.
# Keep the phase separately so the overlap and Hamiltonian retain their signs.
struct KrylovAmplitude
    phase::ComplexF64
    logabs::Float64
end

const POWER_ZERO = KrylovAmplitude(0.0im, -Inf)
const POWER_ONE = KrylovAmplitude(1.0+0.0im, 0.0)
const POWER_LOG_FLOOR = log(0x1p-40)

# Normalize again after phase arithmetic, leaving the tracked magnitude
# unchanged. In particular a long pivot product must keep unit modulus.
function power_unit(z)
    scaled = z / max(abs(real(z)), abs(imag(z)))
    return scaled / abs(scaled)
end

function power_polar(z::ComplexF64)
    isfinite(z) || error("Nonfinite Lanczos amplitude")
    scale = max(abs(real(z)), abs(imag(z)))
    iszero(scale) && return POWER_ZERO
    scaled = z / scale
    magnitude = abs(scaled)
    return KrylovAmplitude(power_unit(scaled / magnitude), log(scale) + log(magnitude))
end

function power_product(x, y)
    (x.logabs == -Inf || y.logabs == -Inf) && return POWER_ZERO
    magnitude = x.logabs + y.logabs
    isfinite(magnitude) || error("Nonfinite Lanczos product")
    return KrylovAmplitude(power_unit(x.phase * y.phase), magnitude)
end

# U/P skew factorization. The grand-canonical matrix stores -S, so it
# requires an extra sign per pair when converting from Pf(-S) to Pf(S).
function power_pfaffian!(a, pivots; negated=false)
    n = size(a,1)
    n == 0 && return POWER_ONE
    factor! = eltype(a) === Float64 ? _ordinary_dsktf2_c_order! : _ordinary_zsktf2_c_order!
    factor!(a, pivots, Val(true)) == 0 || return POWER_ZERO
    product = POWER_ONE
    for i in 1:2:n
        z = a[i,i+1]
        if negated ⊻ (pivots[i] != i) ⊻ (pivots[i+1] != i+1)
            z = -z
        end
        product = power_product(product, power_polar(ComplexF64(z)))
    end
    return product
end

function power_projection(projected, projection)
    if !iszero(projection)
        projected = power_product(KrylovAmplitude(1.0+0.0im, projection), projected)
    end
    return KrylovAmplitude(conj(projected.phase), projected.logabs)
end

function power_logadd(a, b)
    a == -Inf && return b
    b == -Inf && return a
    lo, hi = minmax(a, b)
    return hi + log1p(exp(lo - hi))
end

# Neumaier summation in a common scale. Compensate the two components
# independently so large imaginary terms do not hide small real terms.
@inline function power_add(sum, correction, term)
    next = sum + term
    delta = abs(sum) >= abs(term) ? (sum-next)+term : (term-next)+sum
    return next, correction + delta
end

function power_sum(values)
    isempty(values) && return POWER_ZERO
    scale = maximum(v -> v.logabs, values)
    scale == -Inf && return POWER_ZERO
    a = b = ca = cb = 0.0
    for v in values
        v.logabs == -Inf && continue
        term = exp(v.logabs - scale)*v.phase
        a, ca = power_add(a, ca, real(term))
        b, cb = power_add(b, cb, imag(term))
    end
    z = complex(a+ca, b+cb)
    iszero(z) && return POWER_ZERO
    magnitude = abs(z)
    return KrylovAmplitude(power_unit(z / magnitude), scale + log(magnitude))
end

function power_ratio(x, y)
    y.logabs == -Inf && return complex(NaN, NaN)
    x.logabs == -Inf && return zero(ComplexF64)
    return power_unit(x.phase * conj(y.phase)) * exp(x.logabs - y.logabs)
end

# The bounded Krylov engine first merges terms reaching the same Fock
# configuration. Keep one row of scratch per depth because a child may
# overwrite all workspaces at lower orders.
struct PowerRow{K}
    moves::Vector{Tuple{K,ComplexF64}}
    terms::Vector{KrylovAmplitude}
end
PowerRow(::Type{K}) where {K} = PowerRow(Tuple{K,ComplexF64}[], KrylovAmplitude[])

# Multiword occupations compare the lowest 64-bit word first.
function power_mask_less(x, y)
    while x != y
        a, b = x % UInt64, y % UInt64
        a == b || return a < b
        x >>= 64
        y >>= 64
    end
    return false
end

function power_apply!(child, row)
    moves = row.moves
    sort!(moves; by=first, lt=power_mask_less)
    empty!(row.terms)
    i = 1
    while i <= length(moves)
        mask = first(moves[i])
        a = b = ca = cb = 0.0
        while i <= length(moves) && first(moves[i]) == mask
            z = last(moves[i])
            a, ca = power_add(a, ca, real(z))
            b, cb = power_add(b, cb, imag(z))
            i += 1
        end
        coefficient = complex(a+ca, b+cb)
        iszero(coefficient) && continue
        push!(row.terms, power_product(power_polar(coefficient), child(mask)))
    end
    return power_sum(row.terms)
end

# The pilot estimates an RMS for each Krylov vector, including the last
# image. Split ranks that do no sampling contribute zero to the pooled norm.
function power_pilot_sample!(peak, total, value, mask)
    for i in eachindex(peak)
        x = 2*value(mask, i-1).logabs
        x == -Inf && continue
        if x > peak[i]
            total[i] = 1.0 + total[i]*exp(peak[i] - x)
            peak[i] = x
        else
            total[i] += exp(x - peak[i])
        end
    end
end

function power_basis_scales!(scales, peak, total, count, ctx)
    highest = ctx.is_mpi ? MPI.Allreduce(peak, max, ctx.comm0) : peak
    for i in eachindex(total)
        peak[i] == -Inf || (total[i] *= exp(peak[i] - highest[i]))
    end
    allreduce_sum!(ctx, total)
    for i in eachindex(scales)
        scales[i] = highest[i] == -Inf ? 0.0 :
                    -0.5*(highest[i] + log(total[i]) - log(count))
    end
    all(isfinite, scales) || error("Nonfinite Lanczos basis scale")
end

function power_guide(value, mask, scales, independent)
    last = independent ? 2 : length(scales)
    w = independent ? POWER_LOG_FLOOR : log(0x1p-40 * last)
    for i in 1:last
        w = power_logadd(w, 2*(value(mask,i-1).logabs + scales[i]))
    end
    return w
end

# Divide each product by the guide before exporting to ordinary doubles.
function power_moment(a, b, shift, guide)
    x = a.logabs + b.logabs + shift - guide
    x < log(nextfloat(0.0)) && return zero(ComplexF64)
    y = exp(x) * conj(a.phase) * b.phase
    isfinite(y) || error("Nonfinite guide-normalized Lanczos moment")
    return y
end

function power_add_moment!(matrices, correction, a, b, k, j, term)
    z = matrices[a,b,k,j]
    c = correction[a,b,k,j]
    r, cr = power_add(real(z), real(c), real(term))
    s, cs = power_add(imag(z), imag(c), imag(term))
    matrices[a,b,k,j] = complex(r, s)
    correction[a,b,k,j] = complex(cr, cs)
end

# Use the same dimensionless vectors as the guide. The image of a basis
# vector inherits the basis scale, so undo the next column's scaling once
# for each image in the product. Subtracting scales before the final sum
# also avoids adding two large raw log magnitudes.
function power_moments!(matrices, correction, j, basis, images, scales, guide)
    for i in eachindex(basis)
        x, y = basis[i], images[i]
        basis[i] = KrylovAmplitude(x.phase, x.logabs + scales[i])
        images[i] = KrylovAmplitude(y.phase, y.logabs + scales[i+1])
    end
    for a in eachindex(basis), b in eachindex(basis)
        if a <= b
            s = power_moment(basis[a], basis[b], 0.0, guide)
            shift = scales[a] - scales[a+1] + scales[b] - scales[b+1]
            q = power_moment(images[a], images[b], shift, guide)
            power_add_moment!(matrices, correction, a, b, 1, j, s)
            power_add_moment!(matrices, correction, a, b, 3, j, q)
        end
        h = power_moment(basis[a], images[b], scales[b] - scales[b+1], guide)
        power_add_moment!(matrices, correction, a, b, 2, j, h)
    end
end

# Normalize before restoring the basis scales. Removing the common phase
# and norm only after taking logarithms can change the last few bits of
# nearly equal coefficients and alter constant-energy diagnostics.
function power_coefficients(c, scales)
    magnitude = 0.0
    for z in c
        magnitude = hypot(hypot(magnitude, real(z)), imag(z))
    end
    isfinite(magnitude) && magnitude > 0 || error("No finite Lanczos coefficient")
    unit = c ./ magnitude
    pivot = argmax(abs.(unit))
    maximum_abs = abs(unit[pivot])
    unit .*= conj(unit[pivot] / maximum_abs)
    unit[pivot] = maximum_abs
    logs = log.(abs.(unit)) .+ view(scales, eachindex(c))
    shift = maximum(logs)
    isfinite(shift) || error("No finite Lanczos coefficient")
    coeff = similar(c)
    for i in eachindex(c)
        relative = exp(logs[i] - shift)
        iszero(relative) && !iszero(c[i]) && error("Underflow in normalized Lanczos coefficient")
        coeff[i] = sign(unit[i]) * relative
    end
    return coeff
end

function power_wave!(scratch, coeff, value, mask, offset)
    for i in eachindex(coeff)
        a = value(mask, i-1+offset)
        b = coeff[i]
        scratch[i] = power_product(a, b)
    end
    return power_sum(scratch)
end
