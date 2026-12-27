# The stabilized estimator uses log magnitudes throughout sampling. In
# particular, the square of a representable amplitude may be zero or Inf.
# Keep the phase separately so the overlap and Hamiltonian retain their signs.
struct KrylovAmplitude
    phase::ComplexF64
    logabs::Float64
end

const POWER_ZERO = KrylovAmplitude(0.0im, -Inf)
const POWER_LOG_FLOOR = log(0x1p-40)

function power_polar(z::ComplexF64)
    isfinite(z) || error("Nonfinite Lanczos amplitude")
    scale = max(abs(real(z)), abs(imag(z)))
    iszero(scale) && return POWER_ZERO
    scaled = z / scale
    magnitude = abs(scaled)
    return KrylovAmplitude(scaled / magnitude, log(scale) + log(magnitude))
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
    return KrylovAmplitude(z / magnitude, scale + log(magnitude))
end

function power_ratio(x, y)
    y.logabs == -Inf && return complex(NaN, NaN)
    x.logabs == -Inf && return zero(ComplexF64)
    return sign(x.phase * conj(y.phase)) * exp(x.logabs - y.logabs)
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
# The two Hamiltonian images retain the scales of their basis columns.
function power_moment(a, b, shift, guide)
    x = a.logabs + b.logabs + shift - guide
    x < log(nextfloat(0.0)) && return zero(ComplexF64)
    y = exp(x) * conj(a.phase) * b.phase
    isfinite(y) || error("Nonfinite guide-normalized Lanczos moment")
    return y
end

function power_coefficients(c, scales)
    pivot = c[argmax(abs.(c))]
    phases = sign.(c)
    logs = log.(abs.(c)) .+ view(scales, eachindex(c))
    shift = maximum(logs)
    isfinite(shift) || error("No finite Lanczos coefficient")
    coeff = similar(c)
    for i in eachindex(c)
        relative = exp(logs[i] - shift)
        iszero(relative) && !iszero(c[i]) && error("Underflow in normalized Lanczos coefficient")
        coeff[i] = phases[i] * conj(sign(pivot)) * relative
    end
    return coeff
end

function power_wave!(scratch, coeff, value, mask, offset)
    for i in eachindex(coeff)
        a = value(mask, i-1+offset)
        b = coeff[i]
        scratch[i] = KrylovAmplitude(a.phase*b.phase, a.logabs + b.logabs)
    end
    return power_sum(scratch)
end
