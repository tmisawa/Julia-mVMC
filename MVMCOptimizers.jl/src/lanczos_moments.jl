# Compare two estimators of the same moment. A small block error alone
# cannot establish that a Markov chain sampled the support of Hψ.
function lanczos_support(samples, step)
    valid = findall(positive -> real(positive) > 0, @view samples[1, :])
    n = length(valid)
    n >= 32 || return ("inconclusive", n, 0, 0.0, 0.0, fill(NaN, 18))
    blocks = min(n ÷ 8, 16)
    weights = zeros(blocks)
    values = zeros(ComplexF64, 4, blocks)
    total = zeros(ComplexF64, 4)
    sumw = sumw2 = 0.0
    for (k, i) in enumerate(valid)
        b = (k-1)*blocks ÷ n + 1
        w = real(samples[1, i])
        h1, h2, h3 = samples[2, i], samples[3, i], samples[4, i]
        weights[b] += w
        sumw += w
        sumw2 += w*w
        for (j, t) in enumerate((h2, abs2(h1), h3, conj(h1)*h2))
            total[j] += w*t
            values[j, b] += w*t
        end
    end
    total ./= sumw
    result = "pass"
    fields = fill(NaN, 18)
    for k = 1:step
        j = 2k-1
        a, b = total[j], total[j+1]
        delta = a-b
        scale = max(abs(a), abs(b))
        rel = abs(delta) / max(scale, floatmin(Float64))
        diffs = (values[j, :] - values[j+1, :]) ./ weights
        avg = sum(diffs) / blocks
        se = sqrt(sum(x -> abs2(x-avg), diffs)/(blocks*(blocks-1)))
        score = abs(delta) / max(se, 256eps(Float64)*max(scale, 1))
        isfinite(score) && isfinite(rel) || error("Invalid Lanczos support statistic")
        if rel >= 1e-8 && score >= 4.5
            result = "mismatch"
        elseif rel >= 0.5 && result == "pass"
            result = "inconclusive"
        end
        fields[(9k-8):9k] .= (reim(a)..., reim(b)..., reim(delta)..., rel, se, score)
    end
    return result, n, blocks, sumw, sumw^2/sumw2, fields
end

function write_lanczos_support(path, samples, p)
    status, n, blocks, w, eff, fields = lanczos_support(samples, p.lanczos_step)
    strict = p.lanczos_support_mode == 0
    mode = strict ? "strict" : "experimental"
    quality =
        status == "pass" ? "support-check-passed-not-proof" :
        strict ? "invalid-biased-estimator" : "biased-diagnostic-only"
    open(path, "w") do io
        println(
            io,
            "# mVMC power_lanczos_support v1 step=$(p.lanczos_step) mode=$mode result=$status quality=$quality scope=necessary-not-sufficient",
        )
        println(
            io,
            "# sample_count block_count total_weight effective_sample_count M02_re M02_im M11_re M11_im delta2_re delta2_im relative_difference2 standard_error2 score2 M03_re M03_im M12_re M12_im delta3_re delta3_im relative_difference3 standard_error3 score3",
        )
        print(io, n, " ", blocks)
        for x in (w, eff, fields...)
            @printf(io, " % .18e", x)
        end
        println(io)
    end
    if status != "pass"
        msg = "Power-Lanczos support $status with $n samples. See $path"
        strict && error(msg)
        @warn msg
    end
end

# Transform powers of H to powers of H - shift, before averaging products.
_shift_matrix(s) = [1.0 0 0 0; -s 1 0 0; s^2 -2s 1 0; -s^3 3s^2 -3s 1]

function shifted_moments(samples, shift)
    transform = _shift_matrix(shift)
    moment = zeros(ComplexF64, 4, 4)
    power = zeros(ComplexF64, 4)
    weight = 0.0
    for i in axes(samples, 2)
        w = real(samples[1, i])
        iszero(w) && continue
        weight += w
        for k = 1:4
            r, t = transform[k, 1], 0.0
            for j = 2:k
                r = fma(transform[k, j], real(samples[j, i]), r)
                t = fma(transform[k, j], imag(samples[j, i]), t)
            end
            power[k] = complex(r, t)
        end
        for b = 1:4, a = 1:4
            moment[a, b] += w*conj(power[a])*power[b]
        end
    end
    weight > 0 || error("No valid Lanczos samples")
    return moment ./ weight
end

function _hankel_residual(m)
    residual = 0.0
    for order = 2:8
        interval = max(1, order-4):min(4, order-1)
        scale = floatmin(Float64)
        diff = 0.0
        for a in interval
            b = order-a
            scale = max(scale, abs(m[a, b]), sqrt(abs(m[a, a])*abs(m[b, b])))
            for c in interval
                diff = max(diff, abs(m[a, b]-m[c, order-c]))
            end
        end
        residual = max(residual, diff/scale)
    end
    return residual
end

function _lanczos_matrices(m)
    s = m[1:3, 1:3]
    h = (m[1:3, 2:4]+m[2:4, 1:3])/2
    h2 = m[2:4, 2:4]
    return Hermitian(s), Hermitian(h), Hermitian(h2)
end

function solve_lanczos2(moment, basis_shift)
    all(isfinite, moment) || error("Nonfinite Lanczos moment")
    anti = maximum(abs, moment-moment') / max(maximum(abs, moment), floatmin(Float64))
    m = (moment+moment')/2
    real(m[1, 1]) > 0 || error("Invalid Lanczos normalization")
    shift = real(m[1, 2])/real(m[1, 1])
    transform = _shift_matrix(shift)
    s, h, h2 = _lanczos_matrices(m)
    ss, hh, _ = _lanczos_matrices(transform*m*transform')
    diagonal = real.(diag(ss))
    all(>(0), diagonal) || error("Nonpositive Lanczos overlap diagonal")
    d = Diagonal(1 ./ sqrt.(diagonal))
    a, b = Hermitian(d*hh*d), Hermitian(d*ss*d)
    epsilon = 0.0
    flags = 0
    modes = try
        eigen(a, b)
    catch err
        err isa PosDefException || rethrow()
        flags |= 1
        epsilon = max(1.0, maximum(real, diag(b))) * 1e-12
        eigen(a, Hermitian(b + epsilon*I))
    end
    c = transform[1:3, 1:3]' * (d*modes.vectors[:, 1])
    norm2 = real(dot(c, s, c))
    norm2 > 0 || error("Lanczos normalization failed")
    c ./= sqrt(norm2)
    e = real(dot(c, h, c))
    e2 = real(dot(c, h2, c))
    variance = e2 - e^2
    if variance < 0 && abs(variance) <= 128eps(Float64)*max(abs(e2), e^2, 1)
        variance = 0.0
    end
    e += basis_shift
    c = _shift_matrix(basis_shift)[1:3, 1:3]' * c
    peak, idx = findmax(abs, c)
    c .*= conj(c[idx])/peak
    alpha = zeros(ComplexF64, 2)
    if abs(c[1]) > 64eps(Float64)*max(peak, floatmin(Float64))
        alpha .= c[2:3] ./ c[1]
    else
        flags |= 2
    end
    relative = e^2 > floatmin(Float64) ? variance/e^2 : NaN
    return (;
        e,
        relative,
        c,
        alpha,
        flags,
        epsilon,
        shift = shift+basis_shift,
        anti,
        hankel = _hankel_residual(m),
    )
end

function output_lanczos2(samples, shift, head, ismp, dir)
    moment = shifted_moments(samples, shift)
    path = _output_path(@sprintf("%s_ls2_moment_%03d.dat", head, ismp), dir)
    open(path, "w") do io
        @printf(io, "# mVMC ls2_moment v2 basis_shift=% .18e", shift)
        for a = 0:3, b = 0:3
            print(io, " M$(a)$(b)_re M$(a)$(b)_im")
        end
        println(io)
        for a = 1:4, b = 1:4
            (a, b) == (1, 1) || print(io, " ")
            @printf(io, "% .18e % .18e", real(moment[a, b]), imag(moment[a, b]))
        end
        println(io)
    end
    r = solve_lanczos2(moment, shift)
    path = _output_path(@sprintf("%s_ls2_out_%03d.dat", head, ismp), dir)
    open(path, "w") do io
        println(
            io,
            "# mVMC ls2_out v1 E sigma2_over_E2 c0_re c0_im c1_re c1_im c2_re c2_im alpha1_re alpha1_im alpha2_re alpha2_im solve_flag epsilon shift antihermitian_residual hankel_residual",
        )
        @printf(io, "% .18e % .18e", r.e, r.relative)
        for x in (r.c..., r.alpha...)
            @printf(io, " % .18e % .18e", real(x), imag(x))
        end
        @printf(
            io,
            " %d % .18e % .18e % .18e % .18e\n",
            r.flags,
            r.epsilon,
            r.shift,
            r.anti,
            r.hankel
        )
    end
    return nothing
end
