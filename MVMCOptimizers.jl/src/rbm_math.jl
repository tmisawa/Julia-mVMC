# Use the same complex elementary functions as C mVMC on glibc.
@static if Sys.islinux() && Base.BinaryPlatforms.libc(Base.BinaryPlatforms.HostPlatform()) == "glibc"
    rbm_exp(z::ComplexF64) = ccall((:cexp, "libm.so.6"), ComplexF64, (ComplexF64,), z)
    rbm_log(z::ComplexF64) = ccall((:clog, "libm.so.6"), ComplexF64, (ComplexF64,), z)
    rbm_cosh(z::ComplexF64) = ccall((:ccosh, "libm.so.6"), ComplexF64, (ComplexF64,), z)
    rbm_tanh(z::ComplexF64) = ccall((:ctanh, "libm.so.6"), ComplexF64, (ComplexF64,), z)
else
    rbm_exp(z::ComplexF64) = exp(z)
    rbm_log(z::ComplexF64) = log(z)
    rbm_cosh(z::ComplexF64) = cosh(z)
    rbm_tanh(z::ComplexF64) = tanh(z)
end

# In C's one-thread OpenMP reduction the linear terms have a fresh partial
# sum for each block. LogRBMRatio groups the products by eight only when
# the *whole* block is divisible by eight, including the final short block.
function rbm_hidden_ratio(z, new, old, start, stop, block_size)
    for lo in start:block_size:stop
        hi = min(lo + block_size - 1, stop)
        group = (hi - lo + 1) % 8 == 0 ? 8 : 1
        linear = zero(ComplexF64)
        product = one(ComplexF64)
        for i in lo:group:hi
            part = one(ComplexF64)
            for j in i:i+group-1
                a, b = new[j], old[j]
                real(a) <= 0 && (a = -a)
                real(b) <= 0 && (b = -b)
                linear += a - b
                part *= _ordinary_complex_divide(1 + rbm_exp(-2a), 1 + rbm_exp(-2b))
            end
            product *= part
        end
        z += linear
        z += rbm_log(product)
    end
    return z
end

"""
    log_rbm_ratio(rbm_cnt_new, rbm_cnt_old, data) -> ComplexF64

Compute log RBM ratio from RBM counters.
Equivalent to C's `LogRBMRatio()`.
"""
function log_rbm_ratio(
    rbm_cnt_new::Vector{ComplexF64},
    rbm_cnt_old::Vector{ComplexF64},
    data::ExpertModeData,
)::ComplexF64
    if !has_rbm_terms(data)
        return 0.0 + 0.0im
    end

    return log_rbm_ratio(rbm_cnt_new, rbm_cnt_old, RBMPlan(data))
end

function log_rbm_ratio(rbm_cnt_new, rbm_cnt_old, plan::RBMPlan)
    phys_params = plan.physical
    n_phys = length(phys_params)
    z = 0.0 + 0.0im
    n = min(length(rbm_cnt_new), length(rbm_cnt_old))
    n_phys_eff = min(n_phys, n)

    # Physical layer part (C: z += RBM[idx] * (rbmCntNew[idx] - rbmCntOld[idx]))
    for i = 1:n_phys_eff
        z += phys_params[i] * (rbm_cnt_new[i] - rbm_cnt_old[i])
    end

    # Hidden layer part.
    # Match C's LogRBMRatio() block-product algorithm, including principal-log branch.
    n_hidden = max(0, n - n_phys_eff)
    if n_hidden == 0
        return z
    end

    block_size = plan.block_size
    return rbm_hidden_ratio(z, rbm_cnt_new, rbm_cnt_old, n_phys_eff+1, n, block_size)
end

@inline function _rbm_log_cosh_stable(z::ComplexF64)::ComplexF64
    # Match C LogRBMRatio branch handling: flip sign when Re(z) <= 0.
    zp = real(z) <= 0.0 ? -z : z
    return zp + log1p(exp(-2.0 * zp)) - log(2.0)
end

"""
    log_rbm_val(ele_num::Vector{Int}, data::ExpertModeData) -> ComplexF64

Compute RBM log-weight for current electron occupation.
Equivalent to C's `LogWeightRBM(MakeRBMCnt(ele_num))`.
"""
function log_rbm_val(ele_num::Vector{Int}, data::ExpertModeData)::ComplexF64
    if !has_rbm_terms(data)
        return 0.0 + 0.0im
    end

    plan = RBMPlan(data)
    return rbm_log_weight(make_rbm_cnt(ele_num, plan), plan.physical)
end

# LogWeightRBM sums the physical and hidden layers independently. Keep the
# scaled log(cosh) evaluation when cosh itself would overflow.
function rbm_log_weight(counts, parameters)
    physical = zero(ComplexF64)
    for i in eachindex(parameters)
        physical += parameters[i] * counts[i]
    end
    hidden = zero(ComplexF64)
    for i in length(parameters)+1:length(counts)
        v = counts[i]
        hidden += abs(real(v)) > 700 ? _rbm_log_cosh_stable(v) : rbm_log(rbm_cosh(v))
    end
    return physical + hidden
end
