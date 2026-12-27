include("sampler_repair.jl")

struct NearZeroGuide
    stored::Vector{Float64}
    # Samples, floored, exact zeros, skips, Σw, Σw², min w, max A/|P|.
    stats::Vector{Float64}
    oracle::Union{Nothing,Vector{Tuple{Float64,Bool}}}
end

include("lanczos_oracle.jl")

function lanczos_sampling(data, ctx)
    repair = sampler_repair(data, ctx)
    p = data.modpara
    if p.lanczos_guide_eps > 0
        oracle = lanczos_oracle_path(data, ctx) === nothing ? nothing :
                 Vector{Tuple{Float64,Bool}}(undef, p.nvmc_sample)
        return NearZeroGuide(zeros(p.nvmc_sample), Float64[0, 0, 0, 0, 0, 0, Inf, 0], oracle)
    end
    return repair
end

function guide_amplitude(pf, first, stop, data, ctx, reduce)
    weights = data.qp_weights.qp_full_weight
    signed = envelope = 0.0
    for q = first:(stop-1)
        term = real(weights[q])*pf[q]
        signed += term
        envelope += abs(term)
    end
    return abs(_maybe_reduce_ip(signed, ctx, reduce)),
    _maybe_reduce_ip(envelope, ctx, reduce)
end

function save_sampling_weight!(sampling, sample, log_ip, counts, data)
    sampling.stored[sample+1] = 2 * (log_ip + log_proj_val(counts, data))
end

function measurement_weight!(guide::NearZeroGuide, sample, ip, counts, data, state)
    pf = state.slater_matrix.pf_m_real
    magnitude, envelope = guide_amplitude(pf, 1, length(pf)+1, data, nothing, :none)
    return guide_weight!(guide, magnitude, envelope, log_proj_val(counts, data),
                         guide.stored[sample+1], data, sample+1)
end

function guide_weight!(guide, magnitude, envelope, projection, sampled, data, index)
    stats = guide.stats
    floored = magnitude < sqrt(data.modpara.lanczos_guide_eps)*envelope
    stats[2] += floored
    if magnitude == 0
        stats[3] += 1
        stats[7] = 0.0
        return 0.0
    end
    w = reference_exp(2*(reference_log(magnitude)+projection)-sampled)
    if !isfinite(w) || w == 0
        stats[4] += 1
        return 0.0
    end
    stats[5] += w
    stats[6] += w*w
    stats[7] = min(stats[7], w)
    stats[8] = max(stats[8], envelope/magnitude)
    guide.oracle === nothing || (guide.oracle[index] = (envelope/magnitude, floored))
    return w
end

function finish_lanczos_sampling!(guide::NearZeroGuide, data, ctx, ismp, output_dir)
    stats = guide.stats
    if ctx.is_mpi
        allreduce_sum!(ctx, view(stats, 1:6))
        stats[7] = MPI.Allreduce(stats[7], min, ctx.comm0)
        stats[8] = MPI.Allreduce(stats[8], max, ctx.comm0)
    end
    is_output_rank(ctx) || return
    head = data.modpara.c_data_file_head
    isempty(head) && (head = "zvo")
    index = physcal_output_file_index(data, ismp)
    file = _output_path(@sprintf("%s_nzguide_%03d.dat", head, index), output_dir)
    open(file, "w") do io
        @printf(io, "% .18e", data.modpara.lanczos_guide_eps)
        for i = 1:4
            @printf(io, " % .0f", stats[i])
        end
        for i = 5:8
            @printf(io, " % .18e", stats[i])
        end
        println(io)
    end
    if stats[3] > 0 || stats[4] > 0
        @warn "Near-zero guide encountered exact zeros or numerical skips. Do not use these Lanczos moments." zeros=stats[3] skipped=stats[4]
    end
end
