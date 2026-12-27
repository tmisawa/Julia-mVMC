# The accepted update reuses W and the small matrix from the proposal.
# Leave those timer slots at zero. Only work inside timer 63 contributes
# to the detail total, including any scalar checks at that stage.
const BF_INV_LABELS = ("w", "small-transpose", "u", "lapack", "correction",
                       "scan-antisymmetrize", "affected-residual", "mpi-agreement", "commit-copy")

Base.@kwdef mutable struct BFInverseProfile
    gemm::Bool = false
    detail::Bool = false
    counters::Bool = false
    checks::Vector{Float64} = zeros(3)
    calls::Int = 0
    difference::Float64 = 0.0
    seconds::Vector{Float64} = zeros(length(BF_INV_LABELS))
    max_seconds::Vector{Float64} = zeros(length(BF_INV_LABELS))
end

@inline bf_inv_start(p) = p !== nothing && p.detail ? time_ns() : UInt64(0)

@inline function bf_inv_stop!(p, index, start)
    if p !== nothing && p.detail
        stop = time_ns()
        p.seconds[index] += (stop-start)*1e-9
        return stop
    end
    return UInt64(0)
end

function bf_reduce_inverse!(p, ctx)
    p === nothing && return
    copyto!(p.max_seconds, p.seconds)
    if ctx.is_mpi
        p.calls = allreduce_sum_scalar(ctx, p.calls)
        p.difference = MPI.Allreduce(p.difference, max, ctx.comm0)
        MPI.Allreduce!(p.max_seconds, max, ctx.comm0)
        MPI.Allreduce!(p.checks, max, ctx.comm0)
    end
    return nothing
end

function bf_write_inverse(io, p, total)
    p === nothing && return
    if p.gemm
        println(io, "  BF-FSZ inverse GEMM check (MVMC_BF_FSZ_INV_GEMM_CHECK=1)")
        @printf(io, "    BF-FSZ inverse GEMM checks      calls=%d scaled_max=%.17e\n",
                p.calls, p.difference)
    end
    p.detail || return
    println(io, "  BF-FSZ inverse detail profile (MVMC_BF_FSZ_INV_DETAIL_PROFILE=1)")
    for (i, name) in enumerate(BF_INV_LABELS)
        share = iszero(total) ? 0.0 : p.seconds[i] / total
        @printf(io, "    BF-FSZ inverse detail component=%s seconds_rank0=%.9f seconds_max_rank=%.9f share_rank0=%.9f\n",
                name, p.seconds[i], p.max_seconds[i], share)
    end
    classified = sum(p.seconds)
    @printf(io, "    BF-FSZ inverse detail total timer63_seconds_rank0=%.9f classified_seconds_rank0=%.9f unclassified_seconds_rank0=%.9f\n",
            total, classified, total-classified)
    return nothing
end

@inline function bf_gemm_difference!(p, computed, expected)
    err = abs(computed-expected)/max(1.0, abs(computed), abs(expected))
    err <= 1e-11 || error("BackFlow FSZ inverse GEMM mismatch scaled_difference=$err")
    p.difference = max(p.difference, err)
    return nothing
end

# Compare ordinary (unconjugated) products, including C <- C + A B.
function bf_check_gemm!(p, result, A, B, initial=nothing)
    for j in axes(B,2), i in axes(A,1)
        x = initial === nothing ? zero(ComplexF64) : initial[i,j]
        for l in axes(A,2)
            x += A[i,l]*B[l,j]
        end
        bf_gemm_difference!(p, result[i,j], x)
    end
    return nothing
end

# Validate the two products already computed in the Pfaffian trial before
# using them in the Woodbury update. W stores B V minus the selector E.
function bf_check_staged_products!(p, B, V, W, M, affected)
    for (j, row) in enumerate(affected)
        for i in axes(B,1)
            x = zero(ComplexF64)
            for l in axes(B,2)
                x += B[i,l]*V[l,j]
            end
            bf_gemm_difference!(p, W[i,j], x - (i == row))
        end
        for l in 1:j-1
            x = V[affected[l],j]
            for i in axes(V,1)
                x += V[i,l]*(W[i,j] + (i == row))
            end
            bf_gemm_difference!(p, M[l,j], x)
        end
    end
    return nothing
end
