using LinearAlgebra: BlasInt, libblastrampoline
using LinearAlgebra.BLAS: @blasfunc

# Grand-canonical sampling follows the electron labels in vmcmake_gc.c.
# The operator and SR estimators continue to work in canonical Fock order.
# Each quadrature component stores Pf(S) and, when usable, inv(-S). The
# inverse has ordinary Julia row/column indexing, even though S is a flat
# row-major Slater table. Transposes in the updates never conjugate.
mutable struct GCUpdates
    inverse::Array{ComplexF64,3}
    regular::Vector{Bool}
    pf::Vector{ComplexF64}
    candidate::Vector{ComplexF64}
    trial::Vector{Int}
    counts::Vector{Int}
    x::Vector{ComplexF64}
    y::Vector{ComplexF64}
    probes::Matrix{ComplexF64}
    original::Matrix{ComplexF64}
    ip::ComplexF64
    accepted::Int
    probe_seed::UInt32
end

function GCUpdates(cache)
    return GCUpdates(2cache.data.modpara.nsite, length(gc_weights(cache)), cache.config.ele_proj_cnt)
end

function GCUpdates(m, nq, counts; shared=nothing)
    inverse = shared === nothing ? Array{ComplexF64}(undef, m, m, nq) : shared.inverse
    regular = shared === nothing ? fill(false, nq) : shared.regular
    pf = shared === nothing ? zeros(ComplexF64, nq) : shared.pf
    return GCUpdates(
        inverse, regular, pf, zeros(ComplexF64, nq), fill(-1, m),
        similar(counts), zeros(ComplexF64, m), zeros(ComplexF64, m),
        zeros(ComplexF64, m, 3), Matrix{ComplexF64}(undef, m, m), 0.0im, 0, 0x9e3779b9,
    )
end

function gc_sampler(cache)
    p = cache.data.modpara
    # Small systems with a single projection family can reuse the full
    # configuration space. Preserve label-order arithmetic for joint spin
    # and momentum cancellations, and for sampler-vs-rebuild reweighting.
    if iszero(cache.stats.interval) && isempty(cache.stats.partials) &&
       2p.nsite <= GC_CACHE_BITS && p.reweight == 0 &&
       (p.nsp_gauss_leg == 1 || abs(p.nmp_trans) == 1)
        return nothing
    end
    if cache.green !== nothing
        # Sampling and measurement are sequential on a rank. Reuse the
        # inverse storage without inheriting the previous chain's probes.
        cache.green.anchor = nothing
        u = cache.green.updates
        u.accepted = 0
        u.probe_seed = 0x9e3779b9
        return u
    end
    return GCUpdates(cache)
end

@inline function gc_slater(cache, q, i, j)
    m = 2cache.data.modpara.nsite
    return cache.slater[((q-1)*m + i)*m + j+1]
end

# ZGETRI's default Julia wrapper allocates an O(n) work array per component
# on every rebuild. Reuse the finished Pfaffian factor, whose storage is
# large enough for all n columns of the blocked solve.
function gc_inverse!(B::StridedMatrix{ComplexF64}, work::Matrix{ComplexF64})
    n = size(B,1)
    n == size(B,2) && length(work) >= n*n || throw(DimensionMismatch("GC inverse workspace"))
    _, ipiv, status = LinearAlgebra.LAPACK.getrf!(B)
    status == 0 || return false
    info = Ref{BlasInt}()
    ccall((@blasfunc(zgetri_), libblastrampoline), Cvoid,
          (Ref{BlasInt}, Ptr{ComplexF64}, Ref{BlasInt}, Ptr{BlasInt},
           Ptr{ComplexF64}, Ref{BlasInt}, Ref{BlasInt}),
          n, B, stride(B,2), ipiv, work, length(work), info)
    info[] < 0 && error("Invalid ZGETRI argument $(-info[])")
    return info[] == 0
end

function gc_component_matrix!(cache, labels, n, q)
    A = view(cache.matrix, 1:n, 1:n)
    for j in 1:n, i in 1:n
        A[i,j] = -gc_slater(cache, q, labels[i], labels[j])
    end
    all(isfinite, A) || error("Nonfinite grand canonical Slater element")
    return A
end

# A small pivot rules out a reliable inverse but does not zero the
# Pfaffian. A singular component may become regular on the next move.
function gc_component!(cache, labels, n, q, u=nothing)
    u === nothing && (cache.stats.direct_value += 1)
    n == 0 && return one(ComplexF64), true
    if cache.backflow !== nothing && cache.anti
        inverse = u === nothing ? nothing : view(u.inverse, 1:n, 1:n, q)
        return bf_pair_factor!(cache.backflow.pair, cache.slater, labels, cache.data.modpara.nsite,
                               q, inverse)
    end
    A = gc_component_matrix!(cache, labels, n, q)
    if u !== nothing
        copyto!(view(u.original, 1:n, 1:n), A)
    end
    info = _ordinary_zsktf2_c_order!(A, cache.pivots, Val(true))
    info == 0 || return zero(ComplexF64), false
    pf = utu2pfa(n, A, n, cache.pivots)
    isodd(n÷2) && (pf = -pf)
    isfinite(pf) || error("Nonfinite grand canonical Pfaffian")
    u === nothing && return pf, false
    X = view(u.original, 1:n, 1:n)
    scale = maximum(abs, X)
    pivot = minimum(i -> abs(A[i,i+1]), 1:2:n-1)
    pivot / max(scale, floatmin(Float64)) < 64eps(Float64)*n && return pf, false
    inverse = view(u.inverse, 1:n, 1:n, q)
    copyto!(inverse, X)
    gc_inverse!(inverse, cache.matrix) || return pf, false
    # Check the entire residual on rebuilds. Accepted low-rank updates
    # below use three matrix-vector products to keep the cost quadratic.
    denom = max(1.0, n*scale*maximum(abs, inverse))
    isfinite(denom) || return pf, false
    mul!(A, X, inverse)
    for i in 1:n
        A[i,i] -= 1
    end
    maximum(abs, A) / denom <= 256eps(Float64)*n || return pf, false
    return pf, true
end

function gc_rebuild_component!(u, cache, labels, n, q)
    cache.stats.rebuild += 1
    u.pf[q], u.regular[q] = gc_component!(cache, labels, n, q, u)
end

function gc_sum(cache, values)
    ip = gc_component_sum(gc_weights(cache), values, cache.stats.partials)
    isfinite(ip) || error("Nonfinite grand canonical amplitude")
    return ip
end

function gc_rebuild!(u, cache, labels, n)
    for q in eachindex(u.pf)
        gc_rebuild_component!(u, cache, labels, n, q)
    end
    return u.ip = gc_sum(cache, u.pf)
end

function gc_label_value!(cache, labels, n)
    weights = gc_weights(cache)
    ip = zero(ComplexF64)
    for q in eachindex(weights)
        ip += weights[q]*first(gc_component!(cache, labels, n, q))
    end
    isfinite(ip) || error("Nonfinite grand canonical amplitude")
    return ip
end

function gc_current!(u::GCUpdates, cache, labels, mask)
    n = count_ones(mask)
    gc_projected_zero(cache, mask, n) && return zero(ComplexF64), 0.0
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(u.counts, cfg.ele_num, cache.data)
    proj = log_proj_val(u.counts, cache.data)
    isfinite(proj) || error("Nonfinite grand canonical projection")
    return gc_rebuild!(u, cache, labels, n), proj
end

gc_current!(::Nothing, cache, labels, mask) = gc_amplitude!(cache, mask)

# Check constant, alternating, and pseudo-random signs together. The probe
# stream never consumes sampler draws. Accumulate each dot in label order.
function gc_probe!(u, cache, labels, n, q)
    B = view(u.inverse, 1:n, 1:n, q)
    signs, Y = u.x, u.probes
    for i in 1:n
        u.probe_seed = u.probe_seed * 0x0019660d + 0x3c6ef35f
        signs[i] = isodd(u.probe_seed >> 16) ? 1 : -1
    end
    b2 = 0.0
    @inbounds for i in 1:n
        a = b = c = zero(ComplexF64)
        for j in 1:n
            z = B[i,j]
            a += z
            b += isodd(j) ? z : -z
            c += z * real(signs[j])
            b2 = max(b2, abs2(z))
        end
        Y[i,1], Y[i,2], Y[i,3] = a, b, c
    end
    s2 = residual = 0.0
    @inbounds for i in 1:n
        a = b = c = zero(ComplexF64)
        for j in 1:n
            z = gc_slater(cache, q, labels[i], labels[j])
            a -= z*Y[j,1]
            b -= z*Y[j,2]
            c -= z*Y[j,3]
            s2 = max(s2, abs2(z))
        end
        residual = max(residual, abs(a-1), abs(b-(isodd(i) ? 1 : -1)), abs(c-signs[i]))
    end
    # Extreme scales or an unreliable inverse go through the full rebuild,
    # which measures norms without squaring their magnitudes.
    denom = max(1.0, n*sqrt(s2)*sqrt(b2))
    return isfinite(denom) && residual/denom <= 256eps(Float64)*n
end

# Symmetric row/column permutations move the removed labels to the tail.
# Apply the same swaps to the inverse only after acceptance.
function gc_remove_inverse!(B, a, b, n)
    for (src, dst) in ((b,n), (a,n-1))
        src == dst && continue
        for i in 1:n
            B[i,src], B[i,dst] = B[i,dst], B[i,src]
        end
        for i in 1:n
            B[src,i], B[dst,i] = B[dst,i], B[src,i]
        end
    end
    r = B[n-1,n]
    for j in 1:n-2, i in 1:n-2
        z = B[i,n-1]*B[n,j] - B[i,n]*B[n-1,j]
        B[i,j] += _ordinary_complex_divide(z, r)
    end
end

function gc_hop_inverse!(u, cache, B, q, a, n)
    labels, x, y = u.trial, u.x, u.y
    for i in 1:n
        s = zero(ComplexF64)
        for j in 1:n
            s -= B[j,i]*gc_slater(cache, q, labels[a], labels[j])
        end
        x[i] = s
        y[i] = B[a,i]
    end
    r = x[a]
    for j in 1:n, i in 1:n
        (i == a || j == a) && continue
        B[i,j] -= _ordinary_complex_divide(x[i]*y[j] - x[j]*y[i], r)
    end
    for i in 1:n
        B[a,i] = _ordinary_complex_divide(y[i], r)
        B[i,a] = -B[a,i]
    end
    B[a,a] = 0
    # The commit uses the column contraction, which may differ from the
    # proposed row contraction by rounding in an LU inverse.
    u.pf[q] *= r
end

# The new two-by-two skew block has one independent Schur complement.
# Only the second column of the solve is needed by the proposal.
function gc_add_schur!(u, cache, B, q, n, commit)
    labels, x, y = u.trial, u.x, u.y
    a, b = labels[n+1], labels[n+2]
    d = -gc_slater(cache, q, a, b)
    for i in 1:n
        v = w = zero(ComplexF64)
        for j in 1:n
            commit && (v += B[i,j]*gc_slater(cache, q, a, labels[j]))
            w += B[i,j]*gc_slater(cache, q, b, labels[j])
        end
        x[i], y[i] = v, w
        d += gc_slater(cache, q, a, labels[i])*w
    end
    return d
end

function gc_add_inverse!(u, cache, B, q, n)
    d = gc_add_schur!(u, cache, B, q, n, true)
    x, y = u.x, u.y
    for j in 1:n, i in 1:n
        B[i,j] += _ordinary_complex_divide(y[i]*x[j] - x[i]*y[j], d)
    end
    a, b = n+1, n+2
    for i in 1:n
        B[a,i] = _ordinary_complex_divide(y[i], d)
        B[b,i] = _ordinary_complex_divide(-x[i], d)
        B[i,a] = -B[a,i]
        B[i,b] = -B[b,i]
    end
    B[a,b] = _ordinary_complex_divide(-one(ComplexF64), d)
    B[b,a] = -B[a,b]
    B[a,a] = B[b,b] = 0
end

function gc_candidate_component!(u, cache, n, next_n, move, a, b, q)
    B = view(u.inverse, :, :, q)
    if !u.regular[q] || move === :bridge
        return first(gc_component!(cache, u.trial, next_n, q))
    elseif move === :hop
        ratio = zero(ComplexF64)
        for j in 1:n
            ratio += B[a,j]*gc_slater(cache, q, u.trial[a], u.trial[j])
        end
    elseif move === :add
        ratio = -gc_add_schur!(u, cache, B, q, n, false)
    else
        parity = (a != n-1) ⊻ (b != n) ? -1 : 1
        ratio = parity * B[a,b]
    end
    return ratio * u.pf[q]
end

function gc_candidate!(u, cache, n, next_n, move, a, b)
    for q in eachindex(u.pf)
        u.candidate[q] = gc_candidate_component!(u, cache, n, next_n, move, a, b, q)
    end
    return gc_sum(cache, u.candidate)
end

function gc_commit!(u, cache, n, next_n, move, a, b)
    u.accepted += 1
    # After more than one lattice worth of accepted proposals, start a
    # fresh factorization. Bridge moves always need a full rebuild.
    periodic = u.accepted > cache.data.modpara.nsite
    debug = gc_debug_due!(cache.stats, move)
    periodic && (u.accepted = 0)
    move === :bridge && return gc_rebuild!(u, cache, u.trial, next_n)
    if periodic && !debug
        # Even when skipping a low-rank update before the periodic rebuild,
        # count component transitions for the accepted move.
        if next_n > 0
            for q in eachindex(u.pf)
                node = iszero(u.candidate[q])
                cache.stats.to_pfonly += u.regular[q] && node
                cache.stats.recover += !u.regular[q] && !node
            end
        end
        return gc_rebuild!(u, cache, u.trial, next_n)
    end
    for q in eachindex(u.pf)
        if next_n == 0
            u.pf[q], u.regular[q] = 1, true
        elseif iszero(u.candidate[q])
            u.regular[q] && (cache.stats.to_pfonly += 1)
            u.pf[q], u.regular[q] = 0, false
        elseif !u.regular[q]
            cache.stats.recover += 1
            gc_rebuild_component!(u, cache, u.trial, next_n, q)
        else
            B = view(u.inverse, :, :, q)
            if move === :hop
                gc_hop_inverse!(u, cache, B, q, a, n)
            else
                u.pf[q] = u.candidate[q]
                if move === :add
                    gc_add_inverse!(u, cache, B, q, n)
                else
                    gc_remove_inverse!(B, a, b, n)
                end
            end
            if !gc_probe!(u, cache, u.trial, next_n, q)
                cache.stats.probe_rebuild += 1
                gc_rebuild_component!(u, cache, u.trial, next_n, q)
            end
        end
    end
    debug && return gc_debug_rebuild!(u, cache, u.trial, next_n)
    return u.ip = gc_sum(cache, u.pf)
end

function gc_try_update!(u, cache, labels, mask, proposed, logold, move, a, b, ratio, draw, moves)
    n, next_n = count_ones(mask), count_ones(proposed)
    gc_projected_zero(cache, proposed, next_n) && return gc_reject_zero!(cache, mask, logold)
    ip = gc_candidate!(u, cache, n, next_n, move, a, b)
    iszero(ip) && return gc_reject_zero!(cache, mask, logold)
    cfg = gc_config!(cache, proposed)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    delta = log_proj_ratio(cfg.ele_proj_cnt, u.counts, cache.data)
    isfinite(delta) || error("Nonfinite grand canonical projection ratio")
    if log(draw) < 2*(delta + (log(abs(ip)) - log(abs(u.ip)))) + log(ratio)
        updated = gc_commit!(u, cache, n, next_n, move, a, b)
        iszero(updated) && error("Zero grand canonical amplitude after update")
        gc_move_accept!(moves)
        copyto!(labels, u.trial)
        copyto!(u.counts, cfg.ele_proj_cnt)
        proj = log_proj_val(u.counts, cache.data)
        isfinite(proj) || error("Nonfinite grand canonical projection")
        return proposed, log(abs(updated)) + proj
    end
    return mask, logold
end
