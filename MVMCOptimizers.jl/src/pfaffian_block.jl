# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Delayed Pfaffian update based on mVMC 1.5.0 src/pfupdates/updated_tdi.tcc
# (C) Dept. Phys., Univ. Tokyo. See ordinary_real_inverse.LICENSE for MPL 2.0.

# A block is local to a sampler and its slice of projections. With B the
# inverse at the start of the block, U contains changes of orbital columns
# and E selects the corresponding electrons. Keep Q = B*U, P = B*E, H = UᵀP.
# A proposal uses one Pfaffian relative to the original block, including
# all pending moves. Multiplying successive single-hop ratios instead can
# change sample weights enough to alter an SR-CG stopping decision.
mutable struct PfaffianBlock{T}
    width::Int
    replay::Bool
    sites::Int
    range::UnitRange{Int}
    slater::Vector{T}
    inv::Vector{T}
    pf::Vector{T}
    base_pf::Vector{T}
    base::Vector{Int}
    current::Vector{Int}
    trial::Vector{Int}
    changed::Vector{Int}
    pending::Vector{Int}
    U::Array{T,3}
    Q::Array{T,3}
    P::Array{T,3}
    H::Array{T,3}
    computed::Int
    columns::Matrix{T}
    product::Matrix{T}
    tmp::Vector{T}
    factor::Matrix{T}
    work::Matrix{T}
    pivots::Vector{Int}
    staged::Bool
    ratio_dirty::Bool
    rebuild::Bool
    refresh::BitVector
end

function pfaffian_block_width(::Type{T}, path, general) where {T}
    width = _C_BLOCK_REPLAY_WIDTH[]
    if width == 0
        raw = get(ENV, "VMC_BLOCK_UPDATE_SIZE", nothing)
        raw === nothing && return 0
        width = Int(ccall(:atoi, Cint, (Cstring,), raw))
    end
    # vmcmake_fsz_real.c uses the path default even in a blocked build.
    T === Float64 && general && (width = 0)
    1 <= width <= 100 && return width
    path == 0 || return 20
    return T === Float64 && !general ? 2 : 4
end

function block_labels!(labels, sites, idx, spin)
    for i in eachindex(labels)
        s = spin === nothing ? Int(i > length(labels) ÷ 2) : spin[i]
        labels[i] = idx[i] + s*sites
    end
    return labels
end

function sampler_block(::Type{T}, data, state, first, stop, idx, spin) where {T}
    p = data.modpara
    width = pfaffian_block_width(T, p.nex_update_path, spin !== nothing)
    (width == 0 || first == stop) && return nothing
    n = 2p.nelec
    # A pair is one indivisible proposal, even for a requested width of one.
    capacity = min(n, max(2, width))
    m = state.slater_matrix
    S, B, pf = T === Float64 ? (m.slater_elm_real, m.inv_m_real, m.pf_m_real) :
                               (m.slater_elm, m.inv_m, m.pf_m)
    labels = block_labels!(zeros(Int, n), p.nsite, idx, spin)
    planes, order = stop-first, max(n, 2capacity)
    U = zeros(T, n, capacity, planes)
    return PfaffianBlock(width, _C_BLOCK_REPLAY_WIDTH[] > 0,
        p.nsite, first:stop-1, S, B, pf, zeros(T, planes),
        copy(labels), labels, similar(labels), sizehint!(Int[], 2),
        sizehint!(Int[], capacity), U, similar(U), similar(U),
        zeros(T, capacity, capacity, planes), 0, zeros(T, n, 2capacity),
        zeros(T, n, 2capacity), zeros(T, order), zeros(T, order, order),
        zeros(T, order, order), zeros(Int, order), false, false, false, falses(planes))
end

@inline function block_inverse(b, q)
    n = length(b.current)
    return reshape(view(b.inv, (q-1)*n*n+1:q*n*n), n, n)
end

@inline function block_entry(b, q, i, j)
    m = 2b.sites
    return b.slater[((q-1)*m+i)*m+j+1]
end

# Rebuild singular components without using an intermediate one-particle
# configuration. A zero component may coexist with a finite projected sum.
function block_factor!(b::PfaffianBlock{T}, q, labels, commit) where {T}
    n = length(labels)
    A = view(b.factor, 1:n, 1:n)
    for j in 1:n, i in 1:n
        A[i,j] = -block_entry(b, q, labels[j], labels[i])
    end
    info = _full_skew_factor!(A, b.pivots, b.work)
    pf = _full_skew_usable(info, A) ? utu2pfa(n, A, n, b.pivots) : zero(T)
    if commit
        B = block_inverse(b, q)
        if !isfinite(pf) || iszero(pf)
            fill!(B, 0)
            return pf
        end
        invert! = T === Float64 ? _ordinary_utu2inv_real_c_order! : _ordinary_utu2inv_complex_c_order!
        invert!(n, A, n, b.pivots, b.tmp, view(b.work, 1:n, 1:n), n)
        B .= .-A
    end
    return pf
end

# Every transpose in the skew update is unconjugated.
block_dot(x::AbstractVector{Float64}, y) = BLAS.dot(x, y)
block_dot(x::AbstractVector{ComplexF64}, y) = BLAS.dotu(x, y)

# A later hop changes an entry in each earlier column. Update the cached
# contractions in the same order when pushing a trial and when undoing it.
function block_replace!(b, plane, j, l, value, undo)
    a = b.pending[j]
    delta = value - b.U[a,l,plane]
    b.U[a,l,plane] = value
    if l <= b.computed
        x = view(b.P, :, j, plane)
        y = view(b.Q, :, l, plane)
        if undo
            for i in 1:a-1
                y[i] += x[i] * delta
            end
            for i in a+1:length(y)
                y[i] += x[i] * delta
            end
        else
            BLAS.axpy!(delta, x, y)
        end
    end
    for o in 1:j-1
        b.H[l,o,plane] += delta * b.P[a,o,plane]
    end
end

function block_push!(b, plane, q, j)
    B = block_inverse(b, q)
    a = b.pending[j]
    x, y = b.base[a], b.trial[a]
    U, P, H = view(b.U, :, :, plane), view(b.P, :, :, plane), view(b.H, :, :, plane)
    for i in eachindex(b.base)
        U[i,j] = block_entry(b, q, y, b.base[i]) - block_entry(b, q, x, b.base[i])
        P[i,j] = i < a ? B[i,a] : i == a ? zero(eltype(B)) : -B[a,i]
    end
    for l in 1:j-1
        r = b.pending[l]
        U[r,j] = block_entry(b, q, y, b.trial[r]) - block_entry(b, q, x, b.base[r])
        value = block_entry(b, q, b.trial[r], y) - block_entry(b, q, b.base[r], x)
        block_replace!(b, plane, j, l, value, false)
    end
    for l in 1:j-1
        H[l,j] = block_dot(view(U, :, l), view(P, :, j))
        H[j,l] = block_dot(view(U, :, j), view(P, :, l))
    end
    H[j,j] = block_dot(view(U, :, j), view(P, :, j))
end

# The samplers only notify us of acceptance. Undo an unaccepted trial
# before the next proposal or flush, including both halves of a pair.
# After a pop, the next merge must recompute the accepted block's ratio.
function block_reject!(b)
    b.staged || return
    k = length(b.pending) - length(b.changed)
    for j in length(b.pending):-1:k+1
        x = b.base[b.pending[j]]
        for (plane,q) in enumerate(b.range), l in 1:j-1
            r = b.pending[l]
            value = block_entry(b, q, b.trial[r], x) - block_entry(b, q, b.base[r], x)
            block_replace!(b, plane, j, l, value, true)
        end
    end
    resize!(b.pending, k)
    b.computed = min(k, b.computed)
    b.staged = false
    b.ratio_dirty = k > 0
end

# The upper triangle alone is authoritative. Two triangular products
# implement (triu(B) - transpose(triu(B))) * U without reading the lower half.
function block_product!(b, plane, B, upto)
    z = view(b.tmp, 1:size(B, 1))
    for j in b.computed+1:upto
        y = view(b.Q, :, j, plane)
        copyto!(y, view(b.U, :, j, plane))
        copyto!(z, y)
        BLAS.trmv!('U', 'N', 'N', B, y)
        BLAS.trmv!('U', 'T', 'N', B, z)
        y .-= z
    end
end

# Factor the small skew matrix [W + UᵀQ  H - I; I - Hᵀ  EᵀP].
# Only the first k-1 columns of Q are needed for the upper triangle.
function block_small!(b::PfaffianBlock{T}, plane, ::Val{partial}) where {T,partial}
    k = length(b.pending)
    C = view(b.factor, 1:2k, 1:2k)
    for j in 1:k
        a = b.pending[j]
        for i in 1:j-1
            w = -b.U[b.pending[i],j,plane]
            C[i,j] = w - block_dot(view(b.U, :, j, plane), view(b.Q, :, i, plane))
            C[k+i,k+j] = -b.P[a,i,plane]
        end
        for i in 1:k
            C[i,k+j] = b.H[i,j,plane]
        end
        C[j,k+j] -= one(T)
    end
    k == 1 && return -C[1,2]
    factor! = T === Float64 ? _ordinary_dsktf2_c_order! : _ordinary_zsktf2_c_order!
    info = partial ? factor!(C, b.pivots, Val(true)) : _full_skew_factor!(C, b.pivots, b.work)
    _full_skew_usable(info, C) || return zero(T)
    ratio = utu2pfa(2k, C, 2k, b.pivots)
    return isodd(k*(k+1) ÷ 2) ? -ratio : ratio
end

function block_gemmt!(B::AbstractMatrix{Float64}, X, Y, alpha)
    BLAS.gemm!('N', 'T', alpha, X, Y, 1.0, B)
end

# The C block kernel reduces the four real dot products independently
# before applying the complex scale. Use the same contraction order.
function block_gemmt!(B::AbstractMatrix{ComplexF64}, X, Y, alpha)
    Base.require_one_based_indexing(B, X, Y)
    size(B) == (size(X, 1), size(Y, 1)) && size(X) == size(Y) ||
        throw(DimensionMismatch("expected a square inverse and two matching panels"))
    for j in axes(B, 2), i in 1:j
        rr = ri = ir = ii = 0.0
        @inbounds for l in axes(X, 2)
            a, b = reim(X[i,l])
            c, d = reim(Y[j,l])
            rr = fma(a, c, rr)
            ri = fma(a, d, ri)
            ir = fma(b, c, ir)
            ii = fma(b, d, ii)
        end
        B[i,j] += alpha * complex(rr-ii, ri+ir)
    end
end

function block_mirror_upper!(B)
    for j in axes(B, 2), i in 1:j-1
        B[j,i] = -B[i,j]
    end
end

function block_merge!(b::PfaffianBlock{T}, plane, q) where {T}
    k, n = length(b.pending), length(b.base)
    B = block_inverse(b, q)
    block_product!(b, plane, B, k)
    ratio = block_small!(b, plane, Val(false))
    isfinite(ratio) && !iszero(ratio) || return false
    b.ratio_dirty && (b.pf[q] = b.base_pf[plane] * ratio)
    Q, P = view(b.Q, :, 1:k, plane), view(b.P, :, 1:k, plane)
    if k == 1
        alpha = T === Float64 ? inv(ratio) : _ordinary_complex_divide(one(T), ratio)
        block_gemmt!(B, Q, P, alpha)
        block_gemmt!(B, P, Q, -alpha)
    else
        C = view(b.factor, 1:2k, 1:2k)
        work = view(b.work, 1:2k, 1:2k)
        invert! = T === Float64 ? _ordinary_utu2inv_real_c_order! : _ordinary_utu2inv_complex_c_order!
        invert!(2k, C, 2k, b.pivots, b.tmp, work, 2k)
        A = view(b.columns, :, 1:2k)
        AC = view(b.product, :, 1:2k)
        copyto!(view(A, :, 1:k), Q)
        copyto!(view(A, :, k+1:2k), P)
        BLAS.gemm!('N', 'N', one(T), A, C, zero(T), AC)
        block_gemmt!(B, AC, A, one(T))
    end
    block_mirror_upper!(B)
    # Reuse the retired columns for a residual check on each changed label.
    for j in 1:k, i in 1:n
        Q[i,j] = block_entry(b, q, b.current[b.pending[j]], b.current[i])
    end
    mul!(P, B, Q)
    for j in 1:k
        P[b.pending[j],j] -= 1
    end
    # Refresh accumulated roundoff at the sampler boundary. Refactoring
    # in the middle of an interval changes the next Pfaffian ratio.
    residual = maximum(abs, P)
    b.refresh[plane] |= residual > 64eps(Float64) * n
    b.replay && return isfinite(residual)
    tolerance = 1e-10
    residual <= tolerance && return true
    residual <= sqrt(eps(Float64)) || return false
    # B*Q can cancel large terms. In this narrow range check the
    # normwise residual of the changed columns before rebuilding.
    scale = opnorm(B, Inf) * opnorm(Q, Inf)
    return isfinite(scale) && opnorm(P, Inf) <= tolerance * scale
end

function block_merge_pending!(b)
    block_reject!(b)
    isempty(b.pending) && return
    for (plane, q) in enumerate(b.range)
        if !block_merge!(b, plane, q)
            b.pf[q] = block_factor!(b, q, b.current, true)
            b.refresh[plane] = false
        end
    end
    empty!(b.pending)
    b.computed = 0
    b.ratio_dirty = false
    return nothing
end

function block_flush!(b)
    block_merge_pending!(b)
    # Keep the GEMM diagonal between internal merges. Both triangular
    # products include it before subtraction, so clearing it earlier
    # changes roundoff. Publish an exactly skew inverse to the sampler.
    for (plane, q) in enumerate(b.range)
        if b.refresh[plane]
            b.pf[q] = block_factor!(b, q, b.current, true)
            b.refresh[plane] = false
        end
        B = block_inverse(b, q)
        block_mirror_upper!(B)
        for j in axes(B, 2)
            B[j,j] = 0
        end
    end
    return nothing
end

function block_propose!(b, target, idx, spin, first_change=0)
    block_reject!(b)
    block_labels!(b.trial, b.sites, idx, spin)
    empty!(b.changed)
    for i in eachindex(b.trial)
        b.trial[i] == b.current[i] || push!(b.changed, i)
    end
    count = length(b.changed)
    1 <= count <= 2 || throw(ArgumentError("expected one or two changed electron labels"))
    # A simultaneous move must retain the proposal order for pivoting.
    count == 2 && first_change == b.changed[2] && reverse!(b.changed)
    if length(b.pending) + count > b.width || any(in(b.pending), b.changed)
        block_merge_pending!(b)
    end
    if isempty(b.pending)
        copyto!(b.base, b.current)
        copyto!(b.base_pf, view(b.pf, b.range))
    end
    b.rebuild = false
    start = length(b.pending) + 1
    append!(b.pending, b.changed)
    k = length(b.pending)
    for (plane, q) in enumerate(b.range)
        for j in start:k
            block_push!(b, plane, q, j)
        end
        block_product!(b, plane, block_inverse(b, q), k-1)
        ratio = block_small!(b, plane, Val(true))
        value = b.base_pf[plane] * ratio
        if !isfinite(value) || iszero(value) || (!b.replay && abs(ratio) <= sqrt(eps(Float64)))
            b.rebuild = true
        end
        target[q] = value
    end
    b.staged = true
    b.computed = k-1
    if b.rebuild
        for q in b.range
            target[q] = block_factor!(b, q, b.trial, false)
        end
    end
    return nothing
end

function block_accept!(b, target)
    b.staged = b.ratio_dirty = false
    for q in b.range
        b.pf[q] = b.rebuild ? block_factor!(b, q, b.trial, true) : target[q]
    end
    copyto!(b.current, b.trial)
    if b.rebuild
        fill!(b.refresh, false)
        empty!(b.pending)
        b.computed = 0
    elseif length(b.pending) >= b.width
        block_merge_pending!(b)
    end
    return nothing
end
