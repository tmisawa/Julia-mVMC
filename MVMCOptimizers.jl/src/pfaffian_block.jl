# Optional delayed updates for ordinary samplers. The stored inverse B is
# column-major inv(-S). For each projection the effective inverse is
# B + left * transpose(right). Only acceptance appends to the two panels.
# Neither the block nor its workspace is shared across chains.
mutable struct PfaffianBlock{T}
    width::Int
    sites::Int
    range::UnitRange{Int}
    slater::Vector{T}
    inv::Vector{T}
    pf::Vector{T}
    current::Vector{Int}
    trial::Vector{Int}
    changed::Vector{Int}
    pending::Vector{Int}
    left::Array{T,3}
    right::Array{T,3}
    columns::Matrix{T}
    update::Matrix{T}
    small::Matrix{T}
    tmp::Vector{T}
    factor::Matrix{T}
    work::Matrix{T}
    pivots::Vector{Int}
    rebuild::Bool
end

function pfaffian_block_width(::Type{T}, path, general) where {T}
    raw = get(ENV, "VMC_BLOCK_UPDATE_SIZE", nothing)
    raw === nothing && return 0
    # vmcmake_fsz_real.c uses the path default even in a blocked build.
    width = T === Float64 && general ? 0 : Int(ccall(:atoi, Cint, (Cstring,), raw))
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
    return PfaffianBlock(width, p.nsite, first:stop-1, S, B, pf, labels, similar(labels),
        sizehint!(Int[], 2), sizehint!(Int[], capacity), zeros(T, n, 2capacity, stop-first),
        zeros(T, n, 2capacity, stop-first), zeros(T, n, 2), zeros(T, n, 4), zeros(T, 4, 4),
        zeros(T, max(n, 2capacity)), zeros(T, n, n), zeros(T, n, n), zeros(Int, n), false)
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
    A = b.factor
    for j in 1:n, i in 1:n
        A[i,j] = -block_entry(b, q, labels[j], labels[i])
    end
    factor! = T === Float64 ? _ordinary_dsktf2_c_order! : _ordinary_zsktf2_c_order!
    info = factor!(A, b.pivots)
    pf = _full_skew_usable(info, A) ? utu2pfa(n, A, n, b.pivots) : zero(T)
    if commit
        B = block_inverse(b, q)
        if !isfinite(pf) || iszero(pf)
            fill!(B, 0)
            return pf
        end
        invert! = T === Float64 ? _ordinary_utu2inv_real_c_order! : _ordinary_utu2inv_complex_c_order!
        invert!(n, A, n, b.pivots, b.tmp, b.work, n)
        B .= .-A
    end
    return pf
end

# Compute B_eff * v using the pending panel. A selected column costs O(nk).
# All transposes are unconjugated for complex orbitals.
function block_product!(x, b, B, L, R, v)
    mul!(x, B, v)
    isempty(b.pending) && return
    t = view(b.tmp, 1:size(R, 2))
    mul!(t, transpose(R), v)
    mul!(x, L, t, 1, 1)
    return nothing
end

function block_column!(x, B, L, R, a)
    copyto!(x, view(B, :, a))
    isempty(L) || mul!(x, L, view(R, a, :), 1, 1)
    x[a] = 0
    return nothing
end

# For a replacement V at positions E, W = [B_eff V - E, B_eff E].
# The correction is W inv(M) Wᵀ, with the same M as skew_column_ratio!.
# Use the explicit 2x2 / 4x4 skew inverse so exchanges and simultaneous
# spin flips do not have to pass through a regular single-hop state.
function block_ratio!(b::PfaffianBlock{T}, q, commit) where {T}
    n, k = length(b.current), length(b.changed)
    offset = 2length(b.pending)
    local_q = q - first(b.range) + 1
    B = block_inverse(b, q)
    L = view(b.left, :, 1:offset, local_q)
    R = view(b.right, :, 1:offset, local_q)
    V, W, D = b.columns, b.update, b.small
    for j in 1:k
        a = b.changed[j]
        for i in 1:n
            V[i,j] = block_entry(b, q, b.trial[a], b.trial[i])
        end
        block_column!(view(W, :, k+j), B, L, R, a)
    end
    a = b.changed[1]
    g = zero(T)
    scale = 0.0
    for i in 1:n
        term = W[i,k+1] * V[i,1]
        g += term
        scale += abs(term)
    end
    ratio = -g
    if k == 2
        c = b.changed[2]
        block_product!(view(W, :, 2), b, B, L, R, view(V, :, 2))
        f, h = V[a,2], zero(T)
        for i in 1:n
            f += V[i,1] * W[i,2]
            h += V[i,1] * W[i,4]
        end
        u, v, z = -W[a,2], -W[c,2], W[a,4]
        # Upper triangle of M in row order is (f,g,h,u,v,z).
        ratio = g*v - h*u - f*z
        scale = scale*abs(v) + abs(h*u) + abs(f*z)
        if commit
            D[1,2], D[1,3], D[1,4] = z, -v, u
            D[2,3], D[2,4], D[3,4] = h, -g, f
        end
    elseif commit
        D[1,2] = one(T)
    end
    # A tiny ratio amplifies the next inverse and any roundoff retained
    # in the panel. Reserve half the significand for two such contractions.
    isfinite(ratio) && abs(ratio) > sqrt(sqrt(eps(Float64)))*max(scale, 1.0) ||
        return zero(T)
    if commit
        block_product!(view(W, :, 1), b, B, L, R, view(V, :, 1))
        for j in 1:k
            W[b.changed[j],j] -= 1
        end
        for j in 1:2k, i in 1:j-1
            D[i,j] /= ratio
            D[j,i] = -D[i,j]
        end
        dest = offset+1:offset+2k
        cols = view(W, :, 1:2k)
        copyto!(view(b.right, :, dest, local_q), cols)
        mul!(view(b.left, :, dest, local_q), cols, view(D, 1:2k, 1:2k))
    end
    return ratio
end

function block_flush!(b)
    k = length(b.pending)
    k == 0 && return
    n = length(b.current)
    for (plane, q) in enumerate(b.range)
        B = block_inverse(b, q)
        L = view(b.left, :, 1:2k, plane)
        R = view(b.right, :, 1:2k, plane)
        mul!(B, L, transpose(R), 1, 1)
        for j in 1:n
            B[j,j] = 0
            for i in 1:j-1
                B[i,j] = (B[i,j] - B[j,i])/2
                B[j,i] = -B[i,j]
            end
        end
        # Reuse the retired panel to check B * V on every changed column.
        V, X = view(L, :, 1:k), view(R, :, 1:k)
        for j in 1:k, i in 1:n
            V[i,j] = block_entry(b, q, b.current[b.pending[j]], b.current[i])
        end
        mul!(X, B, V)
        for j in 1:k
            X[b.pending[j],j] -= 1
        end
        if !(maximum(abs, X) <= min(64eps(Float64)*n, 1e-10))
            b.pf[q] = block_factor!(b, q, b.current, true)
        end
    end
    empty!(b.pending)
    return nothing
end

function block_propose!(b, target, idx, spin)
    block_labels!(b.trial, b.sites, idx, spin)
    empty!(b.changed)
    for i in eachindex(b.trial)
        b.trial[i] == b.current[i] || push!(b.changed, i)
    end
    k = length(b.changed)
    1 <= k <= 2 || throw(ArgumentError("expected one or two changed electron labels"))
    if length(b.pending) + k > b.width || any(in(b.pending), b.changed)
        block_flush!(b)
    end
    b.rebuild = false
    for q in b.range
        value = iszero(b.pf[q]) ? b.pf[q] : b.pf[q] * block_ratio!(b, q, false)
        if !isfinite(value) || iszero(value)
            b.rebuild = true
            break
        end
        target[q] = value
    end
    if b.rebuild
        for q in b.range
            target[q] = block_factor!(b, q, b.trial, false)
        end
    end
    return nothing
end

function block_accept!(b, target)
    for q in b.range
        if b.rebuild
            b.pf[q] = block_factor!(b, q, b.trial, true)
        else
            block_ratio!(b, q, true)
            b.pf[q] = target[q]
        end
    end
    copyto!(b.current, b.trial)
    if b.rebuild
        empty!(b.pending)
    else
        append!(b.pending, b.changed)
        length(b.pending) >= b.width && block_flush!(b)
    end
    return nothing
end
