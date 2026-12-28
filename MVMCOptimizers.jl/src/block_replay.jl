# Upper, full factorization adapted from Michael Wimmer's PFAPACK DSKTRF,
# ZSKTRF, DLASKTRF and ZLASKTRF (mVMC 1.5.0). See ordinary_real_factor.LICENSE
# and ordinary_complex_factor.LICENSE for the LAPACK-style BSD terms.

const _C_BLOCK_REPLAY_WIDTH = Base.ScopedValues.ScopedValue(0)

"""
    MVMCOptimizers.with_c_block_replay(f, width)

Run `f()` with the arithmetic of the mVMC 1.5.0 blocked CPU sampler for
reference comparisons. The width is scoped to the call and tasks it creates.
For example, `MVMCOptimizers.with_c_block_replay(4) do ... end` selects
the same width as `VMC_BLOCK_UPDATE_SIZE=4` in a blocked C build.

This reproduces accumulated roundoff, including potentially inaccurate
Metropolis decisions near a singular projection. Use the regular sampler
with `VMC_BLOCK_UPDATE_SIZE` for a guarded calculation. Exact agreement
also depends on the BLAS, math library and reduction order.
"""
function with_c_block_replay(f, width::Integer)
    1 <= width <= 100 || throw(ArgumentError("block width must be between 1 and 100"))
    return Base.ScopedValues.with(f, _C_BLOCK_REPLAY_WIDTH => Int(width))
end

# Ranks with no local projections have no PfaffianBlock, but must still
# make the same Metropolis decision after the collective reduction.
@inline _sampler_exp(x) = _C_BLOCK_REPLAY_WIDTH[] > 0 ? reference_exp(x) : exp(x)

@inline function _real_hop_weight(x, candidate, old)
    _C_BLOCK_REPLAY_WIDTH[] > 0 && return reference_exp(2.0 * (x + (candidate - old)))
    return exp(2.0 * (x + candidate - old))
end

# PFAPACK uses ILAENV(SYTRF) = 64 on the reference OpenBLAS build. Switch
# from scalar SKTF2 only when at least two complete panels remain.
const _C_SKEW_PANEL = 64

@inline function _full_skew_factor!(A, pivots, work)
    if size(A, 1) >= 2 * _C_SKEW_PANEL && _C_BLOCK_REPLAY_WIDTH[] > 0
        return _replay_sktrf!(A, pivots, work)
    end
    return _scalar_skew_factor!(A, pivots)
end

_scalar_skew_factor!(A::AbstractMatrix{Float64}, p) = _ordinary_dsktf2_c_order!(A, p)
_scalar_skew_factor!(A::AbstractMatrix{ComplexF64}, p) = _ordinary_zsktf2_c_order!(A, p)

# Apply accumulated transformations to column k. The two matrix-vector
# products are ordered and use an ordinary transpose even for complex data.
function _replay_panel_column!(A::AbstractMatrix{T}, W, k, top, tail, y) where {T}
    cols = k+2:top
    y[k] = zero(T)
    if !isempty(cols)
        work = k+2-tail:_C_SKEW_PANEL
        BLAS.gemv!('N', one(T), view(A, 1:k, cols), view(W, k, work), one(T), y)
        BLAS.gemv!('N', -one(T), view(W, 1:k, work), view(A, k, cols), one(T), y)
        y[k] = zero(T)
    end
end

function _replay_sktrf!(A::AbstractMatrix{T}, pivots, W) where {T}
    Base.require_one_based_indexing(A, pivots, W)
    n = size(A, 1)
    n == size(A, 2) && length(pivots) >= n ||
        throw(DimensionMismatch("expected a square matrix and space for its pivots"))
    size(W, 1) >= n && size(W, 2) >= _C_SKEW_PANEL ||
        throw(DimensionMismatch("skew panel workspace too small"))
    n < 2 * _C_SKEW_PANEL && return _scalar_skew_factor!(A, pivots)
    pivots[n] = n
    info = 0
    top = n
    while top >= 2 * _C_SKEW_PANEL
        tail = top - _C_SKEW_PANEL
        for k in top:-1:tail+1
            kk = k-1
            if k < top
                y = view(A, 1:k, k)
                _replay_panel_column!(A, W, k, top, tail, y)
                copyto!(view(W, 1:k, k-tail+1), y)
            end
            p, score = _ordinary_pivot(A, k)
            if iszero(score)
                info == 0 && (info = kk)
                p = kk
            end
            if p != kk
                _swap_skew_pivot!(A, p, kk, k, n)
                for j in k-tail+1:_C_SKEW_PANEL
                    W[p,j], W[kk,j] = W[kk,j], W[p,j]
                end
            end
            if !iszero(score)
                alpha = T === Float64 ? inv(A[kk,k]) : _ordinary_complex_divide(one(T), A[kk,k])
                for i in 1:k-2
                    A[i,k] = alpha * A[i,k]
                end
            end
            pivots[kk] = p
        end
        # Exclude the tridiagonal link across the panel boundary from
        # the rank-2k update, then restore it for the Pfaffian and solve.
        link = A[tail,tail+1]
        A[tail,tail+1] = zero(T)
        y = view(W, 1:tail, 1)
        copyto!(y, view(A, 1:tail, tail))
        _replay_panel_column!(A, W, tail, top, tail, y)
        B = view(A, 1:tail, 1:tail)
        X = view(A, 1:tail, tail+1:top)
        Y = view(W, 1:tail, 1:_C_SKEW_PANEL)
        block_gemmt!(B, X, Y, one(T))
        block_gemmt!(B, Y, X, -one(T))
        A[tail,tail+1] = link
        top = tail
    end
    # SKTF2 resets the pivot at the boundary. Retain the previous
    # panel's pivot and propagate the remaining swaps to its right.
    p = pivots[top]
    last_info = _scalar_skew_factor!(view(A, 1:top, 1:top), pivots)
    pivots[top] = p
    for k in top-1:-1:1
        p = pivots[k]
        if p != k
            for j in top+1:n
                A[k,j], A[p,j] = A[p,j], A[k,j]
            end
        end
    end
    return iszero(info) ? last_info : info
end
