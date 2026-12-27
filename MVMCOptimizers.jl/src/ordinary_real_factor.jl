# Ordinary real upper/normal and upper/partial DSKTF2, translated from Michael Wimmer's
# PFAPACK (LAPACK-style modified BSD-3); redistribution follows the
# original LAPACK copyright notices and full license reproduced with the
# source-adjacent ordinary_real_factor.LICENSE. See dsktf2.f:208-260 and
# dskr2.f:162-178. This private port does not modify PfaPack methods.
function _ordinary_dsktf2_c_order!(
    A::AbstractMatrix{Float64}, ipiv::Vector{<:Integer}, ::Val{partial}=Val(false),
) where {partial}
    Base.require_one_based_indexing(A, ipiv)
    n = size(A, 1)
    size(A, 2) == n || throw(ArgumentError("Matrix must be square"))
    length(ipiv) >= n || throw(DimensionMismatch("pivot workspace is too short"))
    # Shape and pivot capacity are checked once. Every matrix index below is
    # bounded by n; preserve the scalar C update order without per-element
    # SubArray bounds checks in the cubic rank-2 loop.
    @inbounds for i in 1:n
        ipiv[i] = i
    end
    info = 0
    step = partial ? 2 : 1
    @inbounds for k in n:-step:2
        kp, colmax = _ordinary_pivot(A, k)
        kk = k - 1
        if colmax == 0.0
            info == 0 && (info = kk)
            kp = kk
        end
        kp == kk || _swap_skew_pivot!(A, kp, kk, k, n)
        if colmax != 0.0
            alpha = 1.0 / A[kk, k]
            # Update two adjacent columns per pass. They share every load of
            # A[i,k] and A[i,kk], halving the source traffic while keeping each
            # element's `(A + x*t1) - y*t2` order (the Rust AVX2 kernel does the
            # same two-column pairing).
            j = 1
            while j + 1 <= k - 2
                a_active = A[j, k] != 0.0 || A[j, kk] != 0.0
                b_active = A[j+1, k] != 0.0 || A[j+1, kk] != 0.0
                if a_active && b_active
                    ta1 = alpha * A[j, kk]
                    ta2 = alpha * A[j, k]
                    tb1 = alpha * A[j+1, kk]
                    tb2 = alpha * A[j+1, k]
                    @simd ivdep for i in 1:j-1
                        A[i, j] = (A[i, j] + A[i, k] * ta1) - A[i, kk] * ta2
                        A[i, j+1] = (A[i, j+1] + A[i, k] * tb1) - A[i, kk] * tb2
                    end
                    A[j, j+1] = (A[j, j+1] + A[j, k] * tb1) - A[j, kk] * tb2
                else
                    if a_active
                        ta1 = alpha * A[j, kk]
                        ta2 = alpha * A[j, k]
                        @simd ivdep for i in 1:j-1
                            A[i, j] = (A[i, j] + A[i, k] * ta1) - A[i, kk] * ta2
                        end
                    end
                    if b_active
                        tb1 = alpha * A[j+1, kk]
                        tb2 = alpha * A[j+1, k]
                        @simd ivdep for i in 1:j
                            A[i, j+1] = (A[i, j+1] + A[i, k] * tb1) - A[i, kk] * tb2
                        end
                    end
                end
                A[j, j] = 0.0
                A[j+1, j+1] = 0.0
                j += 2
            end
            if j <= k - 2
                if A[j, k] != 0.0 || A[j, kk] != 0.0
                    temp1 = alpha * A[j, kk]
                    temp2 = alpha * A[j, k]
                    @simd ivdep for i in 1:j-1
                        A[i, j] = (A[i, j] + A[i, k] * temp1) - A[i, kk] * temp2
                    end
                end
                A[j, j] = 0.0
            end
            for j in 1:k-2
                A[j, k] *= alpha
            end
        end
        ipiv[kk] = kp
    end
    return info
end
