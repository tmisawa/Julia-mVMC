# Private upper/normal and upper/partial ZSKTF2 from Michael Wimmer's PFAPACK.
# See ordinary_complex_factor.NOTICE and the source-adjacent LAPACK license.
# No dependency method replacement, @fastmath, @turbo, or fused updates.
function _ordinary_zsktf2_c_order!(
    A::AbstractMatrix{ComplexF64}, ipiv::Vector{<:Integer}, ::Val{partial}=Val(false),
) where {partial}
    n = size(A, 1)
    size(A, 2) == n || throw(ArgumentError("Matrix must be square"))
    length(ipiv) >= n || throw(DimensionMismatch("pivot workspace is too short"))
    for i in 1:n
        ipiv[i] = i
    end
    info = 0
    # A Pfaffian alone needs only the even elimination steps (method P).
    step = partial ? 2 : 1
    @inbounds for k in n:-step:2
        kp, _ = _ordinary_pivot(A, k)
        zero_pivot = iszero(A[kp,k])
        kk = k - 1
        if zero_pivot
            info == 0 && (info = kk)
            kp = kk
        end
        kp == kk || _swap_skew_pivot!(A, kp, kk, k, n)
        if !zero_pivot
            # The received ZSKR2 alpha is GNU/LLVM C division, not inv(pivot).
            alpha = _ordinary_complex_divide(1.0+0.0im, A[kk,k])
            for j in 1:k-2
                if A[j,k] != 0.0+0.0im || A[j,kk] != 0.0+0.0im
                    temp1 = alpha * A[j,kk]
                    temp2 = alpha * A[j,k]
                    for i in 1:j-1
                        A[i,j] = (A[i,j] + A[i,k]*temp1) - A[i,kk]*temp2
                    end
                end
                A[j,j] = 0.0+0.0im
            end
            # Preserve ZSCAL alpha-before-vector complex multiplication.
            for i in 1:k-2
                A[i,k] = alpha * A[i,k]
            end
        end
        ipiv[kk] = kp
    end
    return info
end
