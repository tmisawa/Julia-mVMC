# Shared upper-triangle operations from Michael Wimmer’s PFAPACK DSKTF2
# and ZSKTF2. See ordinary_real_factor.LICENSE, ordinary_complex_factor.NOTICE
# and ordinary_complex_factor.LICENSE.
# IDAMAX and IZAMAX use different scores. Keep the complex multiplication
# in ZSKTF2 for its signed-zero and nonfinite behavior.
@inline _pivot_score(x::Float64) = abs(x)
@inline _pivot_score(z::ComplexF64) = abs(real(z)) + abs(imag(z))
@inline _skew_flip(x::Float64) = -x
@inline _skew_flip(z::ComplexF64) = (-1.0 + 0.0im) * z

# Two independent maxima shorten the dependency chain. Both start at the
# first entry, as in the serial search. Resolve ties by the original row.
@inline function _ordinary_pivot(A, k)
    @inbounds begin
        p = q = 1
        a = b = _pivot_score(A[1, k])
        for i in 2:2:k-2
            x, y = _pivot_score(A[i, k]), _pivot_score(A[i+1, k])
            p, a = x > a ? (i, x) : (p, a)
            q, b = y > b ? (i+1, y) : (q, b)
        end
        if isodd(k)
            x = _pivot_score(A[k-1, k])
            p, a = x > a ? (k-1, x) : (p, a)
        end
    end
    return b > a || (b == a && q < p) ? (q, b) : (p, a)
end

@inline function _swap_skew_pivot!(A, kp, kk, k, n)
    @inbounds begin
        for j in 1:kp-1
            A[j, kk], A[j, kp] = A[j, kp], A[j, kk]
        end
        # Negate entries that cross the diagonal during the swap.
        A[kp, kk] = _skew_flip(A[kp, kk])
        for j in kp+1:kk-1
            A[j, kk], A[kp, j] = _skew_flip(A[kp, j]), _skew_flip(A[j, kk])
        end
        for j in k:n
            A[kk, j], A[kp, j] = A[kp, j], A[kk, j]
        end
    end
    return nothing
end
