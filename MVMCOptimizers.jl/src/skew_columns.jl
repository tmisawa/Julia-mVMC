# Sign of the permutation from the trial electron labels to Fock order.
function fock_order_sign!(p, n)
    parity = 1
    for i in 1:n
        while p[i] != i
            j = p[i]
            p[i], p[j] = p[j], j
            parity = -parity
        end
    end
    return parity
end

# A = -S, B = inv(A), E selects the k changed columns, V = A_new E.
# The skew matrix determinant lemma reduces the ratio of Pfaffians to
# (-1)^(k(k+1)/2) Pf(M) where
#     M = [ VᵀBV + EᵀV    -(EᵀBV)ᵀ ]
#         [ EᵀBV             EᵀBE  ] .
# Use ordinary transposes, including for complex-valued orbitals.
# X holds BV on return. Supply F = M when the unfactored small matrix
# will not be needed for an inverse update.
function skew_column_ratio!(B, V, X, M, F, pivots, affected)
    k = length(affected)
    mul!(X, B, V)
    mul!(view(M, 1:k, 1:k), transpose(V), X)
    for j in 1:k
        r = affected[j]
        M[j,j] = M[k+j,k+j] = 0
        for i in 1:j-1
            a = affected[i]
            M[i,j] += V[a,j]
            M[j,i] = -M[i,j]
            M[k+i,k+j] = B[a,r]
            M[k+j,k+i] = -B[a,r]
        end
        for i in 1:k
            M[k+i,j] = X[affected[i],j]
            M[j,k+i] = -M[k+i,j]
        end
    end
    F === M || copyto!(F, M)
    scale = maximum(abs, M)
    isfinite(scale) || return zero(ComplexF64)
    _ordinary_zsktf2_c_order!(F, pivots, Val(true)) == 0 || return zero(ComplexF64)
    pivot = minimum(i -> abs(F[i,i+1]), 1:2:2k-1)
    pivot > 64eps(Float64)*k*scale || return zero(ComplexF64)
    ratio = utu2pfa(2k, F, 2k, pivots)
    return isodd(k*(k+1)÷2) ? -ratio : ratio
end
