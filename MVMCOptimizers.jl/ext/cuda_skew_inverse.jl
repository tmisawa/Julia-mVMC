# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Device adaptation of ../src/ordinary_real_inverse.jl for one walker.
# See ../src/ordinary_real_inverse.NOTICE and .LICENSE for provenance.

# Consume the upper factors and swaps left by pfaffian_kernel! for a
# nonsingular sector. In pivot order A = U*T*Uᵀ, where T is skew tridiagonal.
# The two matrix buffers already belong to the caller.
@inline function inverse_from_factors!(a, m, pivots, n, b)
    @inbounds begin
        # Invert the leading unit upper triangle of U column by column.
        # Its off-diagonal entries are stored one column to the right in a.
        for j in 2:n-1, i in 1:j-1
            x = a[i,j+1,b]
            for k in i+1:j-1
                x = fma(m[i,k,b], a[k,j+1,b], x)
            end
            m[i,j,b] = -x
        end
        # The last row of inv(U) is a unit vector. Store T's subdiagonal
        # there while using a as scratch for the tridiagonal solves.
        for j in 1:n-1
            m[j,n,b] = 0.0
            m[n,j,b] = -a[j,j+1,b]
            for i in j+1:n-1
                m[i,j,b] = 0.0
            end
            m[j,j,b] = 1.0
        end
        for j in 1:n
            # Solve T*x = inv(U)[:,j] for even and odd indices separately.
            v = CUDA.div_rn(m[1,j,b], -m[n,1,b])
            a[2,j,b] = v
            for i in 2:2:n-2
                rhs = CUDA.add_rn(m[i+1,j,b], -CUDA.mul_rn(v, m[n,i,b]))
                v = CUDA.div_rn(rhs, -m[n,i+1,b])
                a[i+2,j,b] = v
            end
            v = CUDA.div_rn(j == n ? 1.0 : 0.0, m[n,n-1,b])
            a[n-1,j,b] = v
            for i in n-3:-2:1
                rhs = CUDA.add_rn(m[i+1,j,b], CUDA.mul_rn(v, m[n,i+1,b]))
                v = CUDA.div_rn(rhs, m[n,i,b])
                a[i,j,b] = v
            end
            # Compute just the strict upper triangle of inv(U)ᵀ*x.
            for i in j-1:-1:1
                v = 0.0
                for k in 1:i-1
                    v = fma(m[k,i,b], a[k,j,b], v)
                end
                a[i,j,b] = CUDA.add_rn(v, a[i,j,b])
            end
        end
        # Keep exact skew symmetry even near a node. The two-electron
        # update multiplies inverse entries that can be large there.
        for j in 1:n
            m[j,j,b] = 0.0
            for i in 1:j-1
                v = a[i,j,b]
                isfinite(v) || return false
                m[i,j,b] = v
                m[j,i,b] = -v
            end
        end
        # Undo the simultaneous row and column swaps in reverse order.
        for j in 1:n
            p = Int(pivots[j,b])
            if p != j
                for i in 1:n
                    m[i,j,b], m[i,p,b] = m[i,p,b], m[i,j,b]
                end
                for i in 1:n
                    m[j,i,b], m[p,i,b] = m[p,i,b], m[j,i,b]
                end
            end
        end
    end
    return true
end
