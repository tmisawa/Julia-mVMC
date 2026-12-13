using Test, MVMCOptimizers

@testset "First maximum in upper skew pivot search" begin
    for T in (Float64, ComplexF64), k in 2:17
        A = zeros(T, k, k)
        score = T == Float64 ? abs : z -> abs(real(z)) + abs(imag(z))
        for i in 1:k-1, j in i:k-1
            fill!(A, 0)
            A[i, k] = T == Float64 ? -5.0 : 2.0 - 3.0im
            A[j, k] = 5.0
            @test MVMCOptimizers._ordinary_pivot(A, k) == (i, 5.0)
        end
        for i in 1:k-1
            A[i, k] = i
        end
        for i in (1, k-1)
            A[i, k] = NaN
            # Reproduce the original strict comparison, including a leading NaN.
            row = 1
            for j in 2:k-1
                score(A[j, k]) > score(A[row, k]) && (row = j)
            end
            @test isequal(MVMCOptimizers._ordinary_pivot(A, k), (row, score(A[row, k])))
            A[i, k] = i
        end
    end
end

@testset "Upper triangle after a skew pivot swap" begin
    for T in (Float64, ComplexF64), n in (4, 9, 32)
        parent = fill(T(99), n+2, n+2)
        A = view(parent, 2:n+1, 2:n+1)
        for k in 3:n, kp in 1:k-2
            for j in 1:n, i in 1:n
                A[i, j] = T == Float64 ? i-j : complex(i-j, i^2-j^2)
            end
            # A skew pivot permutes the same two rows and columns. Only
            # the stored upper triangle is changed, including trailing columns.
            perm = collect(1:n)
            perm[kp], perm[k-1] = perm[k-1], perm[kp]
            expected = copy(A)
            for j in 1:n, i in 1:j-1
                expected[i, j] = A[perm[i], perm[j]]
            end
            MVMCOptimizers._swap_skew_pivot!(A, kp, k-1, k, n)
            @test A == expected
        end
        @test all(==(99), parent[[1,end], :])
        @test all(==(99), parent[:, [1,end]])
    end
end
