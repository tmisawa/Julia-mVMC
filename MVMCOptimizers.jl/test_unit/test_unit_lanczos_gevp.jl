using Test, LinearAlgebra, MVMCOptimizers

@testset "Stabilized Power-Lanczos generalized eigenproblem" begin
    solve(S, H, Q) = MVMCOptimizers.power_solve(cat(S, H, Q; dims=3))
    for d in (2, 3)
        S = Matrix{ComplexF64}(I, d, d)
        H = copy(S)
        H[1, 1] = -2
        H[1, 2] = im
        H[2, 1] = -im
        Q = H*H
        E = eigmin(Hermitian(H))
        for scale in (1e-100, 1.0, 1e100)
            sol = solve(scale*S, scale*H, scale*Q)
            @test sol.rank == d
            @test sol.condition ≈ 1
            @test sol.second ≈ E^2
            @test sol.residual < 1e-12
            @test H*sol.c ≈ E*sol.c
        end

        # Discarding a dependent direction is allowed only if the solution
        # still satisfies the original (unprojected) eigenproblem.
        dependent = ones(ComplexF64, d, d)
        @test solve(dependent, dependent, dependent).rank == 1
        @test_throws "residual" solve(dependent, H, Q)
        @test_throws "Nonfinite" solve(S, Inf*H, Q)
        @test_throws "Nonpositive" solve(-S, H, Q)
        @test_throws "Indefinite Lanczos overlap" solve(2dependent-S, H, Q)
        @test_throws "Indefinite squared" solve(S, H, -S)
        @test_throws "Negative Lanczos variance" solve(S, S, 0.99S)
        @test solve(S, S, (1-1e-12)*S).second ≈ 1
        @test_throws "imaginary" solve(im*S, H, Q)
        @test_throws "imaginary" solve(S, H, im*Q)
        @test_throws "anti-Hermitian" solve(S, H+im*S, Q)
        @test solve(S, H+0.01im*S, Q).second ≈ E^2
        @test solve(S, zero(H), zero(Q)).residual == 0
    end
end
