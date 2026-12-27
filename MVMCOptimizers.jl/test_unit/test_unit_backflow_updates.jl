using Test
using Random
using LinearAlgebra
using MVMCOptimizers

@testset "BackFlow skew updates" begin
    M = MVMCOptimizers
    for (raw, expected) in ((nothing, 32), ("", 32), ("0", 32), (" -2", 32),
                            ("1", 1), (" +004a", 4), ("33", 32), ("1"^64, 32))
        withenv("MVMC_BF_FSZ_PF_UPDATE_KFULL" => raw) do
            @test M.bf_fsz_kfull(M.serial_context()) == expected
        end
    end

    function direct_pf(A)
        F = copy(A)
        n = size(A, 1)
        pivots = zeros(Int, n)
        M._ordinary_zsktf2_c_order!(F, pivots, Val(true)) == 0 || return 0.0im
        return M.utu2pfa(n, F, n, pivots)
    end

    # Check the raw skew error before removing the symmetric part.
    A = ComplexF64[0 1+im; -1-im 1e-14]
    @test M.bf_skew!(A)
    @test A == -transpose(A)
    A[2,1] += 1e-5
    @test !M.bf_skew!(A)
    A[2,1] = Inf
    @test !M.bf_skew!(A)

    rng = MersenneTwister(1701)
    for n in (2, 4, 8, 16, 32), k in 1:n-1
        # Exercise noncontiguous changes and a separate commit permutation.
        u = M.BFUpdates(UInt64, n, 2, n, 32)
        append!(u.affected, randperm(rng, n)[1:k])
        u.order .= randperm(rng, n)
        for q in eachindex(u.pf)
            A = randn(rng, ComplexF64, n, n)
            A -= transpose(A)
            u.inverse[:,:,q] = inv(A)
            T = copy(A)
            T[:,u.affected] = randn(rng, ComplexF64, n, k)
            T[u.affected,:] = -transpose(T[:,u.affected])
            R = T[u.affected,u.affected]
            T[u.affected,u.affected] = R - transpose(R)
            u.columns[:,1:k,q] = T[:,u.affected]
            ratio = M.bf_pf_ratio!(u, q)
            @test ratio ≈ direct_pf(T)/direct_pf(A) rtol=1e-9 atol=1e-11
            @test M.bf_commit_component!(u, q)
            B = u.inverse[u.order,u.order,q]
            @test B == -transpose(B)
            @test B*T ≈ Matrix{ComplexF64}(I, n, n) atol=1e-9
        end
        fill!(u.columns, 0)
        @test iszero(M.bf_pf_ratio!(u, 1))
        @test !M.bf_commit_component!(u, 1)
        u.columns[1,1,1] = Inf
        @test iszero(M.bf_pf_ratio!(u, 1))
    end
end

@testset "BackFlow rejected update preserves the reference" begin
    M = MVMCOptimizers
    u = M.BFUpdates(UInt64, 4, 1, 4, 32)
    u.anchor = UInt64(0x33)
    u.reference .= [1, 1, 0, 0, 1, 1, 0, 0]
    u.labels .= [0, 1, 4, 5]
    u.pf[1] = 1.0
    check = (; old_reference=copy(u.reference), old_labels=copy(u.labels),
               old_pf=copy(u.pf), old_inverse=copy(u.inverse))
    @test isnothing(M.bf_check_reject!(check, u, UInt64(0x33)))
    @test_throws ErrorException M.bf_check_reject!(check, u, UInt64(0x35))
    for state in (u.reference, u.labels, u.pf, u.inverse)
        saved = state[1]
        state[1] += 1
        @test_throws ErrorException M.bf_check_reject!(check, u, UInt64(0x33))
        state[1] = saved
    end
    counts = M.BFPfCounts()
    redirect_stderr(devnull) do
        for dev in (1e-6, nextfloat(1e-6), Inf, NaN)
            M.bf_check_warn!(counts, "test", dev)
        end
    end
    @test counts.warnings == 3
end
