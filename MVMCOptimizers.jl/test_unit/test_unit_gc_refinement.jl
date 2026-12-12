using Test, MVMCOptimizers

@testset "GC Lanczos exact refinement" begin
    M = MVMCOptimizers
    expression = M.GCExpression
    # Include a row/column permutation and a singular matrix.
    a = M.GCExact[0 0 1 2; 0 0 3 4; -1 -3 0 5; -2 -4 -5 0]
    @test M.gc_exact_pfaffian!(a) == 2
    @test iszero(M.gc_exact_pfaffian!(zeros(M.GCExact, 4, 4)))
    @test M.gc_exact_pfaffian!(zeros(M.GCExact, 0, 0)) == 1

    x = expression(0=>2)
    y = expression(0=>1)
    @test M.gc_exact_accept(x, y, prevfloat(0.25))
    @test !M.gc_exact_accept(x, y, 0.25)
    @test !M.gc_exact_accept(x, expression(), 0.0)
    @test_throws ErrorException M.gc_exact_accept(expression(), y, 0.1)

    # Nonzero in exact arithmetic even though the two exponentials
    # round to the same Float64. Resolving the energy needs over 256 bits.
    delta = big(1)//(big(1)<<280)
    small = expression(0=>1, -delta=>-1)
    @test M.gc_exact_accept(y, small, 0.0)
    @test !M.gc_exact_accept(y, small, 0x1p-53)
    @test M.gc_exact_energy(small, expression(0=>1im)) ≈ 0x1p280 * im
    @test M.gc_exact_energy(small, expression()) == 0
    @test M.gc_exact_energy(expression(1000=>1im), expression(1000=>2)) == -2im
    @test isempty(M.gc_add_scaled!(copy(small), small, -1))
    @test M.gc_exp_bound(-delta, 128, false) < M.gc_exp_bound(-delta, 128, true)
end
