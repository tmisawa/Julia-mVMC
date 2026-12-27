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

@testset "Refined GC final state and chain diagnostics" begin
    M = MVMCOptimizers
    stats = M.GCFinalDiagnostics()
    expr = M.GCExpression
    x, y = expr(0=>2), expr(0=>1)
    @test !M.gc_exact_accept(x, y, 0.25, stats)
    @test stats.max_precision == 0
    @test M.gc_exact_accept(x, y, prevfloat(0.25), stats)
    @test stats.max_precision == 128
    delta = big(1)//(big(1)<<280)
    small = expr(0=>1, -delta=>-1)
    point = M.gc_exact_point(expr(-1100=>1im), y, (x, small, y), stats)
    @test stats.max_precision == 512
    @test point.logweight == -2200
    @test point.energy.logabs == 1100
    @test point.energy.phase == -1im
    @test M.power_exact_zero(M.gc_exact_point(y, expr(), (), stats).energy)

    io = IOBuffer()
    M.gc_report_final!(io, M.serial_context(), 1, stats)
    @test String(take!(io)) == "GC Lanczos bootstrap: chains=1 attempts=0 exact_zero=0 numeric_zero=0 local_energy=0 exhausted=0\n"
    stats.calls, stats.accepted, stats.exact_zero = 3, 1, 2
    stats.attempts, stats.initial_numeric_zero, stats.exhausted = 1024, 1024, true
    M.gc_report_final!(io, M.serial_context(), 1, stats)
    lines = split(chomp(String(take!(io))), '\n')
    @test lines == ["GC Lanczos refinement: chain=0 calls=3 accepted=1 exact_zero=2 max_precision=512",
                   "GC Lanczos bootstrap: chains=1 attempts=1024 exact_zero=0 numeric_zero=1024 local_energy=0 exhausted=1"]
end
