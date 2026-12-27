using Test
using MVMCOptimizers

@testset "unit/weight_average: complex SR uses only active columns" begin
    M = MVMCOptimizers
    for nsrcg in (false, true)
        state = M.VMCOptimizationState(2, 1, 0, 3, 1, 1, true, false)
        state.energy.wc = 4
        sr = state.sr_opt
        n = 2 * sr.sr_opt_size
        active = nsrcg ? 2n : n*n
        fill!(sr.sr_opt_oo, 4 + 8im)
        fill!(sr.sr_opt_ho, -8 + 4im)
        fill!(sr.sr_opt_o, 12)
        M.weight_average_sr_opt!(state; nsrcg)
        @test all(==(1 + 2im), sr.sr_opt_oo[1:active])
        @test all(==(4 + 8im), sr.sr_opt_oo[active+1:end])
        @test all(==(-2 + 1im), sr.sr_opt_ho)
        @test all(==(12), sr.sr_opt_o)
    end
end

@testset "unit/weight_average: real SR active range and MPI size1 skip" begin
    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 3, 1, 1, false, false)
    sr = state.sr_opt
    sr.sr_opt_oo_real .= collect(1.0:length(sr.sr_opt_oo_real))
    sr.sr_opt_ho_real .= collect(101.0:(100.0 + length(sr.sr_opt_ho_real)))
    state.energy.wc = 2.0 + 0.0im

    ctx_size1 = MVMCOptimizers.ParallelContext(
        true,
        nothing,
        nothing,
        nothing,
        0,
        1,
        0,
        1,
        0,
        1,
        0,
    )

    oo_active_len = sr.sr_opt_size * sr.sr_opt_size
    oo_before = copy(sr.sr_opt_oo_real)
    ho_before = copy(sr.sr_opt_ho_real)

    MVMCOptimizers.weight_average_sr_opt_real!(ctx_size1, state; nsrcg = false)

    @test sr.sr_opt_oo_real[1:oo_active_len] == oo_before[1:oo_active_len] ./ 2
    @test sr.sr_opt_oo_real[(oo_active_len+1):end] == oo_before[(oo_active_len+1):end]
    @test sr.sr_opt_ho_real == ho_before ./ 2
end

@testset "unit/weight_average: real SR-CG active OO length" begin
    state = MVMCOptimizers.VMCOptimizationState(2, 1, 0, 3, 1, 1, false, false)
    sr = state.sr_opt
    sr.sr_opt_oo_real .= collect(1.0:length(sr.sr_opt_oo_real))
    sr.sr_opt_ho_real .= collect(201.0:(200.0 + length(sr.sr_opt_ho_real)))
    state.energy.wc = 4.0 + 0.0im

    oo_active_len = 2 * sr.sr_opt_size
    oo_before = copy(sr.sr_opt_oo_real)
    ho_before = copy(sr.sr_opt_ho_real)

    MVMCOptimizers.weight_average_sr_opt_real!(state; nsrcg = true)

    @test sr.sr_opt_oo_real[1:oo_active_len] == oo_before[1:oo_active_len] ./ 4
    @test sr.sr_opt_oo_real[(oo_active_len+1):end] == oo_before[(oo_active_len+1):end]
    @test sr.sr_opt_ho_real == ho_before ./ 4
end

@testset "Reweighted SR and energy share the C reciprocal" begin
    M = MVMCOptimizers
    # A 40-visit projected chain can fall just short of total weight 40.
    # Forming the reciprocal through abs2(wc) loses one ulp on this input.
    wc = complex(prevfloat(40.0))
    q = M._ordinary_complex_divide(one(ComplexF64), wc)
    @test isreal(q)
    @test real(q) ≈ inv(real(wc))
    if M._ordinary_complex_uses_gnu(Base.BinaryPlatforms.os(Base.BinaryPlatforms.HostPlatform()),
                                   Base.BinaryPlatforms.libc(Base.BinaryPlatforms.HostPlatform()))
        @test real(q) == 0x1.999999999999bp-6
    end
    for complex_mode in (false, true)
        state = M.VMCOptimizationState(2, 1, 0, 3, 1, 1, complex_mode, false)
        state.energy.wc = wc
        state.energy.etot = 1
        state.energy.etot2 = 2
        M.weight_average_we!(state)
        @test state.energy.etot == q
        @test state.energy.etot2 == 2q
        sr = state.sr_opt
        oo = complex_mode ? sr.sr_opt_oo : sr.sr_opt_oo_real
        ho = complex_mode ? sr.sr_opt_ho : sr.sr_opt_ho_real
        fill!(oo, 1)
        fill!(ho, 2)
        complex_mode ? M.weight_average_sr_opt!(state) : M.weight_average_sr_opt_real!(state)
        @test first(oo) == q
        @test first(ho) == 2q
    end
end

@testset "Nonzero sample weights below epsilon normalize SR" begin
    M = MVMCOptimizers
    for complex_mode in (false, true)
        state = M.VMCOptimizationState(2, 1, 0, 3, 1, 1, complex_mode, false)
        state.energy.wc = 0x1p-900
        sr = state.sr_opt
        oo = complex_mode ? sr.sr_opt_oo : sr.sr_opt_oo_real
        ho = complex_mode ? sr.sr_opt_ho : sr.sr_opt_ho_real
        fill!(oo, 0x1p-900)
        fill!(ho, -0x1p-899)
        complex_mode ? M.weight_average_sr_opt!(state) : M.weight_average_sr_opt_real!(state)
        @test first(oo) == 1
        @test first(ho) == -2
    end
end
