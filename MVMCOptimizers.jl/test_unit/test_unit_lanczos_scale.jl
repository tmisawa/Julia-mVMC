using Test, MVMCOptimizers

@testset "Stabilized Lanczos log weights" begin
    M = MVMCOptimizers
    polar(z) = M.power_polar(ComplexF64(z))
    zero_amp = polar(0)
    @test zero_amp.logabs == -Inf
    @test M.power_sum([zero_amp, zero_amp]) == zero_amp
    cancelled = M.power_sum(polar.([1e300, -1e300]))
    @test cancelled.logabs == -Inf
    @test isfinite(cancelled.logerror)
    @test !M.power_exact_zero(cancelled)
    @test M.power_exact_zero(M.power_product(cancelled, zero_amp))
    @test M.power_product(cancelled, cancelled).logerror == 2*cancelled.logerror
    @test M.power_sum([cancelled, polar(1e260)]).logabs == -Inf
    @test isfinite(M.power_sum([cancelled, polar(1e296)]).logabs)
    @test_throws "Nonfinite" polar(Inf)

    for x in (nextfloat(0.0), 1e-300, 1.0, 1e300, floatmax(Float64))
        a = polar(complex(x,x))
        @test isfinite(a.logabs)
        @test a.phase ≈ (1+im)/sqrt(2)
        @test M.power_ratio(a, polar(complex(x,-x))) ≈ im atol=2e-15
        @test M.power_moment(a, a, -2a.logabs, 0.0) ≈ 1 atol=2e-15
    end

    # Retain a smaller component only when it exceeds the roundoff bound.
    @test M.power_sum(polar.([1e250, 1e240, -1e250])).logabs ≈ log(1e240)
    s = M.power_sum(polar.([1e250, 1e200, -1e250]))
    @test s.logabs == -Inf
    @test s.logerror > log(1e200)
    @test !M.power_energy_available(s, polar(1))
    @test !M.power_energy_available(polar(1), s)
    @test M.power_energy_available(zero_amp, polar(1))
    @test M.power_energy_available(polar(1e300), polar(1e-300))
    # Both inputs can be finite while their ratio remains unresolved.
    weak = M.KrylovAmplitude(1.0+0im, 0.0, log(0.55))
    @test !M.power_energy_available(weak, weak)
    @test M.power_energy_available(weak, polar(1))
    @test M.power_logadd(-Inf, -Inf) == -Inf
    @test M.power_logadd(1000.0, 1000.0) ≈ 1000 + log(2)

    values = polar.([1e-280 1e280 0.0; 2e-280 2e280 0.0])
    value(x,k) = values[x,k+1]
    peak, sums, scales = fill(-Inf,3), zeros(3), zeros(3)
    for x in (1,2)
        M.power_pilot_sample!(peak, sums, value, x)
    end
    M.power_basis_scales!(scales, peak, sums, 2, M.serial_context())
    @test scales ≈ [-log(1e-280)-log(2.5)/2, -log(1e280)-log(2.5)/2, 0.0] atol=1e-12
    @test M.power_guide(value, 1, scales, false) ≈ log(0.8 + 3*0x1p-40) atol=1e-12
    @test M.power_guide(value, 2, scales, false) ≈ log(3.2 + 3*0x1p-40) atol=1e-12
    @test M.power_coefficients(ComplexF64[im, -0.5], [1000.,1000.]) ≈ [1, 0.5im] atol=1e-13
    @test_throws "Underflow" M.power_coefficients(ComplexF64[1,1], [0.,1000.])
    @test M.power_tau(fill(-0.5, 14)) == 0.5
    # The serial mean differs by one ulp from these identical samples.
    @test M.power_tau(fill(-0.5000000000000002, 14)) ≈ 7.0
    @test M.power_tau(repeat([-1.0, 1.0], 4)) == 0.5
    @test M.power_tau([-1., -1., -1., -1., 1., 1., 1., 1.]) ≈ 1.25
end

@testset "Scaled Lanczos pivots and row assembly" begin
    M = MVMCOptimizers
    pfaffian(a) = M.power_pfaffian!(ComplexF64.(a), zeros(Int, size(a,1)))
    @test pfaffian(zeros(0,0)) == M.POWER_ONE
    @test pfaffian(zeros(4,4)) == M.POWER_ZERO
    @test M.power_ratio(pfaffian([0 1im; -1im 0]), M.POWER_ONE) ≈ im
    # The last column selects row 1 as pivot, so the first pair is swapped.
    # Pf(S) = S₁₂ S₃₄ - S₁₃ S₂₄ + S₁₄ S₂₃ = -1 + 4i.
    a = [0 1 1 4; -1 0 im 2; -1 -im 0 1; -4 -2 -1 0]
    for scale in (1e-300, 1.0, 1e300)
        pf = pfaffian(scale .* a)
        @test pf.phase ≈ sign(-1+4im)
        @test pf.logabs ≈ 2log(scale) + log(sqrt(17)) atol=1e-12
        # A third pair tests the sign difference between the two matrix
        # layouts. Each pivot fits even when the product does not.
        b = zeros(6,6)
        b[1:4,1:4] .= scale .* real.(a)
        b[5,6] = scale
        b[6,5] = -scale
        for T in (Float64, ComplexF64)
            raw = M.power_pfaffian!(T.(b), zeros(Int,6))
            gc = M.power_pfaffian!(-T.(b), zeros(Int,6); negated=true)
            @test raw.phase ≈ -1
            @test raw.logabs ≈ 3log(scale) atol=1e-12
            @test gc.phase == raw.phase
            @test gc.logabs ≈ raw.logabs
            @test M.power_ratio(M.power_projection(raw, -3log(scale)), M.POWER_ONE) ≈ -1 atol=1e-12
        end
    end
    for K in (UInt64, UInt128, BigInt)
        row = M.PowerRow(K)
        high = K == UInt64 ? K(4) : (one(K)<<64) + 1
        append!(row.moves, [(high, 1e20), (3, 1im), (high, 2), (high, -1e20),
                            (2, 4), (2, -4)])
        visits = K[]
        result = M.power_apply!(row) do x
            push!(visits, x)
            M.POWER_ONE
        end
        @test visits == (K == UInt64 ? [K(3), high] : [high, K(3)])
        @test M.power_ratio(result, M.POWER_ONE) ≈ 2+im
        empty!(row.moves)
        @test M.power_apply!(identity, row) == M.POWER_ZERO
    end
end

@testset "Compensated Lanczos blocks and coefficient normalization" begin
    M = MVMCOptimizers
    sums = zeros(ComplexF64,2,2,3,2)
    corrections = zero(sums)
    for z in (1e30-1e30im, 1+3im, -1e30+1e30im)
        M.power_add_moment!(sums, corrections, 1, 2, 2, 1, z)
    end
    @test (sums+corrections)[1,2,2,1] == 1+3im
    @test iszero(view(sums+corrections, :, :, :, 2))

    # Unscaled products of the basis and its image exceed double range.
    # The normalized matrix has ordinary complex entries.
    basis = [M.KrylovAmplitude(1, 1024.0), M.KrylovAmplitude(im, 1025.0)]
    images = [basis[2], M.KrylovAmplitude(-1, 1026.0)]
    M.power_moments!(sums, corrections, 2, basis, images, [-1024.,-1025.,-1026.], 0.0)
    S, H, Q = eachslice((sums+corrections)[:,:,:,2]; dims=3)
    @test S ≈ [1 im; 0 1]
    @test H ≈ exp(1.0) .* [im -1; 1 im]
    @test Q ≈ exp(2.0) .* S
    for scale in (1e-200, 1.0, 1e200)
        coeff = M.power_coefficients(scale .* ComplexF64[-im, 1], [log(0.5), 0.0])
        @test coeff ≈ [0.5, im]
    end
    @test_throws "No finite" M.power_coefficients(zeros(ComplexF64, 2), [0., 0.])
end
