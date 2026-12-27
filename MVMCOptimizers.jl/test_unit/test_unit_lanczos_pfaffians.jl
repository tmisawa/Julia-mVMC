using Test, Random
using MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData
using MVMCExpertModeParsers: QuantumProjectionWeights, TransferTerm, CoulombIntraTerm, ExchangeTerm

@testset "Lanczos intermediate Pfaffian updates" begin
    M = MVMCOptimizers
    data = ExpertModeData()
    data.modpara.nsite = 6
    data.modpara.nelec = 3
    state = M.VMCOptimizationState(6, 3, 0, 0, 2, 1, false, false)
    rng = MersenneTwister(89)
    slater = state.slater_matrix.slater_elm_real
    # Full antisymmetric Slater matrices, two independent QP sectors.
    for q in 0:1
        a = randn(rng, 12, 12)
        a = a - transpose(a)
        for i in 0:11, j in 0:11
            slater[q * 144 + i * 12 + j + 1] = a[i+1, j+1]
        end
    end
    original = [0, 1, 2, 0, 1, 2]
    @test M.calculate_m_all_real!(original, 1, 3, data, state) == 0
    original_pf = copy(state.slater_matrix.pf_m_real)
    original_inv = copy(state.slater_matrix.inv_m_real)
    updated = similar(original_pf)
    direct = similar(original_pf)
    for moved in ([0,1,2,0,1,2], [3,1,2,0,1,2], [3,4,2,0,1,2],
                  [3,1,2,4,1,2], [3,4,5,0,1,2])
        @test M._lanczos_updated_pfaffians_real!(moved, original, data, state, updated) == 0
        @test M._lanczos_pfaffians_real!(moved, data, state, direct) == 0
        @test updated ≈ direct rtol=1e-11 atol=1e-11
        @test state.slater_matrix.pf_m_real == original_pf
        @test state.slater_matrix.inv_m_real == original_inv
    end
    for _ in 1:100
        moved = [randperm(rng, 6)[1:3] .- 1; randperm(rng, 6)[1:3] .- 1]
        @test M._lanczos_updated_pfaffians_real!(moved, original, data, state, updated) == 0
        @test M._lanczos_pfaffians_real!(moved, data, state, direct) == 0
        @test updated ≈ direct rtol=1e-11 atol=1e-11
    end
    # Compare the moved inverse with a direct sum of final overlaps for H*CA
    # and H*CACA. Both orders of the two-row update must restore the input.
    data.modpara.nsp_gauss_leg = 2
    data.modpara.lanczos_step = 1
    data.qp_weights = QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[0.25, 0.75]
    data.coulomb_intra_terms = [CoulombIntraTerm(1, 1.5)]
    data.transfer_terms = [TransferTerm(5, 1, -0.75 + 0im, :both)]
    data.exchange_terms = [ExchangeTerm(0, 3, 0.5)]
    cfg = M._lanczos_config(original, repeat([0,1,2,-1,-1,-1], 2),
                           repeat([1,1,1,0,0,0], 2), Int[])
    ip = M.calculate_ip_real(original_pf, 1, 3, data)
    saved = (inv=original_inv, pf=original_pf, scratch=M.VMCMainCalScratch(state))
    for (moved, source) in (
        (only(M._lanczos_apply_one_body(cfg, 3, 0, 0, data))[2], 1),
        (only(M._lanczos_apply_two_body(cfg, 3, 0, 4, 1, 0, 1, data))[2], 8),
        (only(M._lanczos_apply_two_body(cfg, 4, 1, 3, 0, 0, 0, data))[2], 1),
    )
        direct_h = M._lanczos_local_hamiltonian_from_config!(
            moved, cfg, zero(ComplexF64), ComplexF64(ip), data, state; all_complex=false)
        updated_h = M._lanczos_moved_real!(moved, cfg, ip, data, state, saved, source)
        @test updated_h ≈ direct_h rtol=1e-11 atol=1e-11
        @test state.slater_matrix.pf_m_real == original_pf
        @test state.slater_matrix.inv_m_real == original_inv
    end
    # A zero row in one QP sector makes a moved configuration singular. The
    # update must take the same failure path as a fresh factorization.
    for j in 0:11
        slater[3 * 12 + j + 1] = 0.0
        slater[j * 12 + 3 + 1] = 0.0
    end
    nodal = [3,1,2,0,1,2]
    @test M._lanczos_updated_pfaffians_real!(nodal, original, data, state, updated) != 0
    @test M._lanczos_pfaffians_real!(nodal, data, state, direct) != 0
    singular = only(M._lanczos_apply_one_body(cfg, 3, 0, 0, data))[2]
    @test isnothing(M._lanczos_moved_real!(singular, cfg, ip, data, state, saved, 1))
    @test state.slater_matrix.pf_m_real == original_pf
    @test state.slater_matrix.inv_m_real == original_inv
end
