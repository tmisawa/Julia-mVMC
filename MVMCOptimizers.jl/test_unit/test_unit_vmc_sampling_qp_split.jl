using Test
using MVMCOptimizers
using MVMCOptimizers: calculate_ip_fcmp, calculate_log_ip_fcmp,
                      calculate_ip_real, calculate_log_ip_real
using MVMCExpertModeParsers

function qp_weight_data(weights::Vector{ComplexF64})
    data = MVMCExpertModeParsers.ExpertModeData()
    data.qp_weights = MVMCExpertModeParsers.QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = copy(weights)
    return data
end

@testset "IP helpers default to no reduction and allow empty ranges" begin
    data = qp_weight_data(ComplexF64[2.0 + 0.0im, 3.0 + 0.0im, 5.0 + 0.0im])
    pf = ComplexF64[7.0 + 0.0im, 11.0 + 0.0im, 13.0 + 0.0im]
    @test calculate_ip_fcmp(pf, 1, 4, data) == 112.0 + 0.0im
    @test calculate_ip_fcmp(pf, 2, 3, data) == 33.0 + 0.0im
    @test calculate_ip_fcmp(pf, 2, 2, data) == 0.0 + 0.0im
    @test calculate_log_ip_fcmp(pf, 1, 4, data) ≈ log(112.0 + 0.0im)
end

@testset "real IP helpers default to no reduction and allow empty ranges" begin
    data = qp_weight_data(ComplexF64[2.0 + 9.0im, 3.0 + 0.0im])
    pf = [7.0, 11.0]
    @test calculate_ip_real(pf, 1, 3, data) == 47.0
    @test calculate_ip_real(pf, 2, 2, data) == 0.0
    @test calculate_log_ip_real(pf, 1, 3, data) ≈ log(47.0)
    @test calculate_log_ip_real([3.0, -2.0], 1, 3, data) == -Inf
    @test calculate_log_ip_real([-1e-250, 0.0], 1, 3, data) ≈ log(2e-250)
end

@testset "comm1 reduction requires a context" begin
    data = qp_weight_data(ComplexF64[1.0 + 0.0im])
    pf = ComplexF64[2.0 + 0.0im]
    @test_throws ArgumentError calculate_ip_fcmp(pf, 1, 2, data; reduce = :comm1)
    @test calculate_ip_fcmp(pf, 1, 2, data; ctx = serial_context(), reduce = :comm1) ==
          2.0 + 0.0im
end

@testset "Single real hops reduce spin sectors in four lanes" begin
    # Put the cancellation in the first lane. A serial dot product loses
    # the unit contribution before cancelling the two large values.
    for ne in 5:12, spin in 0:1
        n = ne + 1
        data = qp_weight_data(ComplexF64[0, 3])
        data.modpara = MVMCExpertModeParsers.ModParaParameters(nsite = n, nelec = ne)
        state = MVMCOptimizers.VMCOptimizationState(n, ne, 0, 0, 2, 1, false, false)
        sm = state.slater_matrix
        sm.pf_m_real[2] = 2
        idx = [0:ne-1; 0:ne-1]
        # Read only plane two. Exercise both choices of spin stride.
        inv_start = (2ne)^2 + spin * ne
        slt_start = (2n)^2 + spin * n
        sm.inv_m_real[inv_start .+ [1, 2, 5]] .= [2.0^54, 1.0, -2.0^54]
        sm.slater_elm_real[slt_start+1:slt_start+ne] .= 1
        pf = [71.0, 0.0]
        MVMCOptimizers.calculate_new_pf_m2_real!(0, 0, pf, idx, 2, 3, data, state)
        @test pf == [71.0, -2.0]
        @test MVMCOptimizers.calculate_new_pf_m2_ip_real(0, 0, idx, 2, 3, data, state) == -6.0
    end
end

@testset "Complex hopping uses a separate reduction for each fixed spin" begin
    M = MVMCOptimizers
    data = qp_weight_data(ComplexF64[0, 3])
    data.modpara = MVMCExpertModeParsers.ModParaParameters(nsite=3, nelec=2)
    state = M.VMCOptimizationState(3, 2, 0, 0, 2, 1, true, true)
    sm = state.slater_matrix
    sm.pf_m[2] = 2im
    sm.inv_m[17:20] .= [2.0^54, 0, -2.0^54, 1]
    sm.slater_elm[37:42] .= 1
    idx, spins = [0, 1, 0, 1], [0, 0, 1, 1]
    trial = ComplexF64[17, 31]
    M.calculate_new_pf_m2!(0, 0, trial, idx, 2, 3, data, state)
    @test trial == [17, 0]
    # General orbitals use one reduction across all four labels.
    for f in (M.calculate_new_pf_m2_fsz!, M.calculate_new_pf_m_fsz!)
        f(0, 0, trial, idx, spins, 2, 3, data, state)
        @test trial == [17, -2im]
    end
end

@testset "Complex accepted hops keep the full and split spin layouts in sync" begin
    M = MVMCOptimizers
    for ne in (2, 8, 9), s in 0:1
        n = ne + 1
        d = qp_weight_data(ComplexF64[1, 1])
        d.modpara = MVMCExpertModeParsers.ModParaParameters(nsite=n, nelec=ne)
        a, b = (M.VMCOptimizationState(n, ne, 0, 0, 2, 1, true, general)
                for general in (false, true))
        idx, spn = [0:ne-1; 0:ne-1], [zeros(Int, ne); ones(Int, ne)]
        plane = [complex(sin(i*j + j), cos(2i - j*j)) for i in 1:2n, j in 1:2n]
        for sm in (a.slater_matrix, b.slater_matrix)
            sm.slater_elm[4n^2+1:8n^2] .= vec(copy(transpose(plane - transpose(plane))))
            fill!(sm.inv_m, 7)
            fill!(sm.pf_m, 11)
        end
        @test M.calculate_m_all_fcmp!(idx, 2, 3, d, a) == 0
        @test M.calculate_m_all_fsz!(idx, spn, 2, 3, d, b) == 0
        idx[1+s*ne] = ne
        M.update_m_all!(0, s, idx, 2, 3, d, a)
        M.update_m_all_fsz!(s*ne, s, idx, spn, 2, 3, d, b)
        @test a.slater_matrix.pf_m == b.slater_matrix.pf_m
        @test a.slater_matrix.inv_m == b.slater_matrix.inv_m
        @test a.slater_matrix.pf_m[1] == 11
        @test all(==(7), @view a.slater_matrix.inv_m[1:4ne^2])
        @test M.calculate_m_all_fsz!(idx, spn, 2, 3, d, b) == 0
        @test a.slater_matrix.pf_m[2] ≈ b.slater_matrix.pf_m[2]
        @test a.slater_matrix.inv_m ≈ b.slater_matrix.inv_m
    end
end
