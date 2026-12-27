using Test, MVMCOptimizers
using Random: MersenneTwister, randperm
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters

@testset "Complex FSZ exchange in particle-label order" begin
    M = MVMCOptimizers
    rng = MersenneTwister(3782)
    nq = 3
    for m in (1, 2, 3, 5, 10)
        n, L = 2m, 2m+2
        d = ExpertModeData()
        d.modpara = ModParaParameters(nsite=L, nelec=m, nsp_gauss_leg=1, nmp_trans=nq)
        d.i_flg_orbital_general = 1
        state = M.VMCOptimizationState(L, m, 0, 0, nq, 1, true, true)
        mat = state.slater_matrix
        for q in 1:nq
            A = randn(rng, ComplexF64, 2L, 2L)
            mat.slater_elm[(q-1)*(2L)^2+1:q*(2L)^2] .= vec(A-transpose(A))
        end
        for _ in 1:12
            idx = randperm(rng, L)[1:n] .- 1
            spin = Int.(randperm(rng, n) .<= m)
            a = rand(rng, eachindex(idx))
            b = findfirst(!=(spin[a]), spin)
            @test M.calculate_m_all_fsz!(idx, spin, 1, nq+1, d, state) == 0
            i, j = idx[a], idx[b]
            idx[a], idx[b] = j, i
            args = (a-1, spin[a], b-1, spin[b])
            candidate = similar(mat.pf_m)
            M.calculate_new_pf_m_two_fsz!(args..., candidate, idx, spin, 1, nq+1, d, state)
            @test M.update_m_all_two_fsz!(args..., i, j, idx, spin, 1, nq+1, d, state) == 0
            updated, inverse = copy(mat.pf_m), copy(mat.inv_m)
            @test M.calculate_m_all_fsz!(idx, spin, 1, nq+1, d, state) == 0
            @test updated ≈ mat.pf_m rtol=1e-10
            @test candidate ≈ mat.pf_m rtol=1e-10
            @test inverse ≈ mat.inv_m rtol=1e-9
        end
    end
end
