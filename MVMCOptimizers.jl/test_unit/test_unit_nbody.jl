using Test, Random, MVMCOptimizers
using MVMCExpertModeParsers: MVMCExpertModeParsers, ExpertModeData, ModParaParameters, NBodyTerm

@testset "N-body measurements with reordered labels and spin changes" begin
    M = MVMCOptimizers
    rng = MersenneTwister(567)
    for mode in (:real, :cmp, :fsz), ne in (3, 4, 6)
        ns, nq = 2ne, 3
        fsz = mode === :fsz
        data = ExpertModeData()
        data.modpara = ModParaParameters(nsite=ns, nelec=ne, ncond=2ne,
                                         nsp_gauss_leg=nq, nmp_trans=1)
        MVMCExpertModeParsers.init_qp_weight!(data)
        fill!(data.qp_weights.qp_full_weight, ComplexF64(1/nq))
        state = M.VMCOptimizationState(ns, ne, 0, 0, nq, 1, mode !== :real, fsz)
        sm = state.slater_matrix
        T = mode === :real ? Float64 : ComplexF64
        slater = mode === :real ? sm.slater_elm_real : sm.slater_elm
        for q in 1:nq
            a = randn(rng, T, 2ns, 2ns)
            slater[(q-1)*(2ns)^2+1:q*(2ns)^2] .= vec(transpose(a-transpose(a)))
        end
        idx = vcat(randperm(rng, ne), randperm(rng, ne)) .- 1
        spin = repeat(0:1, inner=ne)
        if fsz
            perm = randperm(rng, 2ne)
            idx, spin = idx[perm], spin[perm]
        end
        cfg = fill(-1, 2ns)
        for i in eachindex(idx)
            cfg[1+idx[i]+ns*spin[i]] = fsz ? i-1 : (i-1)%ne
        end
        num = Int.(cfg .>= 0)
        if mode === :real
            @test M.calculate_m_all_real!(idx, 1, nq+1, data, state) == 0
            ip = ComplexF64(M.calculate_ip_real(sm.pf_m_real, 1, nq+1, data))
        else
            status = fsz ? M.calculate_m_all_fsz!(idx, spin, 1, nq+1, data, state) :
                           M.calculate_m_all_fcmp!(idx, 1, nq+1, data, state)
            @test status == 0
            ip = M.calculate_ip_fcmp(sm.pf_m, 1, nq+1, data; reduce=:none)
        end
        @test isfinite(ip) && !iszero(ip)
        original = deepcopy((idx, cfg, num, spin, sm.inv_m, sm.inv_m_real, sm.pf_m, sm.pf_m_real))
        function probe(factors, measurement)
            M.nbody_green(NBodyTerm(factors, 1), ip, idx, cfg, num, Int[], data, state,
                          mode !== :real, fsz ? spin : nothing; measurement)
        end
        # For three or more distinct moves, the general evaluation factors
        # the entire new matrix without using the stored inverse.
        moves = [(ne+i, fsz ? 1-s : s, i, s) for i in 0:ne-1 for s in 0:1]
        for m in 1:2ne, rep in 1:3
            factors = shuffle(rng, moves)[1:m]
            expected = probe(factors, false)
            @test probe(factors, true) ≈ expected rtol=1e-10 atol=1e-11
            occupied = vcat(factors, [(0,0,0,0), (1,1,1,1)])
            @test probe(occupied, true) ≈ expected rtol=1e-10 atol=1e-11
            @test iszero(probe(vcat(occupied, [(ne,0,ne,0)]), true))
        end
        # Two successive hops of the same electron do not form a disjoint update.
        linked = [(ne+1,0,ne,0), (ne,0,0,0), (ne,1,1,1)]
        @test probe(linked, true) ≈ probe(linked, false) rtol=1e-10 atol=1e-11
        @test (idx, cfg, num, spin, sm.inv_m, sm.inv_m_real, sm.pf_m, sm.pf_m_real) == original
    end
end
