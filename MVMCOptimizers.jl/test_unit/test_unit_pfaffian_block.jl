using Test, Random, MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters

@testset "Delayed Pfaffian updates" begin
    M = MVMCOptimizers
    width = M.pfaffian_block_width
    withenv("VMC_BLOCK_UPDATE_SIZE" => nothing) do
        @test width(ComplexF64, 0, false) == 0
        @test width(Float64, 2, true) == 0
    end
    for text in ("0", "-1", "101", "", "invalid")
        withenv("VMC_BLOCK_UPDATE_SIZE" => text) do
            @test width(Float64, 0, false) == 2
            @test width(ComplexF64, 0, false) == 4
            @test width(ComplexF64, 0, true) == 4
            @test width(Float64, 1, false) == 20
        end
    end
    withenv("VMC_BLOCK_UPDATE_SIZE" => " +003.extra") do
        @test width(Float64, 1, true) == 20
        @test width(Float64, 0, true) == 4
        @test width(ComplexF64, 2, true) == 3
        @test width(Float64, 1, false) == 3
    end

    # A split rank owns only the second and third planes. The first plane
    # is a sentinel, including during a full refresh of the delayed inverse.
    rng = MersenneTwister(27032)
    sites, m, nq = 10, 3, 3
    for T in (Float64, ComplexF64), general in (false, true), limit in (1, 4, 20)
        withenv("VMC_BLOCK_UPDATE_SIZE" => string(limit)) do
            data = ExpertModeData()
            data.modpara = ModParaParameters(nsite=sites, nelec=m, nsp_gauss_leg=1, nmp_trans=nq)
            data.i_flg_orbital_general = Int(general)
            state = M.VMCOptimizationState(sites, m, 0, 0, nq, 1, T === ComplexF64, general)
            mat = state.slater_matrix
            S = T === Float64 ? mat.slater_elm_real : mat.slater_elm
            for q in 1:nq
                A = randn(rng, T, 2sites, 2sites)
                S[(q-1)*(2sites)^2+1:q*(2sites)^2] .= vec(A-transpose(A))
            end
            idx = collect(0:2m-1)
            spin = general ? [1, 0, 0, 1, 0, 1] : nothing
            function factor!(st, labels, spins)
                if general
                    f! = T === Float64 ? M.calculate_m_all_fsz_real! : M.calculate_m_all_fsz!
                    return f!(labels, spins, 2, 4, data, st)
                end
                f! = T === Float64 ? M.calculate_m_all_real! : M.calculate_m_all_fcmp!
                return f!(labels, 2, 4, data, st)
            end
            @test factor!(state, idx, spin) == 0
            @test M.sampler_block(T, data, state, 4, 4, idx, spin) === nothing
            b = M.sampler_block(T, data, state, 2, 4, idx, spin)
            b.pf[1] = 17
            b.inv[1:4m^2] .= 13
            reference = deepcopy(state)
            ref = reference.slater_matrix
            pr = T === Float64 ? ref.pf_m_real : ref.pf_m
            br = T === Float64 ? ref.inv_m_real : ref.inv_m
            target = copy(b.pf)
            for step in 1:24
                # Include rejection followed by a different proposal, reverse
                # hops, repeated labels and simultaneous changes of both spins.
                a = mod1(step, 2m)
                changes = isodd(step) ? (a,) : (a, mod1(a+1, 2m))
                trial = copy(idx)
                ts = general ? copy(spin) : nothing
                free = setdiff(0:sites-1, idx)
                for (j, i) in enumerate(changes)
                    trial[i] = free[j]
                    general && iseven(step) && (ts[i] = 1-ts[i])
                end
                old = copy(b.pf)
                M.block_propose!(b, target, trial, ts)
                @test b.pf ≈ old rtol=1e-10
                @test target[1] == 17
                @test factor!(reference, trial, ts) == 0
                @test target ≈ pr rtol=1e-9
                if step % 5 != 0
                    M.block_accept!(b, target)
                    idx, spin = trial, ts
                    @test b.pf ≈ pr rtol=1e-9
                end
                if step == 1 && b.width > 1
                    @test b.pending == [1]
                    @test b.inv != br
                end
                if step % 6 == 0
                    M.block_flush!(b)
                    @test isempty(b.pending)
                    @test factor!(reference, idx, spin) == 0
                    @test b.inv ≈ br rtol=1e-9
                    @test all(==(13), b.inv[1:4m^2])
                end
            end
        end
    end

    # A vanishing plane can be accepted if another projection has weight.
    # After the reverse hop the plane must have a usable inverse again.
    withenv("VMC_BLOCK_UPDATE_SIZE" => "2") do
        data = ExpertModeData()
        data.modpara = ModParaParameters(nsite=2, nelec=1, nsp_gauss_leg=1, nmp_trans=2)
        state = M.VMCOptimizationState(2, 1, 0, 0, 2, 1, false, false)
        sm = state.slater_matrix
        for (q, x) in enumerate((0.0, 2.0))
            A = [0 0 0 1; 0 0 0 x; 0 0 0 0; -1 -x 0 0]
            sm.slater_elm_real[(q-1)*16+1:q*16] .= vec(transpose(A))
        end
        idx, next = [0, 1], [1, 1]
        @test M.calculate_m_all_real!(idx, 1, 3, data, state) == 0
        b = M.sampler_block(Float64, data, state, 1, 3, idx, nothing)
        saved = copy(b.inv)
        pf = similar(b.pf)
        M.block_propose!(b, pf, next, nothing)
        @test b.rebuild && pf == [0, 2]
        @test b.inv == saved
        M.block_accept!(b, pf)
        @test all(iszero, M.block_inverse(b, 1))
        M.block_propose!(b, pf, idx, nothing)
        @test b.rebuild && pf == [1, 1]
        M.block_accept!(b, pf)
        @test b.inv == saved
        M.block_propose!(b, pf, [1, 0], nothing)
        @test iszero(pf)
    end
end
