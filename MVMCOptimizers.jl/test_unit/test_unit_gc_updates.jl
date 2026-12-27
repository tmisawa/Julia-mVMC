using Test, MVMCOptimizers, LinearAlgebra
using Random: MersenneTwister
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters, QuantumProjectionWeights

@testset "Grand canonical label-ordered Pfaffians" begin
    M = MVMCOptimizers
    function make_cache(matrices)
        L = size(first(matrices),1) ÷ 2
        nq = length(matrices)
        d = ExpertModeData()
        d.modpara = ModParaParameters(nsite=L, nelec=L÷2, grand_canonical=true,
            nsp_gauss_leg=1, nmp_trans=nq, reweight=1)
        d.i_flg_orbital_general = 1
        d.qp_weights = QuantumProjectionWeights()
        d.qp_weights.qp_full_weight = ComplexF64[1, im][1:nq]
        state = M.VMCOptimizationState(L, L÷2, 0, 0, nq, 1, true, true)
        for (q, A) in enumerate(matrices)
            rows = (q-1)*length(A) .+ (1:length(A))
            state.slater_matrix.slater_elm[rows] .= vec(transpose(A))
        end
        return M.GrandCanonicalCache(UInt64, d, state)
    end

    # Independent cofactor expansion, including the empty Pfaffian.
    function expand(A)
        n = size(A,1)
        n == 0 && return one(ComplexF64)
        value = zero(ComplexF64)
        for j in 2:n
            rest = [2:j-1; j+1:n]
            value += (-1)^j * A[1,j] * expand(A[rest,rest])
        end
        return value
    end

    rng = MersenneTwister(27015)
    matrices = map(1:2) do q
        A = randn(rng, ComplexF64, 6, 6)
        A - transpose(A)
    end
    cache = make_cache(matrices)
    @test M.gc_sampler(cache) isa M.GCUpdates
    cache.data.modpara.reweight = 0
    @test M.gc_sampler(cache) === nothing
    cache.data.modpara.nsp_gauss_leg = 2
    @test M.gc_sampler(cache) isa M.GCUpdates
    cache.data.modpara.nsp_gauss_leg = 1

    labels = [5, 2, 4, 1, 0, 3]
    function check_move(n, move, a, b, i, j)
        u = M.GCUpdates(cache)
        M.gc_rebuild!(u, cache, labels, n)
        @test all(u.regular)
        copyto!(u.trial, labels)
        M.gc_edit_labels!(u.trial, n, move == :hop, move == :add, a, b, i, j)
        nn = n + (move == :hop ? 0 : move == :add ? 2 : -2)
        active = u.trial[1:nn] .+ 1
        S = [A[active, active] for A in matrices]
        pf = expand.(S)
        ip = pf[1] + im*pf[2]
        @test M.gc_candidate!(u, cache, n, nn, move, a, b) ≈ ip atol=1e-12
        @test u.candidate ≈ pf atol=1e-12
        @test M.gc_commit!(u, cache, n, nn, move, a, b) ≈ ip atol=1e-12
        @test M.gc_label_value!(cache, u.trial, nn) ≈ ip atol=1e-12
        @test all(u.regular)
        for q in eachindex(S)
            nn > 0 && @test u.inverse[1:nn,1:nn,q] * (-S[q]) ≈ I atol=1e-12
        end
    end

    for n in 0:2:6
        n < 6 && check_move(n, :add, 0, 0, labels[n+1], labels[n+2])
        for a in 1:n, j in n+1:6
            check_move(n, :hop, a, 0, labels[a], labels[j])
        end
        # Includes swapping the penultimate label twice.
        for a in 1:n, b in a+1:n
            check_move(n, :remove, a, b, 0, 0)
        end
    end

    @testset "Singular components, recovery and residual probes" begin
        A = zeros(ComplexF64,4,4)
        B = zero(A)
        A[1,2], A[2,1] = 1, -1
        A[1,3], A[3,1] = 2, -2
        B[1,3], B[3,1] = im, -im
        c = make_cache([A, B])
        u = M.GCUpdates(c)
        @test M.gc_rebuild!(u, c, [0,1,-1,-1], 2) == 1
        @test u.regular == [true, false]
        u.trial .= [0,2,-1,-1]
        @test M.gc_candidate!(u, c, 2, 2, :hop, 2, 0) == 1
        @test M.gc_commit!(u, c, 2, 2, :hop, 2, 0) == 1
        @test all(u.regular)
        @test u.pf == [2, im]
        u.inverse[1,2,1] += 0.5
        @test !M.gc_probe!(u, c, u.trial, 2, 1)
        # The bad entry is outside the candidate row, but corrupts the
        # accepted inverse. The residual check triggers a rebuild.
        u.trial .= [0,1,-1,-1]
        @test M.gc_candidate!(u, c, 2, 2, :hop, 2, 0) == 1
        @test M.gc_commit!(u, c, 2, 2, :hop, 2, 0) == 1
        @test u.regular == [true, false]
        @test u.inverse[1:2,1:2,1] == inv(-A[1:2,1:2])
        @test u.accepted == 2
        u.trial .= [0,2,-1,-1]
        M.gc_candidate!(u, c, 2, 2, :hop, 2, 0)
        # The third accepted move on two sites triggers a full rebuild.
        u.inverse[2,1,1] = NaN
        @test M.gc_commit!(u, c, 2, 2, :hop, 2, 0) == 1
        @test u.accepted == 0
        @test all(u.regular)
        @test all(isfinite, u.inverse[1:2,1:2,:])

        A[3,4], A[4,3] = 2.0^-65, -2.0^-65
        c = make_cache([A])
        u = M.GCUpdates(c)
        @test M.gc_rebuild!(u, c, [0,1,2,3], 4) == 2.0^-65
        @test !u.regular[1]
        c.slater[2] = NaN
        @test_throws "Nonfinite grand canonical Slater" M.gc_rebuild!(u, c, [0,1], 2)
    end
end
