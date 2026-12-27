using Test, Random, MVMCOptimizers
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters, QuantumProjectionWeights, NBodyTerm

@testset "Grand canonical Green functions in Fock order" begin
    M = MVMCOptimizers
    L = 10
    function setup(A, B)
        d = ExpertModeData()
        d.modpara = ModParaParameters(nsite=L, nelec=L÷2, grand_canonical=true,
            nsp_gauss_leg=1, nmp_trans=2)
        d.i_flg_orbital_general = 1
        d.qp_weights = QuantumProjectionWeights()
        d.qp_weights.qp_full_weight = ComplexF64[0.75-0.25im, 0.5im]
        push!(d.nbody_g, NBodyTerm([(i, 0, i+1, 0) for i in 0:3], 1.0im))
        state = M.VMCOptimizationState(L, L÷2, 0, 0, 2, 1, true, true)
        for (q, matrix) in enumerate((A, B))
            rows = (q-1)*length(A) .+ (1:length(A))
            state.slater_matrix.slater_elm[rows] .= vec(transpose(matrix))
        end
        return M.GrandCanonicalCache(UInt64, d, state)
    end
    rng = MersenneTwister(128)
    A = randn(rng, ComplexF64, 2L, 2L)
    B = randn(rng, ComplexF64, 2L, 2L)
    cache = setup(A-transpose(A), B-transpose(B))
    full = setup(A-transpose(A), B-transpose(B))
    g = cache.green
    @test g !== nothing
    noncached = Set{Symbol}()
    for n in 0:2:2L, _ in 1:16
        labels = randperm(rng, 2L)
        mask = foldl(|, (UInt64(1) << (i-1) for i in labels[1:n]); init=UInt64(0))
        amplitude = M.gc_amplitude!(cache, mask)
        for k in -1:4
            if k == -1
                n >= 2 || continue
                ops = (-labels[1], -labels[2])
                move = :remove
            elseif k == 0
                n+2 <= 2L || continue
                ops = (labels[n+1], labels[n+2])
                move = :add
            else
                k <= min(n, 2L-n) || continue
                ops = Tuple(Iterators.flatten((labels[n+i], -labels[i]) for i in 1:k))
                move = k == 1 ? :hop : :multi
            end
            next, sign = M.fock_apply(mask, ops)
            delete!(cache.amplitudes, next)
            expected, proj = M.gc_amplitude!(full, next)
            psi, x = M.gc_green_candidate!(g, cache, mask, next, amplitude[1])
            @test psi ≈ expected rtol=1e-10 atol=1e-10
            @test x == proj
            @test g.anchor == mask
            @test M.gc_green(cache, mask, amplitude, ops) ≈ sign*conj(expected/amplitude[1]) rtol=1e-10 atol=1e-10
            haskey(cache.amplitudes, next) || push!(noncached, move)
        end
        @test M.gc_sampler(cache) === g.updates
        @test g.anchor === nothing
    end
    @test noncached == Set((:add, :remove, :hop, :multi))

    # The first component is singular in the current state and regular
    # after moving the second electron. It must contribute to the result.
    S = zeros(ComplexF64, 2L, 2L)
    S[1,3] = 1
    cache = setup(S-transpose(S), B-transpose(B))
    mask, next = UInt64(3), UInt64(5)
    amplitude = M.gc_amplitude!(cache, mask)
    psi, _ = M.gc_green_candidate!(cache.green, cache, mask, next, amplitude[1])
    @test !cache.green.updates.regular[1]
    @test psi ≈ first(M.gc_amplitude!(cache, next))

    # A tiny nonzero pivot in just one component must survive projection.
    A = zeros(ComplexF64, 2L, 2L)
    A[1,2] = A[3,4] = 1
    B = copy(A)
    A[5,6] = 1e-15
    B[5,6] = 1
    cache = setup(A-transpose(A), B-transpose(B))
    cache.data.qp_weights.qp_full_weight .= (1e16, 1)
    mask, next = UInt64(15), UInt64(60)
    amplitude = M.gc_amplitude!(cache, mask)
    psi, _ = M.gc_green_candidate!(cache.green, cache, mask, next, amplitude[1])
    @test psi ≈ 11
    @test psi ≈ first(M.gc_amplitude!(cache, next))
end
