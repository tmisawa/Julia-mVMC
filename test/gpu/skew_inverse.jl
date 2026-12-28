using CUDA, LinearAlgebra, MVMCExpertModeParsers, MVMCOptimizers, Random, Test
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)

@testset "Two-electron exchange near a node of one projected sector" begin
    path = joinpath(@__DIR__, "..", "..", "examples", "inputs", "hubbard_chain_real", "namelist.def")
    data, _ = GPU.prepared_gpu_data(path; seed=79)
    empty!(data.green_one_terms)
    empty!(data.green_two_ex_terms)
    data.green_two_terms = [MVMCExpertModeParsers.GreenTwoTerm(5, 0, 0, 5, :up, :up, :down, :down)]
    s = gpu_state(data; configurations=reshape(Int32.(0:5), 6, 1))
    fill!(s.parameters, 0)
    weights = zeros(s.nqp)
    weights[1] = weights[end] = 1
    copyto!(s.weights, weights)

    # The first sector has Pfaffian 1 before exchanging sites 0 and 5,
    # and 0 afterwards. The last sector has a nearly dependent column.
    sites = [1, 2, 3, 10, 11, 12]
    B = zeros(12, 12)
    for (i, j) in ((1, 2), (3, 10), (11, 12))
        B[i,j] = 1
        B[j,i] = -1
    end
    gap = 2.0^-16
    A = zeros(12, 12)
    A[sites[1:5], sites[1:5]] = [0 1 2 3 4; 0 0 5 6 7; 0 0 0 8 9; 0 0 0 0 10; 0 0 0 0 0]
    D = A - transpose(A)
    A[:,12] = D[:,1] + D[:,2] - D[:,3]
    A[11,12] += gap
    A[6,[2,3,10,11,7]] = [2, 1, 0, 1, 1]
    A[[2,3,10,11],7] = [3, 0, 1, -1]
    A = A - transpose(A)
    slater = repeat(-B, 1, 1, s.nqp)
    slater[:,:,end] = -A
    copyto!(s.slater, slater)
    gpu_wavefunctions!(s)
    o = gpu_observables_workspace(s, data)
    gpu_observables!(s, o)

    # Pfaffian expansion on sites and on [6, 2, 3, 10, 11, 7] gives
    # (1*8 - 2*6 + 3*5)*gap and -28 respectively.
    @test only(Array(s.overlaps)) ≈ 1 + 11gap atol=1e-13 rtol=0
    @test Array(o.values)[2] ≈ -28 / (1 + 11gap) atol=3e-8 rtol=0
    @test all(Array(o.valid))
    V = Array(o.inverse)[1,:,:,end]
    @test V == -transpose(V)
    @test maximum(abs, V * A[sites,sites] - I) < 1e-8

    # Exercise both the standalone and cached paths for the SR derivatives.
    sr = GPU.CUDASR(s, data)
    GPU.derivatives!(s, sr)
    @test Array(GPU.factor_view(sr.inverse))[:,:,1] == V
    direct = Array(sr.derivatives)
    GPU.derivatives!(s, sr, o)
    @test Array(sr.derivatives) ≈ direct atol=1e-12 rtol=1e-12
end

@testset "Pivoted inverses from the stored Pfaffian factors" begin
    rng = MersenneTwister(4873)
    for n in (2, 4, 6, 16, 30, 62)
        ne, ns, batch = n ÷ 2, n, 3
        # Dense, permuted pairs (zero odd pivots), and exactly singular.
        dense = randn(rng, n, n)
        pairs = zeros(n, n)
        for i in 1:2:n
            pairs[i,i+1] = i
        end
        p = randperm(rng, n)
        a = (dense - dense', (pairs - pairs')[p,p])
        slater = zeros(2ns, 2ns, 3)
        sites = [1:ne; ns+1:ns+ne]
        for q in 1:2
            slater[sites,sites,q] = -a[q]
        end
        cfg = Int32.(stack([randperm(rng, ne); randperm(rng, ne)] for _ in 1:batch) .- 1)
        cache = CUDA.fill(NaN, batch, n, n, 3)
        valid = CUDA.zeros(Bool, 3, batch)
        pf = CUDA.zeros(Float64, 3, batch)
        factors = CUDA.fill(NaN, batch, n, n)
        pivots = CUDA.zeros(Int32, batch, n)
        @cuda threads=32 fastmath=false GPU.inverse_cache_kernel!(
            GPU.cache_view(cache), pf, valid, CuArray(cfg), CuArray(slater),
            GPU.factor_view(factors), GPU.pivot_view(pivots), CUDA.zeros(Float64, batch),
            ns, ne, 3, batch)
        @test Array(valid) == repeat([true, true, false], 1, batch)
        inverses = Array(cache)
        for b in 1:batch, q in 1:2
            order = [cfg[1:ne,b] .+ 1; cfg[ne+1:end,b] .+ (1 + ne)]
            V = inverses[b,:,:,q]
            @test V == -transpose(V)
            @test maximum(abs, a[q][order,order] * V - I) < 1e-10
        end
    end
end
