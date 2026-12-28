using CUDA, LinearAlgebra, MVMCExpertModeParsers, MVMCOptimizers, Random, Test
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)

function exchange_example(n, gap)
    input = n == 6 ? "examples/inputs/hubbard_chain_real" : "benchmark/cuda/inputs/hubbard_chain_L128"
    path = joinpath(@__DIR__, "..", "..", input, "namelist.def")
    data, _ = GPU.prepared_gpu_data(path; seed=79)
    empty!(data.transfer_terms)
    empty!(data.coulomb_intra_terms)
    empty!(data.green_one_terms)
    empty!(data.green_two_ex_terms)
    data.green_two_terms = [MVMCExpertModeParsers.GreenTwoTerm(n-1, 0, 0, n-1, :up, :up, :down, :down)]
    s = gpu_state(data; configurations=reshape(Int32.(0:n-1), n, 1))
    fill!(s.parameters, 0)
    weights = zeros(s.nqp)
    weights[1] = weights[end] = 1
    copyto!(s.weights, weights)

    # The first sector has Pfaffian 1 before exchanging sites 0 and n-1,
    # and 0 afterwards. The last sector has a nearly dependent column.
    occupied = [1:n÷2; n+n÷2+1:2n]
    sites = [occupied[1:3]; occupied[end-2:end]]
    B = zeros(2n, 2n)
    for i in 1:2:n
        B[occupied[i],occupied[i+1]] = 1
        B[occupied[i+1],occupied[i]] = -1
    end
    A = zeros(2n, 2n)
    # Inserting independent pairs between the six active labels
    # multiplies both Pfaffians by one.
    for i in 4:2:n-3
        A[occupied[i],occupied[i+1]] = 1
    end
    A[sites[1:5], sites[1:5]] = [0 1 2 3 4; 0 0 5 6 7; 0 0 0 8 9; 0 0 0 0 10; 0 0 0 0 0]
    D = A - transpose(A)
    A[:,2n] = D[:,1] + D[:,2] - D[:,3]
    A[2n-1,2n] += gap
    A[n,[sites[2:5]; n+1]] = [2, 1, 0, 1, 1]
    A[sites[2:5],n+1] = [3, 0, 1, -1]
    A = A - transpose(A)
    slater = repeat(-B, 1, 1, s.nqp)
    slater[:,:,end] = -A
    copyto!(s.slater, slater)
    gpu_wavefunctions!(s)
    return (; data, s, sites, A, slater)
end

@testset "Two-electron exchange near a node of one projected sector" begin
    gap = 2.0^-16
    (; data, s, sites, A, slater) = exchange_example(6, gap)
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

    # Move closer to the same node, with a nonzero Pfaffian on each
    # side. Changing the overall scale cannot change a Green function.
    base = A[11,12] - gap
    for offset in (2.0^-24, -2.0^-28), scale in (2.0^-20, 1.0, 2.0^20)
        A[11,12] = base + offset
        A[12,11] = -A[11,12]
        slater[:,:,end] = -A
        copyto!(s.slater, scale .* slater)
        gpu_wavefunctions!(s)
        gpu_observables!(s, o)
        @test Array(o.pfaffians)[end,1] != 0
        @test Array(o.valid)[1,1]
        @test !Array(o.valid)[end,1]
        @test Array(o.values)[2] ≈ -28 / (1 + 11offset) atol=1e-11 rtol=0
        @test vec(Array(s.configurations)) == Int32.(0:5)
        # Deleting labels 5 and 6 leaves a four-by-four minor with
        # Pfaffian 11*scale², even though this sector is nonsingular.
        GPU.derivatives!(s, sr, o)
        row = 11 + 11*12 + (s.nqp-1)*12^2
        @test scale * Array(sr.sensitivity)[row,1] ≈ -11 / (1 + 11offset) atol=1e-11 rtol=0
    end
end

@testset "Exchange after compact, full and cooperative transforms" begin
    n = 128
    (; data, s, A, slater) = exchange_example(n, 0.0)
    base = A[2n-1,2n]
    cache = GPU.GPUSamplingCache(s)
    for (mode, compact) in (("batched", true), ("batched", false), ("cooperative", false))
        o = withenv("JULIA_MVMC_GPU_INVERSE"=>mode) do
            GPU.CUDAObservables(s, data; compact_transform=compact)
        end
        @test (o.compact !== nothing) == compact
        for gap in (2.0^-16, 2.0^-24, -2.0^-28, 0.0)
            slater[2n-1,2n,end] = -(base + gap)
            slater[2n,2n-1,end] = base + gap
            copyto!(s.slater, slater)
            gpu_wavefunctions!(s)
            gpu_observables!(s, o)
            @test only(Array(s.overlaps)) ≈ 1 + 11gap atol=1e-13 rtol=0
            @test Array(o.valid)[1,1]
            @test Array(o.valid)[end,1] == (gap == 2.0^-16)
            tol = gap == 2.0^-16 ? 3e-8 : 1e-11
            @test Array(o.values)[2] ≈ -28 / (1 + 11gap) atol=tol rtol=0
            if mode == "batched" && gap == 2.0^-24
                GPU.refresh_sampling_state!(s, cache)
                flags = Array(cache.valid)
                @test flags[1,1] && !flags[end,1]
                gpu_observables!(s, o; sampling_cache=cache)
                @test !Array(o.valid)[end,1]
                @test Array(cache.valid) == flags
                @test Array(o.values)[2] ≈ -28 / (1 + 11gap) atol=tol rtol=0
            end
            @test vec(Array(s.configurations)) == Int32.(0:n-1)
        end
    end
end

@testset "Cached hop out of a nearly singular projection sector" begin
    for n in (6, 128)
        (; s) = exchange_example(n, 0.0)
        # Moving label 1 from 0 to n-1 changes the two contributing
        # Pfaffians from (1, 0) to (0, -78). Thus P(accept) = 1/4.
        # The zero in the second sector rounds to about 1.7e-14.
        weights = Array(s.weights)
        weights[end] = -1/156
        copyto!(s.weights, weights)
        config = reshape(Int32.(0:n-1), n, 1)
        variants = n == 6 ? (:fresh, :cached) : (:fresh, :cached, :delayed, :lu, :paired)
        for variant in variants
            cache = variant == :fresh ? nothing : GPU.GPUSamplingCache(s; delayed=variant == :delayed)
            work = variant == :lu ? GPU.BatchedSamplingInverse(s) :
                   variant == :paired ? GPU.PairedSamplingInverse(s) : nothing
            for (draw, accepted) in ((0x20000000, true), (0x50000000, false))
                copyto!(s.configurations, config)
                if cache === nothing
                    gpu_wavefunctions!(s)
                elseif work === nothing
                    GPU.refresh_sampling_state!(s, cache)
                else
                    GPU.refresh_sampling_state!(s, cache, work)
                end
                if cache !== nothing
                    @test !Array(cache.valid)[end,1]
                end
                tape = CuArray(reshape(UInt32[0, 0, n-1, 0, draw], 5, 1, 1))
                gpu_sample!(s; steps=1, tape, cache)
                @test only(Array(s.accepted)) == accepted
                expected = copy(config)
                accepted && (expected[1] = n-1)
                @test Array(s.configurations) == expected
                @test only(Array(s.overlaps)) ≈ (accepted ? 0.5 : 1.0) atol=1e-13 rtol=0
            end
        end
    end
end

@testset "An accepted hop can move just one sector close to a node" begin
    for n in (6, 128)
        gap = 2.0^-28
        (; s, slater) = exchange_example(n, gap)
        # Start with every sector invertible. Returning label 1 to site
        # zero leaves the first Pfaffian at one, the last at 11*gap.
        slater[n,2,1:end-1] .= -0.5
        slater[2,n,1:end-1] .= 0.5
        copyto!(s.slater, slater)
        weights = Array(s.weights)
        weights[end] = -1/156
        copyto!(s.weights, weights)
        cfg = reshape(Int32.(0:n-1), n, 1)
        cfg[1] = n-1
        copyto!(s.configurations, cfg)
        cache = GPU.GPUSamplingCache(s; delayed=n == 128)
        GPU.refresh_sampling_state!(s, cache)
        @test all(Array(cache.valid))
        gpu_sample!(s; steps=1, tape=CUDA.zeros(UInt32,5,1,1), cache)
        @test only(Array(s.accepted)) == 1
        @test vec(Array(s.configurations)) == Int32.(0:n-1)
        @test only(Array(cache.accepted_since_refactor)) == 0
        @test Array(cache.valid)[1,1] && !Array(cache.valid)[end,1]
        @test only(Array(s.overlaps)) ≈ 1 - 11gap/156 atol=1e-13 rtol=0
    end
end

@testset "Mixed walkers at the inverse condition threshold" begin
    # A final weak pair beyond the first 128 rows exercises the second
    # pass of the GPU reduction. Each walker occupies disjoint sites.
    n, batch, nq = 130, 3, 3
    ns, ne = n*batch, n÷2
    cfg = reshape(Int32.(0:ns-1), n, batch)
    slater = zeros(2ns, 2ns, nq)
    inverse = zeros(n, n, nq, batch)
    flags = fill(true, nq, batch)
    flags[1,1] = false  # A failed factorization must stay invalid.
    expected = copy(flags)
    for b in 1:batch, q in 1:nq
        sites = cfg[:,b] .+ [ones(Int,ne); fill(ns+1,ne)]
        scale = (2.0^-300, 1.0, 2.0^300)[q]
        exponent = (25, 26, 27)[mod1(b+q-1,3)]
        expected[q,b] &= exponent <= 26
        for i in 1:2:n
            j = i+1
            x = i == n-1 ? scale * 2.0^(-exponent) : scale
            slater[sites[i],sites[j],q] = -x
            slater[sites[j],sites[i],q] = x
            inverse[i,j,q,b] = -inv(x)
            inverse[j,i,q,b] = inv(x)
        end
    end
    s = (; configurations=CuArray(cfg), slater=CuArray(slater), nsite=ns, nelec=ne, nqp=nq)
    packed = CuArray(reshape(permutedims(inverse, (1,2,4,3)), n, n, :))
    strided = GPU.cache_view(CuArray(permutedims(inverse, (4,1,2,3))))
    for layout in (CuArray(inverse), packed, strided)
        valid = CuArray(flags)
        GPU.check_inverse_cache!(s, valid, layout)
        @test Array(valid) == expected
    end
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
