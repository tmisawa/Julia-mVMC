using Test, MVMCOptimizers
using Random: MersenneTwister
using MVMCExpertModeParsers: ExpertModeData, ModParaParameters, QuantumProjectionWeights

@testset "GC proposal order and spin sector boundaries" begin
    pick = MVMCOptimizers.gc_pick
    function check_sector(mask, first, n, occupied)
        sites = [i for i in first:(first+n-1) if isodd(mask >> i) == occupied]
        @test [pick(mask, first, n, occupied, k) for k in 0:(length(sites)-1)] == sites
        @test_throws "Invalid grand canonical proposal" pick(mask, first, n, occupied, length(sites))
    end

    # Exhaust both spin sectors and their union, including empty/full masks.
    for mask in UInt64(0):UInt64(255), occupied in (false, true)
        for (first, n) in ((0, 4), (4, 4), (0, 8))
            check_sector(mask, first, n, occupied)
        end
    end
    # Include bits on both sides of a machine word boundary, and candidates
    # just outside a sector. Empty sites above the top BigInt bit are valid.
    for (T, width) in ((UInt64, 64), (UInt128, 128), (BigInt, 258))
        top = one(T) << (width-1)
        for mask in (zero(T), top, top | (one(T) << 63), top - one(T)), occupied in (false, true)
            for (first, n) in ((0, width), (1, width-2), (width÷2, width÷2))
                check_sector(mask, first, n, occupied)
            end
        end
    end
    @test_throws "Invalid grand canonical proposal" pick(UInt64(1), 0, 2, true, -1)
end

@testset "Multiword Fock masks" begin
    M = MVMCOptimizers
    for width in (130, 192, 258, 512, 1026)
        sites = [0, 1, 62, 63, 64, 65, 127, 128, width-1]
        mask = sum(big(1) << i for i in sites)
        before = deepcopy(mask)
        cfg = (; ele_num=zeros(Int, width), ele_idx=zeros(Int, width))
        M.gc_config!((; config=cfg), mask)
        @test cfg.ele_idx[1:length(sites)] == sites
        @test findall(!iszero, cfg.ele_num) == sites .+ 1
        @test all(M.fock_occupied(mask, i) == (i in sites) for i in 0:width+32)
        for full in (true, false)
            choices = filter(i -> (i in sites) == full, 63:width-1)
            @test [M.gc_pick(mask, 63, width-63, full, i-1) for i in eachindex(choices)] == choices
            @test_throws "Invalid grand canonical proposal" M.gc_pick(
                mask, 63, width-63, full, length(choices))
        end
        @test mask == before
    end
end

@testset "GC restarts warm up a replaced configuration" begin
    M = MVMCOptimizers
    data = ExpertModeData()
    data.modpara = ModParaParameters(nsite=2, nelec=1, grand_canonical=true,
        nsp_gauss_leg=1, gc_init_nelec=2, nvmc_warmup=9, nvmc_interval=1, nvmc_sample=12)
    data.qp_weights = QuantumProjectionWeights()
    data.qp_weights.qp_full_weight = ComplexF64[1]
    state = M.VMCOptimizationState(2, 1, 0, 0, 1, 1, true, false)
    A = ComplexF64[0 0 1 0; 0 0 0 1; -1 0 0 0; 0 -1 0 0]
    state.slater_matrix.slater_elm[1:16] .= vec(transpose(A))
    cache = M.GrandCanonicalCache(UInt, data, state)
    function sample(stored, visits=Dict{UInt,Float64}())
        rng = MersenneTwister(77)
        labels = [0, 3, -1, -1]
        mask, _ = M.gc_sample_chain!(visits, cache, rng, M.serial_context(), labels, stored)
        return mask, visits, rand(rng, UInt32)
    end
    withenv("MVMC_GC_STATE_DUMP" => nothing) do
        # The stored up-0, down-1 pair no longer has support. Redrawing
        # it must consume the same random stream as a fresh chain.
        @test sample(UInt(9)) == sample(nothing)
        mask, histogram, next = sample(nothing)
        stored_mask, columns, stored_next = sample(nothing, Pair{UInt,Float64}[])
        @test (stored_mask, stored_next) == (mask, next)
        @test length(columns) == data.modpara.nvmc_sample
        @test length(columns) > length(histogram)
        for (bits, count) in histogram
            @test sum(w for (config, w) in columns if config == bits) == count
        end
        # A supported state keeps the one-sweep burn-in between bins.
        restored = sample(UInt(5))
        data.modpara.nvmc_warmup = 1
        @test sample(UInt(5)) == restored
        @test sample(UInt(9)) == sample(nothing)
    end
end
