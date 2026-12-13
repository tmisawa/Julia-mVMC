using Test, MVMCOptimizers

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
