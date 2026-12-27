@testset "BackFlow N-body configuration oracle" begin
    M = MVMCOptimizers
    # A blocked creation leaves the already annihilated orbital empty.
    @test M.bf_nbody_target(UInt64(3), [(0, 0, 1, 0)], 4) == (UInt64(1), false)
    @test M.bf_nbody_target(big(3), [(0, 0, 0, 0)], 70) == (big(3), true)
    @test M.bf_nbody_target(big(3), [(0, 1, 1, 0)], 70) == ((big(1)<<70)+1, true)

    for name in ("cmp", "fsz")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256" => "NVMCSample 8",
                                  r"NDataQtySmp +1" => "NDataQtySmp 2"))
            path = joinpath(dir, "oracle.dat")
            solve(output_dir) = run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => path) do
                @test_throws ArgumentError solve(joinpath(dir, "no_terms"))
            end
            open(list, "a") do io
                println(io, "NBodyG ng.def\nNBodyInterAll ni.def")
            end
            spin = name == "fsz" ? 1 : 0
            write(joinpath(input, "ng.def"),
                  "=====\nNNBodyG 3\n=====\n=====\n=====\n1 0 0 1 $spin\n" *
                  "2 0 0 1 0 1 0 0 0\n3 0 0 1 $spin 2 0 2 0 3 1 3 1\n")
            write(joinpath(input, "ni.def"),
                  "=====\nNNBodyInterAll 1\n=====\n=====\n=====\n1 0 0 0 0 0.3 0\n")
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => "0") do
                @test solve(joinpath(dir, "plain")).status == 0
            end
            withenv("MVMC_BF_NBODY_ORACLE_DUMP" => path) do
                @test solve(joinpath(dir, "trace")).status == 0
            end
            for bin in ("001", "002"), table in ("out", "NBodyG")
                filename = "zvo_$(table)_$bin.dat"
                @test read(joinpath(dir, "plain", filename)) == read(joinpath(dir, "trace", filename))
            end
            # C reopens each bin with truncation. Include repeated samples.
            rows = split.(readlines(path))
            @test length(rows) == 32
            @test [parse(Int, r[2]) for r in rows] == repeat(0:7; inner = 4)
            @test [r[4] for r in rows] == repeat(["g", "g", "g", "h"], 8)
            @test all(r -> r[12] == "0" && parse(Float64, r[end-1]) == 0.3, rows[4:4:end])
            if haskey(ENV, "MVMC_150_BIN")
                ref = joinpath(dir, "c-oracle.dat")
                withenv("MVMC_BF_NBODY_ORACLE_DUMP" => ref) do
                    run_mvmc_150(list; opt_para=initial)
                end
                expected = split.(readlines(ref))
                @test length(expected) == length(rows)
                for (a, b) in zip(rows, expected)
                    pos = findfirst(==("base_psi"), a)
                    @test a[1:pos] == b[1:pos]
                    for k in pos+1:3:length(a)
                        @test parse.(Float64, a[k:k+1]) ≈ parse.(Float64, b[k:k+1]) atol=1e-10 rtol=1e-10
                    end
                end
            end
        end
    end
end
