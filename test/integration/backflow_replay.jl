@testset "BackFlow measurement replay and stored log weights" begin
    for name in ("real", "cmp")
        mktempdir() do dir
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 16"),
                  "\nreweight 1\n")
            labels = joinpath(dir, "labels.dat")
            function solve(tag; record=nothing, replay=nothing, shift=nothing, canonical="0")
                output_dir = joinpath(dir, tag)
                dump = joinpath(dir, tag*".dat")
                withenv("MVMC_BF_TEST_RECORD_CONFIG"=>record, "MVMC_BF_TEST_REPLAY_CONFIG"=>replay,
                        "MVMC_BF_TEST_STORED_WEIGHT_SHIFT"=>shift, "MVMC_BF_TEST_WEIGHT_DUMP"=>dump,
                        "MVMC_BF_FORCE_CANONICAL_NONFSZ"=>canonical) do
                    run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                end
                result = parse.(Float64, split(read(joinpath(output_dir, "zvo_out_001.dat"), String)))
                rows = [parse.(Float64, split(line)) for line in eachline(dump*".rank0000")]
                return result, rows
            end
            reference, rows = solve("record"; record=labels, canonical="1")
            @test length(rows) == 16
            @test all(row -> row[5] ≈ 1, rows)
            saved = readlines(labels)
            @test saved[1] == "16 6"
            @test length(saved) == 17
            shifted, weights = solve("shift"; shift=string(log(4)))
            @test length(weights) == 16
            for (i, row) in enumerate(weights)
                sample, stored, direct, proj, w, e = row
                @test sample == i-1
                @test w ≈ (isodd(i) ? 0.25 : 1.0)
                @test w ≈ exp(2(direct + proj)-stored)
            end
            @test shifted[1] ≈ sum(r -> r[5]*r[6], weights) / sum(r -> r[5], weights)
            write(params, replace(read(params, String), r"RndSeed +\d+"=>"RndSeed 1731"))
            for canonical in ("0", "1")
                replay, fresh = solve("replay"*canonical; replay=labels, shift="2", canonical)
                @test replay ≈ reference atol=2e-10
                @test all(row -> row[5] ≈ 1, fresh)
                @test last.(fresh) ≈ last.(rows) atol=2e-10
            end
            @test_throws ErrorException solve("both"; record=labels, replay=labels)
            @test_throws ErrorException solve("invalid"; shift="NaN")
            @test_throws ErrorException solve("missing"; replay=labels*".missing")
            for (i, invalid) in enumerate(("16 4", "16 6.0", "16 6\n0 0 0", "16 6\n-1 0 1",
                                            "16 6\n2147483648 1 2", "16 6\n3 1 2 3 4 5 7"))
                write(labels, invalid, "\n", join(saved[2:end], "\n"))
                @test_throws ErrorException solve("malformed$i"; replay=labels)
            end
            for bad in ("0 0 2 3 4 5", "0 1 2 3 4 6", "0 1 2 -1 4 5")
                write(labels, "16 6\n", bad, "\n", join(saved[3:end], "\n"))
                @test_throws ErrorException solve("bad"; replay=labels)
            end
        end
    end
end
