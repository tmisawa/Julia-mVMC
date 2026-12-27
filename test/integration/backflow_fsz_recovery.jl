@testset "General BackFlow rank-selected recovery" begin
    M = MVMCOptimizers
    ctx = M.serial_context()
    pf = "MVMC_BF_FSZ_PF_UPDATE_INJECT_"
    inv = "MVMC_BF_FSZ_INV_UPDATE_INJECT_"
    for code in -1:6, selected in (nothing, "-1", "0", "1")
        withenv(pf*"STATUS"=>" $code.extra", inv*"STAGE"=>" $code.extra",
                pf*"RANK"=>selected, inv*"RANK"=>selected) do
            opts = M.bf_fsz_check_options(ctx)
            @test (opts !== nothing && opts.force_pf) == (1 <= code <= 3 && selected != "1")
            @test (opts !== nothing && opts.force_sample_pf) == (1 <= code <= 3 && selected != "1")
            @test (opts !== nothing && opts.force_inverse) == (1 <= code <= 5 && selected != "1")
        end
    end
    withenv(inv*"RANK"=>"1", "MVMC_BF_FSZ_INV_UPDATE_FORCE_FALLBACK"=>"1",
            pf*"RANK"=>"1", "MVMC_BF_FSZ_PF_UPDATE_FORCE_FALLBACK"=>"1") do
        opts = M.bf_fsz_check_options(ctx)
        @test opts.force_pf && opts.force_sample_pf && !opts.force_inverse
    end
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 32"))
        values = parse.(Float64, split(read(initial, String)))
        for i in 100:3:length(values)
            values[i] = sin(i*i)
            values[i+1] = cos(3i*i)
        end
        write(initial, join(values, " ")*"\n")
        function probe(status, stage; check=false)
            output_dir = joinpath(dir, "run-$status-$stage-$check")
            withenv(pf*"STATUS"=>string(status), inv*"STAGE"=>string(stage),
                    "MVMC_BF_FSZ_PF_UPDATE_CHECK"=>(check ? "1" : "0"),
                    "MVMC_BF_FSZ_INV_UPDATE_CHECK"=>(check ? "1" : "0"),
                    "MVMC_C_TIMER"=>"1", "MVMC_BF_PROFILE"=>"1") do
                @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
                lines = readlines(joinpath(output_dir, "zvo_CalcTimer.dat"))
                record(name) = only(filter(s -> occursin("BF-FSZ $name", s), lines))
                function counts(name)
                    return [parse(Int, m[1]) for m in eachmatch(r":(\d+)", record(name))]
                end
                sample, green = counts("sample Pfaffian paths"), counts("green Pfaffian paths")
                inverse = counts("accepted inverse paths")
                @test counts("sample Slater commits") == inverse[1:3]
                sm = counts("sample full materialize")
                gm = counts("green full materialize")
                @test all(0 .<= sm .<= [sample[2], sample[3], inverse[3], check ? inverse[1] : 0])
                @test all(0 .<= gm .<= [green[2], green[3], 0])
                checks = [parse(Float64, m[1]) for m in eachmatch(r":(\S+)", record("inverse checks"))]
                @test length(checks) == 3 && all(x -> isfinite(x) && x >= 0, checks)
                if status > 0
                    @test iszero(sample[1]) && iszero(green[1])
                    @test min(sample[3], green[3]) > 0
                    @test sm[2] + gm[2] > 0
                    @test stage == 0 ? inverse[1] > 0 : inverse[1] == 0 && sm[3] > 0
                    @test !check || sm[4] == inverse[1]
                elseif stage > 0
                    @test sample[1] > 0 && iszero(inverse[1]) && inverse[3] > 0
                    @test sm[3] > 0
                else
                    @test min(sample[1], green[1], inverse[1]) > 0
                    @test checks[1] > 0
                end
                numbers(path) = parse.(Float64, split(read(joinpath(path, "zvo_out_001.dat"), String)))
                result = numbers(output_dir)
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    @test result ≈ numbers(joinpath(input, "output")) atol=1e-9 rtol=0
                end
                return result
            end
        end
        baseline = probe(0, 0)
        for status in 1:3
            @test probe(status, 0) ≈ baseline atol=1e-9 rtol=0
        end
        for stage in 1:5
            @test probe(0, stage) ≈ baseline atol=1e-9 rtol=0
        end
        @test probe(2, 0; check=true) ≈ baseline atol=1e-9 rtol=0
        @test probe(2, 2) ≈ baseline atol=1e-9 rtol=0
    end
end
