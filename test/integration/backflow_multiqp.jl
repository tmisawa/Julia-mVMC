@testset "Canonical BackFlow multi-QP state and recovery" begin
    M = MVMCOptimizers
    # The labels may be in a different order from the Fock bits.
    chain = ([2, 0, 1, 2], [1, -1, 0, -1, 0, 1], [1, 0, 1, 0, 1, 1], nothing, [0, 0, 1, 1])
    scratch = (; labels=copy(chain[1]), positions=similar(chain[2]))
    @test M.bf_multiqp_state(scratch, chain, 0x35)
    @test !M.bf_multiqp_state(scratch, chain, 0x36)
    for (field, index) in ((1, 1), (2, 3), (3, 1), (5, 3))
        bad = deepcopy(chain)
        bad[field][index] += 1
        @test !M.bf_multiqp_state(scratch, bad, 0x35)
    end
    for (accepted, injected, failures) in ((0, 1, 0), (3, 1, 0), (1, 0, 0), (1, 1, 1))
        audit = (; checked=3, accepted, inject=true, injected, failures)
        @test_throws "state audit failed" M.bf_multiqp_report(devnull, audit, 2)
    end

    for name in ("mom", "real", "cmp", "fsz")
        mktempdir() do dir
            (; list, input, initial, mode) = prepare_backflow(dir, name, 1)
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 24"))
            function run_trial(check, inject)
                output_dir = joinpath(dir, "out-$check-$inject")
                log = output_dir * ".log"
                withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ" => (name == "real" ? "1" : nothing),
                        "MVMC_BF_MULTI_QP_STATE_CHECK" => check,
                        "MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE" => inject) do
                    result = open(log, "w") do io
                        redirect_stderr(io) do
                            run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir)
                        end
                    end
                    @test result.status == 0
                    numbers(path) = parse.(Float64, split(read(joinpath(path, "zvo_out_001.dat"), String)))
                    if inject == "1" && haskey(ENV, "MVMC_150_BIN")
                        run_mvmc_150(list; opt_para=initial)
                        @test numbers(output_dir) ≈ numbers(joinpath(input, "output")) atol=1e-9 rtol=0
                    end
                    report = filter(line -> startswith(line, "BF multi-QP"), readlines(log))
                    return numbers(output_dir), report
                end
            end
            ordinary, silent = run_trial("01", "0")
            injected, replay = run_trial(nothing, "1")
            @test isempty(silent)
            @test ordinary == injected
            if name in ("mom", "real")
                checked, log = run_trial("1", nothing)
                @test ordinary == checked
                @test only(replay) == replace(only(log), "injected:0" => "injected:1")
                counts = [parse(Int, m[1]) for m in eachmatch(r":(\d+)", only(replay))]
                @test counts[1] == counts[2]+counts[3]
                @test min(counts[2], counts[3]) > 0
                @test counts[4:5] == [1, 0]
            else
                @test isempty(replay)
            end
        end
    end
end
