@testset "General BackFlow two-body profile and ordered reuse counts" begin
    M = MVMCOptimizers
    patterns = ("1111", "1112", "1121", "1122", "1123", "1212", "1211", "1213",
                "1221", "1231", "1222", "1223", "1232", "1233", "1234")
    for (id, pattern) in enumerate(patterns)
        i, j, k, l = Int.(collect(pattern))
        @test M.bf_c2_class((i, -j, k, -l)) == id
    end
    p = M.BFC2Profile(true)
    for _ in 1:3
        M.bf_c2_begin!(p, 2)
        M.bf_c2_record!(p, 2, (1,-2,3,-4))
        M.bf_c2_record!(p, 3, (3,-4,1,-2))
        M.bf_c2_record!(p, 4, (1,-2,3,-4))
    end
    @test p.census[1].invocations == p.census[1].calls == 0
    @test (p.census[2].invocations, p.census[2].calls, p.census[2].distinct) == (3,9,6)
    detail = "MVMC_BF_FSZ_C2_DETAIL_PROFILE"
    reuse = "MVMC_BF_FSZ_C2_REUSE_CENSUS"
    withenv(detail=>nothing, reuse=>"1", "MVMC_BF_PROFILE"=>nothing) do
        timer = M.profile_bf_timer(M.CTimer(true), (; bf_params=[1.0]), M.serial_context())
        @test timer.profile === nothing
    end
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 16"))
        path = joinpath(input, "greentwo.def")
        header = readlines(path)[1:5]
        ids = ("0 0","1 0","0 1","1 1")
        rows = [join(q, " ") for q in vec(collect(Iterators.product(ids, ids, ids, ids)))]
        append!(rows, copy(rows))
        header[2] = "NCisAjsCktAltDC $(length(rows))"
        write(path, join(vcat(header, rows), "\n")*"\n")
        function measure(flag, census)
            output_dir = joinpath(dir, "measure-$flag-$census")
            withenv(detail=>flag, reuse=>census, "MVMC_C_TIMER"=>"1", "MVMC_BF_PROFILE"=>nothing,
                    "MVMC_BF_FSZ_PF_UPDATE_KFULL"=>"1") do
                @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
                report = read(joinpath(output_dir,"zvo_CalcTimer.dat"), String)
                @test !occursin("BF profile counters", report)
                @test occursin("BF_FSZ_C2_DETAIL_PROFILE_BEGIN", report) == (flag == "1")
                if flag == "1"
                    @test occursin("BF_FSZ_C2_DETAIL_PROFILE_END", report)
                    @test occursin("reuse_census scope=measurement", report) == (census == "1")
                    entries = [line for line in split(report, '\n') if
                        startswith(line, "source=measurement ") && !occursin("seconds_rank0", line)]
                    @test length(entries) == 70
                    values = [parse(Int, m[1]) for m in eachmatch(
                        r"source=measurement class=\d+ calls=(\d+)", report)]
                    @test values == [length(unique(pattern)) == 1 ? 4*32 :
                                     length(unique(pattern)) == 2 ? 12*32 : 24*32 for pattern in patterns]
                    @test sum(values) == 16length(rows)
                    m = match(r"source=measurement outcome=evaluated calls=(\d+)", report)
                    evaluated = parse(Int, m[1])
                    @test 0 < evaluated <= last(values)
                    @test occursin("source=measurement path=direct_full calls=$evaluated\n", report)
                    @test occursin("at_or_above_k_full=$evaluated pass=0", report)
                    if census == "1"
                        @test occursin("scope=measurement invocations=16 true_calls=$evaluated " *
                            "unique_exact_ordered_moves=$(evaluated÷2) duplicate_true_calls=$(evaluated÷2) " *
                            "overflow_calls=0 reuse_ratio=2.000000000", report)
                        if haskey(ENV, "MVMC_150_BIN")
                            run_mvmc_150(list; opt_para=initial)
                            c = readlines(joinpath(input, "output", "zvo_CalcTimer.dat"))
                            @test entries == filter(l -> startswith(l, "source=measurement ") &&
                                                    !occursin("seconds_rank0", l), c)
                        end
                    end
                end
                return parse.(Float64, split(read(joinpath(output_dir, "zvo_cisajscktalt_001.dat"), String)))
            end
        end
        ref = measure(nothing, "1")
        @test measure("1", nothing) ≈ ref rtol=0 atol=1e-10
        @test measure("1", "1") ≈ ref rtol=0 atol=1e-10
    end
end

@testset "General BackFlow C2 census for Lanczos outer hops" begin
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 128",
                              r"NLanczosMode +0"=>"NLanczosMode 1"))
        output_dir = joinpath(dir, "profiled")
        withenv("MVMC_BF_FSZ_C2_DETAIL_PROFILE"=>"1", "MVMC_BF_FSZ_C2_REUSE_CENSUS"=>"1",
                "MVMC_BF_LANCZOS_STATE_CHECK"=>"1", "MVMC_C_TIMER"=>"1") do
            @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
            function invocations(path)
                report = read(joinpath(path, "zvo_CalcTimer.dat"), String)
                return Dict(m[1] => parse(Int,m[2]) for m in eachmatch(
                    r"reuse_census scope=(\S+) invocations=(\d+)", report))
            end
            counts = invocations(output_dir)
            @test counts["measurement"] == 128
            @test counts["hamiltonian"] > counts["measurement"]
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para=initial)
                @test counts == invocations(joinpath(input, "output"))
            end
        end
    end
end
