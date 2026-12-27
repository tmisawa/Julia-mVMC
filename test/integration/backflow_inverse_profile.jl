@testset "General BackFlow inverse arithmetic and profile" begin
    M = MVMCOptimizers
    p = M.BFInverseProfile(gemm=true)
    x = ComplexF64[0.5im 1+im; 0.1 -1+im]
    y = ComplexF64[0.12 -0.7im; 1 2im]
    z = x*transpose(y)
    M.bf_check_gemm!(p, z, x, transpose(y))
    M.bf_check_gemm!(p, x+z, x, transpose(y), x)
    @test p.difference <= 1e-14
    @test_throws "inverse GEMM mismatch" M.bf_check_gemm!(p, z, x, y')
    @test_throws "inverse GEMM mismatch" M.bf_gemm_difference!(p, NaN, 1.0)
    withenv("MVMC_BF_FSZ_INV_GEMM_CHECK"=>"1", "MVMC_BF_PROFILE"=>nothing) do
        timer = M.profile_bf_timer(M.CTimer(true), (; bf_params=[]), M.serial_context())
        io = IOBuffer()
        M.write_bf_profile(io, timer.profile)
        report = String(take!(io))
        @test occursin("calls=0 scaled_max=0", report)
        @test !occursin("BF profile counters", report)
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
        function run_profile(gemm, detail, enabled)
            output_dir = joinpath(dir, "run-$gemm-$detail-$enabled")
            withenv("MVMC_BF_PROFILE"=>enabled, "MVMC_C_TIMER"=>"1",
                    "MVMC_BF_FSZ_INV_GEMM_CHECK"=>gemm,
                    "MVMC_BF_FSZ_INV_DETAIL_PROFILE"=>detail) do
                @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
            end
            report = read(joinpath(output_dir,"zvo_CalcTimer.dat"), String)
            @test occursin("BF profile counters", report) == (enabled == "1")
            check = match(r"BF-FSZ inverse GEMM checks +calls=(\d+) scaled_max=(\S+)", report)
            @test (check !== nothing) == (gemm == "1")
            if check !== nothing
                @test parse(Int, check[1]) > 0
                @test 0 <= parse(Float64, check[2]) <= 1e-11
            end
            stages = collect(eachmatch(r"BF-FSZ inverse detail component=(\S+) seconds_rank0=(\S+) seconds_max_rank=(\S+) share_rank0=(\S+)", report))
            @test length(stages) == (detail == "1" ? 9 : 0)
            if detail == "1"
                @test Tuple(m[1] for m in stages) == M.BF_INV_LABELS
                totals = match(r"total timer63_seconds_rank0=(\S+) classified_seconds_rank0=(\S+) unclassified_seconds_rank0=(\S+)", report)
                total, classified, remaining = parse.(Float64, totals.captures)
                @test total >= classified > 0
                @test total ≈ classified + remaining atol=2e-9
                @test sum(m -> parse(Float64, m[2]), stages) ≈ classified atol=6e-9
                for m in stages
                    t, hi, share = parse.(Float64, m.captures[2:4])
                    @test 0 <= t == hi
                    @test t ≈ total*share atol=3e-9 rtol=2e-9
                end
            end
            return read(joinpath(output_dir, "zvo_out_001.dat"))
        end
        ref = run_profile(nothing, nothing, nothing)
        @test run_profile("1", nothing, nothing) == ref
        @test run_profile(nothing, "1", nothing) == ref
        @test run_profile("1", "1", "1") == ref
    end
end
