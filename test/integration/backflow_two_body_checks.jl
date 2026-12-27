@testset "General BackFlow two-body state and column checks" begin
    M = MVMCOptimizers
    @test M.bf_multi_coverage([1,3,5], [5,1], 6)
    for bad in ([1], [1,3], [1,1,5], [5,1], [1,5,7])
        @test !M.bf_multi_coverage(bad, [5,1], 6)
    end
    mktempdir() do dir
        (; input, list, initial, mode) = prepare_backflow(dir, "fsz", 1)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String), "NVMCSample 256"=>"NVMCSample 32"))
        path = joinpath(input, "greentwo.def")
        header = readlines(path)[1:5]
        rows = ["3 0 0 0 4 1 1 1", "3 0 0 0 1 1 1 1", "0 0 0 0 1 1 1 1"]
        header[2] = "NCisAjsCktAltDC 3"
        write(path, join(vcat(header, rows), "\n")*"\n")
        d = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(d, initial)
        MVMCExpertModeParsers.init_qp_weight!(d)
        L = d.modpara.nsite
        d.modpara.nelec = L÷2
        flags = ["MVMC_BF_FSZ_MULTI_MOVE_ROW_CHECK"=>"1", "MVMC_BF_FSZ_C2_BUFFER_CHECK"=>"1",
                 "MVMC_BF_FSZ_C2_STATE_CHECK"=>"1"]
        force = "MVMC_BF_FSZ_C2_FORCE_SECTOR_ZERO"
        function setup(zero, kfull)
            bf_checks = withenv(flags..., force=>zero) do
                M.bf_fsz_check_options(M.serial_context())
            end
            @test bf_checks.multi_move && bf_checks.c2_state && bf_checks.c2_buffer
            slater_matrix = (; slater_elm=zeros(ComplexF64, (2L)^2))
            state = (; slater_matrix, electron_config=(; counter=zeros(Int, 6)))
            return M.GrandCanonicalCache(UInt64, d, state; bf_path=:fsz, bf_checks, kfull)
        end
        mask = UInt64(0x1c7)
        ops = (4, -1, 11, -8)
        for kfull in (1, 32)
            cache = setup(nothing, kfull)
            check = cache.backflow.updates.check
            amp = M.gc_amplitude!(cache, mask)
            @test !iszero(first(amp))
            base = copy(cache.slater)
            @test_throws "overwrote" M.bf_check_column_buffer!(check, cache) do
                cache.slater[end] = 1
            end
            @test isequal(base, cache.slater)
            @test_throws "bad columns" M.bf_check_column_buffer!(check, cache) do
                error("bad columns")
            end
            @test isequal(base, cache.slater)
            g = M.gc_green(cache, mask, amp, ops)
            @test !iszero(g)
            @test check.probed_multi
            forced = setup("1", kfull)
            @test iszero(M.gc_green(forced, mask, amp, ops))
            @test iszero(M.gc_green(forced, mask, amp, (ops..., 2, -2)))
            @test M.gc_green(forced, mask, amp, (4,-1,8,-8)) ≈ M.gc_green(cache, mask, amp, (4,-1))
            @test M.gc_green(forced, mask, amp, (1,-1,8,-8)) == 1
        end
        function measure(zero)
            output_dir = joinpath(dir, "zero-$zero")
            withenv(flags..., force=>zero) do
                @test run_phys_cal_from_namelist(list; mode, opt_para=initial, output_dir).status == 0
                numbers(dir) = [parse.(Float64, split(line))[end-1:end] for line in
                    readlines(joinpath(dir, "zvo_cisajscktalt_001.dat")) if !isempty(strip(line))]
                result = numbers(output_dir)
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    @test result ≈ numbers(joinpath(input, "output")) atol=1e-9 rtol=0
                end
                return result
            end
        end
        normal, forced = measure("0"), measure("1")
        @test iszero(forced[1])
        @test normal[2:3] == forced[2:3]
    end
end
