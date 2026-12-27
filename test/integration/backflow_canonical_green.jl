@testset "Canonical BackFlow Green evaluation for $name" for name in ("real", "mom")
    M = MVMCOptimizers
    mktempdir() do dir
        (; list, input, initial, mode) = prepare_backflow(dir, name, 1)
        file = joinpath(input, "modpara.def")
        write(file, replace(read(file, String), "NVMCSample 256"=>"NVMCSample 32"))
        data = MVMCExpertModeParsers.parse_expert_mode_files(list)
        M.read_opt_para_file!(data, initial)
        MVMCExpertModeParsers.init_qp_weight!(data)
        L = data.modpara.nsite
        nq = length(data.qp_weights.qp_full_weight)
        target = name == "real" ? "real" : "complex"
        function setup(fail; zero=nothing, path=:canonical)
            withenv("MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE"=>fail,
                    "MVMC_BF_CANONICAL_PF_INJECT_ZERO"=>zero) do
                slater_matrix = (; slater_elm=zeros(ComplexF64, nq*(2L)^2))
                state = (; slater_matrix, electron_config=(; counter=zeros(Int, 6)))
                return M.GrandCanonicalCache(UInt64, data, state; bf_path=path)
            end
        end
        @test setup(target*"1"; path=:legacy).backflow.green_check === nothing
        @test setup(target*"1x").backflow.green_check === nothing
        # Occupy sites 0, 1 and 2 for both spins. Projectors and a Pauli
        # zero need no factorization, even when the next rebuild must fail.
        mask = UInt64(0x1c7)
        onebody = (4, -1)
        twobody = (4, -1, 10, -7)
        reduced = (4, -1, 2, -2)
        amplitude = (1.0+0im, 0.0)
        for (order, ops) in ((1, onebody), (2, twobody))
            cache = setup(target*string(order))
            green(o) = M.gc_green(cache, mask, amplitude, o, :energy, 3)
            @test green((1, -1)) == 1
            @test green((4, -4)) == 0
            @test green((2, -1)) == 0
            @test_throws "status=3 term=3" green(ops)
            if order == 1
                @test_throws "two-body" green(reduced)
                @test isfinite(green(twobody))
            else
                @test green(reduced) == green(onebody)
            end
        end
        probe = setup("complex2")
        @test_throws "observable Green function" M.gc_green(
            probe, mask, amplitude, twobody, :observable, 0,
        )
        checked = setup(nothing; zero="0")
        next, _ = M.fock_apply(mask, onebody)
        before = M.gc_amplitude!(checked, next)
        result = M.gc_green(checked, mask, amplitude, onebody, :energy, 0)
        @test isfinite(result)
        @test M.gc_amplitude!(checked, next) == before
        if nq == 1
            @test iszero(result)
        end

        withenv("MVMC_BF_FORCE_CANONICAL_NONFSZ"=>"1") do
            run_job(out) = run_phys_cal_from_namelist(list; mode, opt_para=initial,
                                                        output_dir=joinpath(dir, out))
            withenv("MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE"=>target*"1") do
                @test_throws "BackFlow canonical Green evaluation failed" run_job("fail")
                if haskey(ENV, "MVMC_150_BIN")
                    @test_throws ProcessFailedException run_mvmc_150(list; opt_para=initial)
                end
            end
            numbers(path) = parse.(Float64, split(read(joinpath(path, "zvo_out_001.dat"), String)))
            @test run_job("clean").status == 0
            withenv("MVMC_BF_CANONICAL_PF_INJECT_ZERO"=>"") do
                @test run_job("zero").status == 0
                values = numbers(joinpath(dir, "zero"))
                @test all(isfinite, values)
                @test values != numbers(joinpath(dir, "clean"))
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para=initial)
                    @test values ≈ numbers(joinpath(input, "output")) atol=1e-9 rtol=0
                end
            end
        end
    end
end
