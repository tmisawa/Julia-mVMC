@testset "Lanczos state snapshots" begin
    M = MVMCOptimizers
    for key in ("MVMC_LANCZOS2_STATE_CHECK", "MVMC_BF_LANCZOS_STATE_CHECK")
        for setting in (nothing, "", "0", "1", "check")
            withenv(key=>setting) do
                @test M.lanczos_check_enabled(key) == (setting in ("1", "check"))
            end
        end
    end
    for complex_mode in (false, true)
        slater = M.SlaterMatrixData(2, 4, 1, complex_mode)
        sample = M.lanczos2_state([0, 1], fill(-1, 8), zeros(Int, 8), Int[], slater, complex_mode)
        saved = M.capture_lanczos_state!(nothing, sample)
        @test isnothing(M.check_lanczos_state(saved, sample, 0))
        for name in (:idx, :cfg, :num, :pf, :inverse)
            sample[name][1] += 1
            @test_throws ErrorException M.check_lanczos_state(saved, sample, 0)
            @test M.capture_lanczos_state!(saved, sample) === saved
            @test isnothing(M.check_lanczos_state(saved, sample, 0))
        end
        sample.pf[2] = -0.0
        @test_throws ErrorException M.check_lanczos_state(saved, sample, 1)
    end
end

@testset "mVMC 1.5.0 Lanczos sample diagnostics" begin
    for (kind, suffix) in (("real", "nonfsz"), ("fsz", "fsz"), ("step2", "nonfsz"),
                           ("bf", "bf"), ("bf_fsz", "bf_fsz"))
        mktempdir() do dir
            if kind == "step2"
                (; input, list, mode, opt_para) = prepare_lanczos2(dir, "hubbard_chain_cmp")
            else
                if startswith(kind, "bf")
                    name = kind == "bf" ? "real" : "fsz"
                    (; input, list, mode, initial) = prepare_backflow(dir, name, 1)
                    opt_para = initial
                else
                    input = joinpath(dir, "inputs")
                    cp(joinpath(@__DIR__, "reference", "hubbard_chain_$kind", "inputs"), input)
                    list = joinpath(input, "namelist.def")
                    opt_para = joinpath(input, "initial.def")
                    mode = Symbol(kind)
                end
                params = joinpath(input, "modpara.def")
                write(params, replace(read(params, String),
                    r"NLanczosMode +0" => "NLanczosMode 1",
                    r"NVMCCalMode +0" => "NVMCCalMode 1",
                    r"NVMCSample +\d+" => "NVMCSample 256"))
            end
            filename = "lanczos_oracle_$suffix.dat"
            cd(dir) do
                withenv("MVMC_LANCZOS_ORACLE_DUMP" => "1",
                        "MVMC_LANCZOS2_STATE_CHECK" => "1",
                        "MVMC_BF_LANCZOS_STATE_CHECK" => "1") do
                    run_phys_cal_from_namelist(list; mode, opt_para, output_dir=joinpath(dir, "native"))
                    haskey(ENV, "MVMC_150_BIN") && run_mvmc_150(list; opt_para)
                end
            end
            rows = split.(readlines(joinpath(dir, filename)))
            @test !isempty(rows)
            @test all(r -> r[1] == "sample" && r[3] == "occ" &&
                           r[end-8] == (kind == "step2" ? "ls2power" : "lslq"), rows)
            if kind == "real"
                @test length(rows) == 256
                @test rows[1][1:15] == split("sample 0 occ 0 1 0 0 1 1 1 0 1 1 0 0")
                h = -3.929587490300414
                @test parse.(Float64, rows[1][17:end]) ≈ [1,0,h,0,h,0,13.51220984073299,0]
            end
            if haskey(ENV, "MVMC_150_BIN")
                expected = split.(readlines(joinpath(input, filename)))
                @test length(rows) == length(expected)
                for (row, ref) in zip(rows, expected)
                    @test row[1:end-8] == ref[1:end-8]
                    @test parse.(Float64, row[end-7:end]) ≈ parse.(Float64, ref[end-7:end]) atol=1e-9
                end
            end
        end
    end
end
