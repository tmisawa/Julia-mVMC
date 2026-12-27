using Test
using MVMCOptimizers

@testset "Lanczos guide normalization below machine epsilon" begin
    root = joinpath(@__DIR__, "reference", "hubbard_chain_real", "physcal_ref")
    mktempdir() do dir
        input = joinpath(dir, "inputs")
        cp(joinpath(root, "inputs"), input)
        list = joinpath(input, "namelist.def")
        write(list, replace(read(list, String), r"(?m)^ *(One|Two)BodyG.*\n" => ""))
        params = joinpath(input, "modpara.def")
        text = replace(read(params, String), r"NLanczosMode +2" => "NLanczosMode 1",
            r"NVMCSample +100" => "NVMCSample 256")
        opt_para = joinpath(root, "zqp_opt.dat")
        row(path, tag) = parse.(Float64, split(read(joinpath(path, "zvo_$(tag)_001.dat"), String)))
        # Both floors exceed the signed overlap on every sample. Increasing
        # the floor rescales all weights together and leaves the averages fixed.
        for guide in (10, 1e20)
            write(params, text, "\nDLanczosGuideEps $guide\nNLanczosSupportMode 1\n")
            output_dir = joinpath(dir, string(guide))
            run_phys_cal_from_namelist(list; mode=:real, opt_para, output_dir)
            stats = row(output_dir, "nzguide")
            @test stats[2:3] == [256, 256]
            if guide > 10
                @test 0 < stats[6] < eps()
            end
            @test first(row(output_dir, "ls_qqqq")) ≈ 1
            @test first(row(output_dir, "out")) ≈ -3.66390957608554 atol=1e-10
            check_c = haskey(ENV, "MVMC_150_BIN")
            check_c && run_mvmc_150(list; opt_para)
            for tag in ("out", "ls_qqqq", "ls_out")
                values = row(output_dir, tag)
                @test values ≈ row(joinpath(dir, "10"), tag) atol=1e-8
                if check_c
                    @test values ≈ row(joinpath(input, "output"), tag) atol=1e-8
                end
            end
        end
    end
end

@testset "mVMC 1.5.0 guide and sampler component repair" begin
    reference = joinpath(@__DIR__, "reference")
    oracle = joinpath(reference, "mvmc150", "ls1")
    for (kind, model) in (("guide", "hubbard_chain_real"), ("repair", "kondo_chain_real"))
        @testset "$kind" begin
            root = joinpath(reference, model, "physcal_ref")
            mktempdir() do dir
                input = joinpath(dir, "inputs")
                cp(joinpath(root, "inputs"), input)
                list = joinpath(input, "namelist.def")
                write(list, replace(read(list, String), r"(?m)^ *(One|Two)BodyG.*\n" => ""))
                para = joinpath(input, "modpara.def")
                text =
                    replace(read(para, String), r"NLanczosMode +[02]" => "NLanczosMode 1")
                tags = ["out", "ls_out", "ls_qqqq", "ls_support"]
                if kind == "guide"
                    text =
                        replace(text, r"NVMCSample +100" => "NVMCSample 256") *
                        "DLanczosGuideEps 0.98\n"
                    push!(tags, "nzguide")
                end
                write(para, text)
                output_dir = joinpath(dir, "native")
                opt_para = joinpath(root, "zqp_opt.dat")
                dump = joinpath(dir, "native.samples")
                reference_dump = joinpath(dir, "c.samples")
                withenv(
                    "MVMC_LANCZOS_ORACLE_DUMP" => (kind == "guide" ? dump : "0"),
                    "MVMC_SAMPLER_REPAIR"=>nothing,
                    "MVMC_SAMPLER_DRIFT_LOG"=>nothing,
                ) do
                    run_phys_cal_from_namelist(list; mode = :real, opt_para, output_dir)
                    if haskey(ENV, "MVMC_150_BIN")
                        withenv("MVMC_LANCZOS_ORACLE_DUMP" => reference_dump) do
                            run_mvmc_150(list; opt_para)
                        end
                    end
                end
                if kind == "guide"
                    rows = split.(readlines(dump))
                    @test all(row -> row[end-3] == "guide", rows)
                    @test any(row -> row[end] == "1", rows)
                    if haskey(ENV, "MVMC_150_BIN")
                        expected = split.(readlines(reference_dump))
                        @test length(rows) == length(expected)
                        for (row, ref) in zip(rows, expected)
                            @test row[end] == ref[end]
                            @test parse.(Float64, row[end-2:end-1]) ≈ parse.(Float64, ref[end-2:end-1]) atol=1e-10
                        end
                    end
                else
                    @test !isfile(dump)
                end
                for tag in tags
                    function row(path)
                        parse.(Float64, split(last(readlines(path))))
                    end
                    ref = row(joinpath(oracle, "$(kind)_$tag.dat"))
                    file = "zvo_$(tag)_001.dat"
                    got = row(joinpath(output_dir, file))
                    @test length(got) == length(ref)
                    function compare_row(values)
                        if kind == "repair" && tag == "ls_out"
                            # In this Kondo fixture the discriminant cancels.
                            # Perturbing the C moments by one ulp changes the
                            # variance by ~5e-6 and alpha by ~2.4e-6.
                            @test values[1] ≈ ref[1] atol = 2e-8
                            @test values[2] ≈ ref[2] atol = 7e-6
                            @test values[3] ≈ ref[3] atol = 3.5e-6
                        elseif kind == "repair" && tag == "ls_qqqq"
                            @test all(isapprox.(values, ref; rtol = 1e-12))
                        else
                            @test all(isapprox.(values, ref; atol = 1e-8, rtol = 1e-9, nans = true))
                        end
                    end
                    compare_row(got)
                    if haskey(ENV, "MVMC_150_BIN")
                        compare_row(row(joinpath(input, "output", file)))
                    end
                end
                if kind == "repair"
                    drift = readlines(joinpath(output_dir, "sampler_drift_r0000.dat"))
                    ref = readlines(joinpath(oracle, "repair_drift.dat"))
                    @test drift[1:4] == ref[1:4]
                    @test drift[6:end] == ref[6:end]
                    @test split(drift[5])[1:4] == split(ref[5])[1:4]
                    @test split(drift[5])[6:end] == split(ref[5])[6:end]
                    @test parse(Float64, split(drift[5])[5]) < 1e-10
                end
            end
        end
    end
    @test MVMCOptimizers.log_accept(0.0, 1e300, 0.0, 0.9)
    @test MVMCOptimizers.log_accept(0.0, -1e300, 0.0, 0.0)
    @test !MVMCOptimizers.log_accept(0.0, -Inf, 0.0, 0.0)
    @test !MVMCOptimizers.log_accept(Inf, 1.0, 0.0, 0.0)
    @test !MVMCOptimizers.log_accept(0.0, -2.0, 0.0, 0.9)
end
