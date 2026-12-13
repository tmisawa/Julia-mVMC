using Test
using MVMCOptimizers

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
