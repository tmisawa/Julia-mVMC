using Test
using MVMCOptimizers
using MVMCExpertModeParsers
include("lanczos2_inputs.jl")

@testset "mVMC 1.5.0 Power-Lanczos step 2" begin
    reference = joinpath(@__DIR__, "reference")
    for name in (
        "hubbard_chain_real",
        "hubbard_chain_cmp",
        "hubbard_projected",
        "heisenberg_chain_real",
        "heisenberg_chain_cmp",
    )
        @testset "$name" begin
            mktempdir() do dir
                (; list, input, mode, opt_para) = prepare_lanczos2(dir, name)
                output_dir = joinpath(dir, "native")
                run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                @test !isfile(joinpath(output_dir, "zvo_ls_out_001.dat"))
                dirs = [output_dir]
                if haskey(ENV, "MVMC_150_BIN")
                    run_mvmc_150(list; opt_para)
                    push!(dirs, joinpath(input, "output"))
                end
                for kind in ("ls2_out", "ls2_moment", "ls_support")
                    oracle = joinpath(reference, "mvmc150", "ls2", "$(name)_$kind.dat")
                    expected = readlines(oracle)
                    for folder in dirs
                        actual = readlines(joinpath(folder, "zvo_$(kind)_001.dat"))
                        @test length(actual) == length(expected)
                        if kind == "ls2_moment"
                            shift(s) = parse(
                                Float64,
                                match(r"basis_shift=\s*(\S+)", s).captures[1],
                            )
                            @test shift(actual[1]) ≈ shift(expected[1]) atol=1e-10
                        else
                            @test actual[1:(end-1)] == expected[1:(end-1)]
                        end
                        @test parse.(Float64, split(last(actual))) ≈
                              parse.(Float64, split(last(expected))) atol=1e-9 rtol=1e-10
                    end
                end
            end
        end
    end
end

@testset "Lanczos support decisions" begin
    rows = ones(ComplexF64, 4, 64)
    @test first(MVMCOptimizers.lanczos_support(rows, 2)) == "pass"
    @test first(MVMCOptimizers.lanczos_support(rows[:, 1:31], 1)) == "inconclusive"
    rows[4, :] .= 2
    @test first(MVMCOptimizers.lanczos_support(rows, 1)) == "pass"
    @test first(MVMCOptimizers.lanczos_support(rows, 2)) == "mismatch"
    mktempdir() do dir
        file = joinpath(dir, "support.dat")
        p = MVMCExpertModeParsers.ModParaParameters(lanczos_step = 2)
        @test_throws ErrorException MVMCOptimizers.write_lanczos_support(file, rows, p)
        @test occursin("invalid-biased-estimator", read(file, String))
        p.lanczos_support_mode = 1
        @test_logs (:warn,) MVMCOptimizers.write_lanczos_support(file, rows, p)
        @test occursin("biased-diagnostic-only", read(file, String))
    end
end

@testset "Lanczos support weights and finite moments" begin
    M = MVMCOptimizers
    rows = ones(ComplexF64, 4, 64)
    # A zero weight carries no data even if the local powers are undefined.
    rows[:, 1] .= (0.0, NaN, Inf, NaN)
    rows[4, 2] = Inf
    @test first(M.lanczos_support(rows, 1)) == "pass"
    @test M.lanczos_support(rows, 1)[2] == 63
    @test_throws "sample 1" M.lanczos_support(rows, 2)
    rows[4, 2] = 1
    for w in (-1, Inf, NaN), n in (6, 64)
        rows[1, 4] = w
        @test_throws "weight at sample 3" M.lanczos_support(view(rows, :, 1:n), 1)
    end
    rows[:, 4] .= (1.0, 1e155, 1.0, 0.0)
    @test_throws "moment at sample 3" M.lanczos_support(rows, 1)
    rows[:, 4] .= (0x1p-500, 0x1p600, 0x1p600, 0x1p600)
    @test M.lanczos_support_terms(rows, 4, 2) == (0x1p100, 0x1p700, 0x1p100, 0x1p700)
    @test M.lanczos_support_terms(rows, 4, 1) == (0x1p100, 0x1p700, 0, 0)

    for w in (1e154, 1e-200)
        fill!(rows, 1)
        rows[1, :] .= w
        status, count, blocks, total, effective, fields = M.lanczos_support(rows, 2)
        @test (status, count, blocks) == ("invalid", 64, 8)
        @test total == effective == 0
        @test all(isnan, fields)
    end
    fill!(rows, 1)
    rows[3, 1:32] .= 1e170
    rows[3, 33:end] .= -1e170
    @test first(M.lanczos_support(rows, 1)) == "invalid"
    mktempdir() do dir
        p = MVMCExpertModeParsers.ModParaParameters(lanczos_step=1)
        file = joinpath(dir, "support")
        @test_throws "support invalid" M.write_lanczos_support(file, rows, p)
        @test occursin("result=invalid", readline(file))
        p.lanczos_support_mode = 1
        @test_logs (:warn, r"support invalid") M.write_lanczos_support(file, rows, p)
        @test occursin("quality=biased-diagnostic-only", readline(file))
    end
end
