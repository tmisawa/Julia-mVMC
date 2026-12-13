using Test
using MVMCOptimizers

@testset "Grand canonical SR dump" begin
    # Last parameter of step 1 from C 1.5.0. Always check a complex derivative
    # even when the external solver is unavailable.
    cases = (
        (
            "S1",
            :cmp,
            0,
            17,
            1,
            [
                0.003951403284462545,
                0.2157944126674405,
                -0.011307002960522599,
                0.06943244535185372,
                -0.009610760630811109,
            ],
        ),
        (
            "APBC_chain",
            :fsz,
            1,
            38,
            10,
            [
                -0.23697722972551683,
                0.14462102572381494,
                1.2893267157008679,
                -0.5007981343418915,
                0.4698321239014822,
            ],
        ),
    )
    for (name, mode, store, n, proj, last_row) in cases
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", name, "inputs"), input)
            list = joinpath(input, "namelist.def")
            para = joinpath(input, "modpara.def")
            write(
                para,
                replace(
                    read(para, String),
                    r"NVMCCalMode +1" => "NVMCCalMode 0",
                    r"NSROptItrStep +\d+" => "NSROptItrStep 2",
                    r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                    r"DSROptStepDt +[^\n]+" => "DSROptStepDt 0.002",
                    r"NVMCSample +\d+" => "NVMCSample 128",
                    r"NStore +\d+" => "NStore $store",
                ),
            )
            if name == "S1"
                write(
                    list,
                    replace(
                        read(list, String),
                        r"(?m)^(AnomalousG|NBodyG|OneBodyG|TwoBodyG).+\n" => "",
                    ),
                )
            end
            initial_def = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "native")
            path = joinpath(dir, "sr.dat")
            write(path, "previous run\n")
            withenv("MVMC_GC_SR_DUMP" => path) do
                run_para_opt_from_namelist(list; mode, initial_def, output_dir, nsteps = 2)
            end
            lines = readlines(path)
            @test popfirst!(lines) == "previous run"
            @test length(lines) == 2 * (2n + 1)
            for step = 0:1
                offset = step * (2n + 1) + 1
                @test lines[offset] ==
                      "STEP $step NPARA $n SROPTSIZE $(n+1) NPROJ $proj STOREO $store"
                for i = 1:(2n)
                    row = split(lines[offset+i])
                    @test row[1:2] == ["P", string(i-1)]
                    @test length(row) == 7
                end
            end
            values(line) = parse.(Float64, split(line)[3:end])
            @test values(last(lines)) ≈ last_row atol = 1e-9 rtol = 0
            if haskey(ENV, "MVMC_150_BIN")
                reference = joinpath(dir, "c.dat")
                withenv("MVMC_GC_SR_DUMP" => reference) do
                    run_mvmc_150(list; opt_para = initial_def)
                end
                expected = readlines(reference)
                @test length(lines) == length(expected)
                for (got, ref) in zip(lines, expected)
                    if startswith(ref, "STEP")
                        @test got == ref
                    else
                        @test split(got)[1:2] == split(ref)[1:2]
                        @test values(got) ≈ values(ref) atol = 1e-9 rtol = 0
                    end
                end
            end
        end
    end
end
