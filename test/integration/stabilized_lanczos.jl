using MVMCOptimizers, Test
isdefined(@__MODULE__, :prepare_lanczos2) || include("lanczos2_inputs.jl")

@testset "Stabilized canonical Power-Lanczos" begin
    for name in (
            "hubbard_chain_real",
            "hubbard_chain_cmp",
            "heisenberg_chain_real",
            "heisenberg_chain_cmp",
            "hubbard_projected",
        ),
        step = 1:2

        mktempdir() do dir
            (; list, input, opt_para, mode)=prepare_lanczos2(dir, name)
            para=joinpath(input, "modpara.def")
            write(
                para,
                replace(
                    read(para, String),
                    "NLanczosStep 2"=>"NLanczosStep $step\nNLanczosEstimatorMode 1",
                ),
            )
            output_dir=joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                push!(outputs, joinpath(input, "output"))
            end
            expected=readlines(
                joinpath(@__DIR__, "reference", "mvmc150", "stabilized", "$name$step.dat"),
            )
            numbers(s) = parse.(Float64, split(s))
            for out in outputs
                lines=readlines(joinpath(out, "zvo_pl_out_001.dat"))
                @test lines[1:2]==expected[1:2]
                @test all(
                    isapprox.(
                        numbers(lines[3]),
                        numbers(expected[3]);
                        atol = 1e-8,
                        rtol = 1e-9,
                    ),
                )
            end
        end
    end
end

@testset "Grand canonical first-step Power-Lanczos" begin
    for (name, inactive_spin) in (("FirstLanczos", false), ("FirstLanczos", true),
                                 ("FiniteSpin", false), ("APBC", false))
        mktempdir() do dir
            ref=joinpath(@__DIR__, "reference", "mvmc150", "gc", "PL$name")
            input=joinpath(dir, "inputs")
            cp(joinpath(ref, "inputs"), input)
            if inactive_spin
                params = joinpath(input, "modpara.def")
                text = read(params, String)
                @test occursin(r"NSPGaussLeg +1\b", text)
                @test occursin(r"NSPStot +0\b", text)
                write(params, replace(text, r"NSPStot +0" => "NSPStot 1"))
            end
            list=joinpath(input, "namelist.def")
            opt_para=joinpath(input, "initial.def")
            output_dir=joinpath(dir, "native")
            mode=name=="APBC" ? :fsz : :cmp
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            key=name=="FiniteSpin" ? "MVMC_150_REFINED_BIN" : "MVMC_150_BIN"
            if haskey(ENV, key)
                run_mvmc_150(list; opt_para, executable = ENV[key])
                push!(outputs, joinpath(input, "output"))
            end
            for out in outputs
                @test !isfile(joinpath(out, "zvo_gc.dat"))
                for file in readdir(joinpath(ref, "expected"))
                    actual=readlines(joinpath(out, file))
                    expected=readlines(joinpath(ref, "expected", file))
                    @test length(actual)==length(expected)
                    for (a, b) in zip(actual, expected)
                        if startswith(b, "# c0")
                            vals(s) = parse.(Float64, last.(split.(split(s)[2:end], '=')))
                            @test vals(a) ≈ vals(b) atol=1e-9
                        elseif startswith(b, "#")
                            @test a==b
                        else
                            x, y=split(a), split(b)
                            if occursin("number", file)
                                @test popfirst!(x)==popfirst!(y)
                            end
                            @test parse.(Float64, x) ≈ parse.(Float64, y) atol=1e-8 rtol=0
                        end
                    end
                end
            end
        end
    end
end

@testset "Independent first-step Lanczos operator" begin
    for name in ("hop", "inter", "both")
        mktempdir() do dir
            ref=joinpath(@__DIR__, "reference", "mvmc150", "stabilized")
            (; list, input, opt_para, mode)=prepare_lanczos2(dir, "hubbard_chain_real")
            for file in ("interall.def", "lsinterall.def")
                cp(joinpath(ref, file), joinpath(input, file))
            end
            para=joinpath(input, "modpara.def")
            write(
                para,
                replace(
                    read(para, String),
                    "NLanczosStep 2"=>"NLanczosStep 1\nNLanczosEstimatorMode 1",
                ),
            )
            write(
                list,
                replace(read(list, String), r"(?m)^ *CoulombIntra.*\n"=>""),
                "InterAll interall.def\n",
            )
            open(list, "a") do io
                name=="hop" || println(io, "LsInterAll lsinterall.def")
                name=="inter" || println(io, "LsTrans trans.def")
            end
            output_dir=joinpath(dir, "native")
            run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            outputs=[output_dir]
            if haskey(ENV, "MVMC_150_BIN")
                run_mvmc_150(list; opt_para)
                push!(outputs, joinpath(input, "output"))
            end
            expected=readlines(joinpath(ref, "independent_$name.dat"))
            for out in outputs
                lines=readlines(joinpath(out, "zvo_pl_out_001.dat"))
                @test lines[1:2]==expected[1:2]
                @test parse.(Float64, split(lines[3])) ≈ parse.(Float64, split(expected[3])) atol=1e-8 rtol=0
            end
        end
    end
end
