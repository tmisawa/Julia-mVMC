using Test
using MVMCOptimizers

@testset "Grand canonical sampler state dump" begin
    # SAMPLE 1 LOGIP from C 1.5.0 built with MVMC_ENABLE_FAULT_INJECTION.
    # Release builds omit LOGIP even with MVMC_GC_STATE_AMPLITUDE=1.
    cases = (
        ("AntiParallel", :cmp, [-0x1.332c950f4a93p+0, 0x1.879ef4ba99c24p+1]),
        ("APBC_chain", :fsz, [-0x1.02744109eef67p+1, 0x1.116d2d56413fap+1]),
        ("S1", :cmp, [-0x1.1c0f7d7730f15p+1, 0x1.82b25e968a306p+1]),
        ("APBC_chain", :fsz, nothing),
    )
    for (name, mode, expected) in cases
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", name, "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            sr = expected === nothing
            n = sr ? 128 : 8
            write(
                params,
                replace(
                    read(params, String),
                    r"NVMCCalMode +1" => sr ? "NVMCCalMode 0" : "NVMCCalMode 1",
                    r"NDataQtySmp +1" => "NDataQtySmp 2",
                    r"NVMCSample +\d+" => "NVMCSample $n",
                    r"NSROptItrStep +\d+" => "NSROptItrStep 2",
                    r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                    r"DSROptStepDt +[^\n]+" => "DSROptStepDt 0.002",
                ),
            )
            opt_para = joinpath(input, "initial.def")
            output_dir = joinpath(dir, "julia")
            path = joinpath(dir, "state")
            write(path*".rank0", "previous run\n")
            amplitude = sr ? "0" : "1"
            withenv("MVMC_GC_STATE_DUMP" => path, "MVMC_GC_STATE_AMPLITUDE" => amplitude) do
                if sr
                    run_para_opt_from_namelist(list; mode, initial_def=opt_para, output_dir, nsteps=2)
                else
                    run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                end
            end
            lines = readlines(path*".rank0")
            @test popfirst!(lines) == "previous run"
            @test length(lines) == 2n+3
            @test startswith(lines[n+1], "STORE -1 ")
            @test lines[n+2] == replace(lines[n+1], "STORE"=>"RESTORE")
            @test startswith(lines[n+3], "SAMPLE 0 ")
            @test startswith(last(lines), "STORE -1 ")
            @test count(contains(" | LOGIP "), lines) == (sr ? 0 : 2n)
            logip(line) = parse.(Float64, split(last(split(line, " | LOGIP "))))
            if !sr
                @test logip(lines[2]) ≈ expected atol=1e-11 rtol=0
            end
            if haskey(ENV, "MVMC_150_BIN")
                oracle = joinpath(dir, "reference")
                withenv("MVMC_GC_STATE_DUMP"=>oracle, "MVMC_GC_STATE_AMPLITUDE"=>amplitude) do
                    run_mvmc_150(list; opt_para)
                end
                ref = readlines(oracle*".rank0")
                @test length(ref) == length(lines)
                for (native, c) in zip(lines, ref)
                    @test first(split(native, " | LOGIP ")) == first(split(c, " | LOGIP "))
                    if occursin(" | LOGIP ", c)
                        @test logip(native) ≈ logip(c) atol=1e-11 rtol=0
                    end
                end
            end
        end
    end
end
