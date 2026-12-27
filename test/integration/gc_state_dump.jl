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

@testset "Grand canonical accepted-move rebuild checks" begin
    for (name, mode, interval, sr) in (
        ("S1", :cmp, 1, false),
        ("APBC_chain", :fsz, 7, true),
    )
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", name, "inputs"), input)
            list = joinpath(input, "namelist.def")
            opt_para = joinpath(input, "initial.def")
            open(joinpath(input, "modpara.def"), "a") do io
                println(io, "\nNVMCWarmUp 10\nNVMCSample 128\nNVMCCalMode $(Int(!sr))")
                println(io, "NDataQtySmp 2\nNSROptItrStep 2\nNSROptItrSmp 1\nDSROptStepDt 0")
            end
            output_dir = joinpath(dir, "julia")
            function run_check(f, tag)
                trace = joinpath(dir, tag)
                withenv("MVMC_GC_STATE_DUMP"=>trace, "MVMC_GC_STATE_AMPLITUDE"=>"0",
                        "MVMC_GC_DEBUG_REBUILD_INTERVAL"=>string(interval)) do
                    open(io -> redirect_stdout(f, io), trace*".log", "w")
                end
                log = readlines(trace*".log")
                line = only(filter(startswith("GC component stats:"), log))
                fields = split(line)[4:end]
                @test first.(split.(fields, '=')) == [
                    "thread_capacity", "rebuild", "to_pfonly", "recover", "probe_rebuild",
                    "debug_near_singular", "direct_value", "cofactor_gradient", "composite_zero",
                ]
                values = parse.(Int, last.(split.(fields, '=')))
                @test all(>=(0), values)
                @test values[1] >= 1
                @test values[2] > 0
                return readlines(trace*".rank0"), last(values)
            end
            records, nodes = run_check("native") do
                if sr
                    run_para_opt_from_namelist(list; mode, initial_def=opt_para, output_dir, nsteps=2)
                else
                    run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                end
            end
            @test count(startswith("SAMPLE "), records) == 256
            @test count(startswith("RESTORE "), records) == 1
            if haskey(ENV, "MVMC_150_BIN")
                oracle, c_nodes = run_check("reference") do
                    run_mvmc_150(list; opt_para)
                end
                @test records == oracle
                @test nodes == c_nodes
            end
        end
    end
end
