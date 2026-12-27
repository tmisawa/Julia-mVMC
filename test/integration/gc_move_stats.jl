using Test, MVMCOptimizers

@testset "Grand canonical measurement failure on an ordered visit" begin
    fault = MVMCOptimizers.gc_measure_fault
    for spec in ("", "unknown:4", "zero_ip:3", "zero_ip:7", "zero_ip:4:rank=3")
        @test fault(spec, 5, 1, 4, 7) === nothing
    end
    f = fault("rebuild_nonfinite: +5:rank=5", 5, 1, 4, 7)
    @test f.kind == :rebuild_nonfinite && f.sample == 5 && f.index == 2
    @test fault("zero_ip:6:rank=-1", 5, 1, 4, 7).index == 3
    mktempdir() do dir
        input = joinpath(dir, "input")
        cp(joinpath(@__DIR__, "reference", "mvmc150", "gc", "APBC_chain", "inputs"), input)
        list, para, initial = (joinpath(input, name) for name in ("namelist.def", "modpara.def", "initial.def"))
        source = replace(read(para, String), r"NVMCSample +\d+" => "NVMCSample 32")
        withenv("MVMC_GC_FAULT_MEASURE" => "rebuild_nonfinite:31") do
            write(para, source)
            @test_throws "measurement rank:0 sample:31" run_phys_cal_from_namelist(
                list; mode=:fsz, opt_para=initial, output_dir=joinpath(dir, "phys"))
        end
        withenv("MVMC_GC_FAULT_MEASURE" => "zero_ip:31") do
            for store in 0:1
                write(para, replace(source, r"NVMCCalMode +1" => "NVMCCalMode 0",
                    r"NStore +\d+" => "NStore $store"))
                @test_throws "measurement rank:0 sample:31 has a zero or nonfinite amplitude" run_para_opt_from_namelist(
                    list; mode=:fsz, initial_def=initial, nsteps=1, nsmp=1, output_dir=joinpath(dir, "opt-$store"))
            end
        end
    end
end

@testset "Grand canonical move statistics" begin
    source = joinpath(@__DIR__, "reference", "mvmc150", "gc")
    for name in ("SpinProjection", "S1", "APBC_chain")
        mktempdir() do dir
            input = joinpath(dir, "input")
            cp(joinpath(source, name, "inputs"), input)
            list = joinpath(input, "namelist.def")
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String),
                r"NVMCWarmUp +\d+" => "NVMCWarmUp 7",
                r"NVMCSample +\d+" => "NVMCSample 32",
                r"NDataQtySmp +1" => "NDataQtySmp 2"))
            opt_para = joinpath(input, "initial.def")
            mode = name == "APBC_chain" ? :fsz : :cmp
            cd(dir) do
                path = "gc-b0-stats.rank0"
                write(path, "previous run\n")
                for setting in ("01", "1")
                    withenv("MVMC_GC_B0_STATS" => setting) do
                        output_dir = joinpath(dir, "output-$setting")
                        result = run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
                        @test result.status == 0
                    end
                    setting == "01" && @test readlines(path) == ["previous run"]
                end
                for file in ("zvo_out_001.dat", "zvo_out_002.dat")
                    @test read(joinpath("output-1", file)) == read(joinpath("output-01", file))
                end
                lines = readlines(path)
                @test popfirst!(lines) == "previous run"
                finite = name == "S1"
                types = finite ? 7 : 6
                @test length(lines) == 4(types+1)
                nqp = name == "SpinProjection" ? 8 : finite ? 16 : 1
                interval = name == "SpinProjection" ? 4 : 1
                for generation in 0:1
                    total = 0
                    for phase in ("warmup", "sample")
                        expected = "world_rank=0 generation=$generation phase=$phase"
                        attempts = 0
                        for move in 1:types
                            line = popfirst!(lines)
                            @test startswith(line, "GC B0: $expected move=$(MVMCOptimizers.GC_MOVE_NAMES[move]) ")
                            values = [parse(Int, m[1]) for m in eachmatch(r"=(\d+)", line)]
                            selected, proposed, loops, accepted, rejected, qp, rebuilt = values[3:end]
                            @test selected == proposed + loops
                            @test proposed == accepted + rejected
                            @test qp == (move > 3 ? proposed * nqp : 0)
                            @test rebuilt == (move > 3 ? accepted : 0)
                            attempts += selected
                            total += accepted
                        end
                        sweeps = phase == "sample" ? 32 : generation == 0 ? 7 : 1
                        @test attempts == sweeps*interval*4
                        periodic, total = divrem(total, 5)
                        @test popfirst!(lines) == "GC B0 periodic: $expected rebuild=$periodic"
                    end
                end
                if name == "SpinProjection"
                    # C 1.5.0 with Testing=ON. The 2 unrefreshed warmup accepts
                    # cross the first sample boundary, then reset at the next bin.
                    rows = readlines(path)[2:end]
                    @test endswith(rows[12], "selected=54 proposed=6 self_loop=48 accepted=6 rejected=0 endpoint_qp=48 commit_rebuild=6")
                    @test endswith(rows[13], "selected=9 proposed=9 self_loop=0 accepted=3 rejected=6 endpoint_qp=72 commit_rebuild=3")
                    @test [last(split(row, '=')) for row in rows[7:7:end]] == ["9", "40", "0", "37"]
                end
            end
        end
    end
end
