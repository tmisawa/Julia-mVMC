using MPI: mpiexec
using Test

@testset "MultiDef generates Standard inputs in each working directory" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    cli = joinpath(root, "tool", "vmc.jl")
    source = joinpath(root, "test", "integration", "reference", "mvmc150", "standard")
    mktempdir() do dir
        models = ("hubbard", "spin")
        write(joinpath(dir, "dirs"), join(models, "\n"))
        for model in models
            mkdir(joinpath(dir, model))
            cp(joinpath(source, "$model.in"), joinpath(dir, model, "stan.in"))
        end
        cmd = `$(mpiexec()) -n 2 $(Base.julia_cmd()) -t1 --project=$root $cli -sm2 dirs stan.in`
        @test success(pipeline(Cmd(cmd; dir); stdout=devnull))
        @test !isfile(joinpath(dir, "namelist.def"))
        values(path) = parse.(Float64, split(read(path, String)))
        for model in models
            @test isfile(joinpath(dir, model, "namelist.def"))
            actual = values(joinpath(dir, model, "output", "zvo_out_001.dat"))
            @test actual ≈ values(joinpath(source, "$(model)_out.dat")) rtol=1e-8
        end
    end
end

@testset "MultiDef group isolation and failure before measurement" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    cli = joinpath(root, "tool", "vmc.jl")
    mktempdir() do dir
        source = joinpath(root, "test", "integration", "reference", "hubbard_chain_real",
                          "physcal_ref", "inputs")
        for name in ("a", "b")
            cp(source, joinpath(dir, name))
            cp(joinpath(dirname(source), "zqp_opt.dat"), joinpath(dir,name,"restart.dat"))
            params = joinpath(dir, name, "modpara.def")
            text = replace(read(params, String), r"NVMCSample +\d+" => "NVMCSample 8",
                           r"NLanczosMode +\d+" => "NLanczosMode 0")
            write(params, text, "\nOutputDir results\n")
        end
        dirs = joinpath(dir, "dirs")
        write(dirs, " a\n\tb")
        function launch(count)
            cmd = `$(mpiexec()) -n 2 $(Base.julia_cmd()) -t1 --project=$root $cli -m $count dirs namelist.def restart.dat`
            return success(pipeline(Cmd(cmd; dir); stdout=devnull, stderr=joinpath(dir, "errors")))
        end
        @test !launch(3)
        @test occursin("N must be between", read(joinpath(dir,"errors"), String))
        write(dirs, "a")
        @test !launch(2)
        @test occursin("incomplete", read(joinpath(dir,"errors"), String))
        write(dirs, " a\n\tb")
        restart = joinpath(dir, "b", "restart.dat")
        write(restart, "0 0\n")
        @test !launch(2)
        @test !isdir(joinpath(dir, "a", "results"))
        cp(joinpath(dirname(source), "zqp_opt.dat"), restart; force=true)
        @test launch(2)
        for kind in ("out", "cisajs", "cisajscktalt")
            output(name) = read(joinpath(dir,name,"results","zvo_$(kind)_001.dat"),String)
            @test !isempty(output("a"))
            @test output("a") == output("b")
        end
    end
end

@testset "MultiDef waits for successful groups after SR failure (mVMC #216)" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    cli = joinpath(root, "tool", "vmc.jl")
    mktempdir() do dir
        source = joinpath(root, "test", "integration", "reference",
                          "hubbard_chain_real", "inputs")
        for name in ("good", "bad")
            cp(source, joinpath(dir, name))
            params = joinpath(dir, name, "modpara.def")
            text = replace(read(params, String),
                           r"NSROptItrStep +\d+" => "NSROptItrStep 4",
                           r"NSROptItrSmp +\d+" => "NSROptItrSmp 1")
            if name == "bad"
                # The negative shift makes the first Cholesky pivot negative.
                text = replace(text, r"DSROptStaDel +\S+" => "DSROptStaDel -2.0")
            end
            write(params, text)
        end
        previous = joinpath(dir, "bad", "output", "zqp_opt.dat")
        mkpath(dirname(previous))
        write(previous, "previous checkpoint")
        write(joinpath(dir, "dirs"), "good\nbad\n")
        # World rank zero runs the good group. After MPI finalization only
        # that process should return the failure from the other group.
        worker = joinpath(dir, "worker.jl")
        write(worker, """
            atexit(code -> write("rank-status", string(code)))
            include($(repr(cli)))
            """)
        cmd = `$(mpiexec()) -n 2 $(Base.julia_cmd()) -t1 --project=$root $worker -m 2 dirs namelist.def`
        errors = joinpath(dir, "errors")
        @test !success(pipeline(Cmd(cmd; dir); stdout=devnull, stderr=errors))
        @test occursin("StcOpt info=1 step=0", read(errors, String))
        @test read(joinpath(dir, "good", "rank-status"), String) == "1"
        @test read(joinpath(dir, "bad", "rank-status"), String) == "0"
        @test read(previous, String) == "previous checkpoint"
        @test isfile(joinpath(dir, "good", "output", "zqp_opt.dat"))
        for (name, count) in (("good", 4), ("bad", 1))
            @test countlines(joinpath(dir, name, "output", "zvo_out_001.dat")) == count
        end
    end
end

@testset "MultiDef drift files use the world rank in each working directory" begin
    root = normpath(joinpath(@__DIR__, "..", ".."))
    cli = joinpath(root, "tool", "vmc.jl")
    ref = joinpath(root, "test", "integration", "reference", "kondo_chain_real", "physcal_ref")
    mktempdir() do dir
        write(joinpath(dir, "dirs"), "a\nb\n")
        for name in ("a", "b")
            job = joinpath(dir, name)
            cp(joinpath(ref, "inputs"), job)
            cp(joinpath(ref, "zqp_opt.dat"), joinpath(job, "restart.dat"))
            list = joinpath(job, "namelist.def")
            write(list, replace(read(list, String), r"(?m)^ *(One|Two)BodyG.*\n" => ""))
            params = joinpath(job, "modpara.def")
            write(params, replace(read(params, String), r"NLanczosMode +0" => "NLanczosMode 1"),
                  "\nOutputDir results\n")
        end
        cmd = `$(mpiexec()) -n 2 $(Base.julia_cmd()) -t1 --project=$root $cli -m 2 dirs namelist.def restart.dat`
        withenv("MVMC_SAMPLER_DRIFT_LOG"=>"1", "MVMC_SAMPLER_REPAIR"=>"1") do
            run(pipeline(Cmd(cmd; dir); stdout=devnull))
        end
        for (name, rank) in (("a", 0), ("b", 1))
            drift(path) = filter(n -> startswith(n, "sampler_drift_"), readdir(path))
            @test drift(joinpath(dir, name)) == ["sampler_drift_r000$rank.dat"]
            @test isempty(drift(joinpath(dir, name, "results")))
        end
    end
end
