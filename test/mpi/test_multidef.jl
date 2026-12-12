using MPI: mpiexec
using Test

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
