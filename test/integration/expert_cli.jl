using MVMCOptimizers, Test

@testset "Expert CLI options" begin
    cli = MVMCOptimizers.ExpertCLI
    opts = cli.options(["-o", "-F", "2", "-b", "-m", "2", "dirs", "list", "restart"])
    @test opts == (count=2, binary=true, opt_trans=true, standard=false, dirs="dirs",
                   list="list", initial="restart")
    @test cli.options(["-obF2", "-m2", "dirs", "list", "restart"]) == opts
    @test cli.options(["-bF", "2", "-om", "2", "dirs", "list", "restart"]) == opts
    @test cli.options(["-be", "list"]) == cli.options(["-b", "-e", "list"])
    @test cli.options(["list", "-obF2", "restart"]) == cli.options(["-bo", "list", "restart"])
    @test cli.options(["-be", "--", "-m2", "--version"]).initial == "--version"
    @test cli.options(["-bv"]) === :version
    @test cli.options(["-e", "list", "--version"]) === :version
    @test cli.options(["-eh"]) === :help
    @test !cli.options(["-e", "list"]).opt_trans
    @test cli.options(["-m", "0", "-e", "list"]).count === nothing
    @test cli.options(["-sm2", "dirs", "list", "restart"]) ==
          cli.options(["-s", "-m", "2", "--", "dirs", "list", "restart"])
    @test cli.options(["-seom2", "-b", "dirs", "list", "restart"]) == merge(opts, (; standard=true))
    @test cli.options(["-m2", "-s", "list"]) == cli.options(["-s", "list"])
    @test cli.options(["-s", "list"]).standard
    @test cli.options(["-m2", "dirs", "list", "restart", "unused"]).initial == "restart"
    mktemp() do _, io
        redirect_stderr(io) do
            @test cli.options(["-obF+2x", "-m", "\t002.5", "dirs", "list", "restart"]) == opts
        end
        seekstart(io)
        warnings = readlines(io)
        @test length(warnings) == 2
        @test occursin("-F", warnings[1]) && endswith(warnings[1], "x")
        @test occursin("-m", warnings[2]) && endswith(warnings[2], ".5")
    end
    @test cli.options(["--", "-list"]).list == "-list"
    @test_throws ErrorException cli.options(["-F", "0", "list"])
    @test_throws ErrorException cli.options(["-m", "invalid", "dirs", "list"])
    @test_throws ErrorException cli.options(["-m", "2", "dirs"])
    @test_throws ErrorException cli.options(["-x", "list"])
    @test_throws ErrorException cli.options(["-obx", "list"])
    @test_throws ErrorException cli.options(["-bF0", "list"])
    @test_throws ErrorException cli.options(["-em"])
    @test_throws ErrorException cli.options(["-m2147483648", "dirs", "list"])
    @test_throws ErrorException cli.options(["-m-2147483649x", "dirs", "list"])
    @test_throws ErrorException cli.options(["-F", "+x", "list"])
    @test_throws ErrorException cli.options(["-F", "  99999999999999999999999999", "list"])
end

import MVMCExpertModeParsers

@testset "OptTrans is opt-in on the CLI and auto-detected by the API" begin
    parse_files = MVMCExpertModeParsers.parse_expert_mode_files
    count_weights = MVMCExpertModeParsers.count_opt_trans_parameters
    mktempdir() do dir
        source = joinpath(@__DIR__, "reference", "hubbard_chain_real", "inputs")
        input = joinpath(dir, "input")
        cp(source, input)
        list = joinpath(input, "namelist.def")
        @test_throws ErrorException parse_files(list; opt_trans=true)
        open(list, "a") do io
            println(io, "\nOptTrans qpopttrans.def")
        end
        table = joinpath(input, "qpopttrans.def")
        open(table, "w") do io
            println(io, "=====\nNQPOptTrans 2\n=====\n=====\n=====\n0 1.0\n1 0.0")
            for shift in 0:1, site in 0:5
                println(io, shift, " ", site, " ", mod(site+shift, 6), " 1")
            end
        end
        @test count_weights(parse_files(list)) == 2
        for (args, expected) in ((["-o", "-e", list], 2), (["-e", list], 0))
            opt = MVMCOptimizers.ExpertCLI.options(args)
            @test count_weights(parse_files(list; opt_trans=opt.opt_trans)) == expected
        end
        write(table, "invalid\n")
        @test count_weights(parse_files(list; opt_trans=false)) == 0
        @test_throws ErrorException parse_files(list; opt_trans=true)
    end
end

@testset "CLI working-directory summaries and prefixed timer" begin
    source = joinpath(@__DIR__, "reference", "mvmc150", "gc", "S1", "inputs")
    mktempdir() do dir
        cp(source, joinpath(dir, "inputs"))
        cd(dir) do
            list = joinpath("inputs", "namelist.def")
            initial = joinpath("inputs", "initial.def")
            params = joinpath("inputs", "modpara.def")
            text = replace(read(params, String), "CDataFileHead zvo" => "CDataFileHead probe",
                           "NVMCWarmUp 1024" => "NVMCWarmUp 8", "NVMCSample 8192" => "NVMCSample 64")
            write(params, text)
            withenv("MVMC_C_TIMER"=>nothing, "MVMC_TIMER"=>nothing) do
                for cli in (false, true)
                    out = joinpath("results", cli ? "cli" : "api")
                    job = run_phys_cal_from_namelist(list; mode=:cmp, opt_para=initial,
                                                       output_dir=out, _cli=cli)
                    @test job.status == 0
                    @test isfile(joinpath(out, "probe_anomalousg_001.dat"))
                    @test isfile(joinpath(out, "probe_CalcTimer.dat")) == cli
                    @test !isfile(joinpath(out, "zvo_CalcTimer.dat"))
                    @test isfile(joinpath(out, "zvo_gc.dat")) == !cli
                    @test isfile("zvo_gc.dat") == cli
                end
                @test read("zvo_gc.dat") == read(joinpath("results", "api", "zvo_gc.dat"))
                write(params, replace(text, "NVMCCalMode 1" => "NVMCCalMode 0"))
                write(list, replace(read(list, String), r"(?m)^(AnomalousG|NBodyG|OneBodyG|TwoBodyG).+\n"=>""))
                write("zvo_gc.dat", "previous run\n")
                out = joinpath("results", "opt")
                job = run_para_opt_from_namelist(list; mode=:cmp, initial_def=initial,
                                                  nsteps=1, output_dir=out, _cli=true)
                @test job.status == 0
                @test isfile(joinpath(out, "probe_CalcTimer.dat"))
                @test !isfile(joinpath(out, "zvo_gc.dat"))
                @test length(parse.(Float64, split(read("zvo_gc.dat", String)))) == 3
            end
        end
    end
end
