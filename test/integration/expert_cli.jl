using MVMCOptimizers, Test

@testset "Expert CLI options" begin
    cli = MVMCOptimizers.ExpertCLI
    opts = cli.options(["-o", "-F", "2", "-b", "-m", "2", "dirs", "list", "restart"])
    @test opts == (count=2, binary=true, opt_trans=true, dirs="dirs", list="list", initial="restart")
    @test !cli.options(["-e", "list"]).opt_trans
    @test cli.options(["-m", "0", "-e", "list"]).count === nothing
    @test cli.options(["--", "-list"]).list == "-list"
    @test_throws ErrorException cli.options(["-F", "0", "list"])
    @test_throws ErrorException cli.options(["-m", "invalid", "dirs", "list"])
    @test_throws ErrorException cli.options(["-m", "2", "dirs"])
    @test_throws ErrorException cli.options(["-x", "list"])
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
