using MVMCOptimizers, Test

@testset "Expert CLI options" begin
    cli = MVMCOptimizers.ExpertCLI
    opts = cli.options(["-o", "-F", "2", "-b", "-m", "2", "dirs", "list", "restart"])
    @test opts == (count=2, binary=true, dirs="dirs", list="list", initial="restart")
    @test cli.options(["-m", "0", "-e", "list"]).count === nothing
    @test cli.options(["--", "-list"]).list == "-list"
    @test_throws ErrorException cli.options(["-F", "0", "list"])
    @test_throws ErrorException cli.options(["-m", "invalid", "dirs", "list"])
    @test_throws ErrorException cli.options(["-m", "2", "dirs"])
    @test_throws ErrorException cli.options(["-x", "list"])
end
