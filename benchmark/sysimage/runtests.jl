using Test
include("build.jl")

@testset "MPI sysimage build options" begin
    for flags in (String[], ["--strip-metadata"], ["--filter-stdlibs"],
                  ["--filter-stdlibs", "--strip-metadata"],
                  ["--strip-metadata", "--filter-stdlibs"], ["--extended"],
                  ["--extended", "--filter-stdlibs", "--strip-metadata"])
        opts = build_options([flags; "out.so"])
        workload = "--extended" in flags ? "extended.jl" : "workload.jl"
        @test opts.script == (VERSION < v"1.12" ? joinpath(@__DIR__, "io_111.jl") : nothing)
        @test opts.precompile_execution_file == joinpath(@__DIR__, workload)
        @test isfile(opts.precompile_execution_file)
        @test opts.sysimage_path == abspath("out.so")
        @test opts.incremental == opts.include_transitive_dependencies == !opts.filter_stdlibs
        @test opts.filter_stdlibs == ("--filter-stdlibs" in flags)
        @test opts.sysimage_build_args == ("--strip-metadata" in flags ? `--strip-metadata` : ``)
    end
    for args in (String[], [""], ["--strip-metadata"], ["--filter-stdlibs"],
                 ["--extended", "--extended", "out.so"], ["--unknown", "out.so"], ["one", "two"],
                 ["--filter-stdlibs", "--filter-stdlibs", "out.so"])
        @test_throws ErrorException build_options(args)
    end
end

using Printf

@testset "Launcher precompile statements" begin
    # PackageCompiler reads one statement per line and skips unresolved
    # signatures. Check every statement independently on the build host.
    statements = filter(line -> !isempty(line) && !startswith(line, '#'),
                        readlines(joinpath(@__DIR__, "launcher.jl")))
    @test !isempty(statements)
    for line in statements
        expr = Meta.parse(line)
        @test Meta.isexpr(expr, :call) && first(expr.args) == :precompile
        @test Core.eval(@__MODULE__, expr)
    end
end
