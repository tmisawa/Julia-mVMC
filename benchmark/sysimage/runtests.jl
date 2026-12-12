using Test
include("build.jl")

@testset "MPI sysimage build options" begin
    for flags in (String[], ["--strip-metadata"], ["--filter-stdlibs"],
                  ["--filter-stdlibs", "--strip-metadata"],
                  ["--strip-metadata", "--filter-stdlibs"])
        opts = build_options([flags; "out.so"])
        @test opts.sysimage_path == abspath("out.so")
        @test opts.incremental == opts.include_transitive_dependencies == !opts.filter_stdlibs
        @test opts.filter_stdlibs == ("--filter-stdlibs" in flags)
        @test opts.sysimage_build_args == ("--strip-metadata" in flags ? `--strip-metadata` : ``)
    end
    for args in (String[], [""], ["--strip-metadata"], ["--filter-stdlibs"],
                 ["--unknown", "out.so"], ["one", "two"],
                 ["--filter-stdlibs", "--filter-stdlibs", "out.so"])
        @test_throws ErrorException build_options(args)
    end
end
