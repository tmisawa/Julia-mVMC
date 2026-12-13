using PackageCompiler

function build_options(args)
    usage = "Usage: build.jl [--strip-metadata] [--filter-stdlibs] [--extended] DESTINATION"
    isempty(args) && error(usage)
    destination = last(args)
    (isempty(destination) || startswith(destination, "-")) && error(usage)
    flags = args[1:end-1]
    allunique(flags) && all(in(("--strip-metadata", "--filter-stdlibs", "--extended")), flags) ||
        error(usage)
    compact = "--strip-metadata" in flags
    filtered = "--filter-stdlibs" in flags
    workload = "--extended" in flags ? "extended.jl" : "workload.jl"
    # A filtered build must start from a fresh base. Let the requested
    # packages load their dependencies instead of forcing the entire graph.
    return (sysimage_path=abspath(destination),
            script=VERSION < v"1.12" ? joinpath(@__DIR__, "io_111.jl") : nothing,
            precompile_execution_file=joinpath(@__DIR__, workload),
            sysimage_build_args=compact ? `--strip-metadata` : ``,
            incremental=!filtered, filter_stdlibs=filtered,
            include_transitive_dependencies=!filtered)
end

function build_image(args)
    options = build_options(args)
    root = normpath(joinpath(@__DIR__, "..", ".."))
    # Train outside the launcher. PackageCompiler retains the compiled methods,
    # so no live MPI communicator is carried over to the new processes.
    withenv("JULIA_MVMC_MPI"=>"1", "OPENBLAS_NUM_THREADS"=>"1", "OMP_NUM_THREADS"=>"1") do
        create_sysimage(
            [:MVMCOptimizers, :MPI];
            project=root, cpu_target="native",
            precompile_statements_file=joinpath(@__DIR__, "launcher.jl"),
            options...,
        )
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && build_image(ARGS)
