using PackageCompiler

function build_options(args)
    compact = length(args) == 2 && first(args) == "--strip-metadata"
    if !(compact || length(args) == 1) || startswith(last(args), "-") || isempty(last(args))
        error("Usage: build.jl [--strip-metadata] DESTINATION")
    end
    return abspath(last(args)), compact ? `--strip-metadata` : ``
end

destination, build_args = build_options(ARGS)
root = normpath(joinpath(@__DIR__, "..", ".."))
# Train with a singleton communicator outside the MPI launcher. No live MPI
# state is serialized. PackageCompiler only retains the compiled methods.
withenv("JULIA_MVMC_MPI"=>"1", "OPENBLAS_NUM_THREADS"=>"1", "OMP_NUM_THREADS"=>"1") do
    create_sysimage(
        [:MVMCOptimizers, :MPI];
        project=root, sysimage_path=destination, cpu_target="native",
        sysimage_build_args=build_args,
        precompile_execution_file=joinpath(@__DIR__, "workload.jl"),
    )
end
