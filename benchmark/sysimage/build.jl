using PackageCompiler

length(ARGS) == 1 || error("Specify a destination for the native Julia system image")
root = normpath(joinpath(@__DIR__, "..", ".."))
# Train with a singleton communicator outside the MPI launcher. No live MPI
# state is serialized. PackageCompiler only retains the compiled methods.
withenv("JULIA_MVMC_MPI"=>"1", "OPENBLAS_NUM_THREADS"=>"1", "OMP_NUM_THREADS"=>"1") do
    create_sysimage(
        [:MVMCOptimizers, :MPI];
        project=root, sysimage_path=abspath(only(ARGS)), cpu_target="native",
        precompile_execution_file=joinpath(@__DIR__, "workload.jl"),
    )
end
