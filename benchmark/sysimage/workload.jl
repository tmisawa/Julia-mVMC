using MPI, MVMCOptimizers, LinearAlgebra

MPI.Init()
BLAS.set_num_threads(1)
fixture = normpath(joinpath(@__DIR__, "..", "..", "test", "integration",
                            "reference", "hubbard_chain_real"))
mktempdir() do dir
    # Use scratch copies because the CLI writes alongside the definitions.
    for mode in ("opt", "phys")
        source = mode == "opt" ? fixture : joinpath(fixture, "physcal_ref")
        input = joinpath(dir, mode)
        cp(joinpath(source, "inputs"), input)
        params = joinpath(input, "modpara.def")
        write(params, replace(read(params, String),
            r"NSROptItrStep +\d+" => "NSROptItrStep 2",
            r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
            r"NVMCSample +\d+" => "NVMCSample 16",
            r"NLanczosMode +\d+" => "NLanczosMode 0"))
        cd(input) do
            cli = MVMCOptimizers.ExpertCLI
            args = ["-e", "namelist.def"]
            mode == "phys" && push!(args, joinpath(source, "zqp_opt.dat"))
            iszero(cli.run_job(cli.options(args), nothing)) || error("Workload failed for $mode")
        end
    end
end
if abspath(PROGRAM_FILE) == (@__FILE__)
    MPI.Barrier(MPI.COMM_WORLD)
    MPI.Finalize()
end
