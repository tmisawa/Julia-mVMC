# Train additional solver paths in the same singleton MPI session.
include("workload.jl")
const integration = normpath(joinpath(@__DIR__, "..", "..", "test", "integration"))
include(joinpath(integration, "backflow_inputs.jl"))
include(joinpath(integration, "lanczos2_inputs.jl"))

function train_job(input, initial)
    cli = MVMCOptimizers.ExpertCLI
    cd(input) do
        args = ["-e", "namelist.def", initial]
        iszero(cli.run_job(cli.options(args), nothing)) || error("Workload failed for $input")
    end
end

for name in ("hubbard_chain_cmp", "hubbard_chain_fsz", "mvmc150/gc/S1", "mvmc150/gc/APBC_chain")
    for cal in (0, 1)
        mktempdir() do dir
            input = joinpath(dir, "inputs")
            cp(joinpath(integration, "reference", name, "inputs"), input)
            if cal == 0
                list = joinpath(input, "namelist.def")
                write(list, replace(read(list, String), r"(?m)^ *AnomalousG .+\n" => ""))
            end
            params = joinpath(input, "modpara.def")
            lanczos = cal == 1 && name == "hubbard_chain_fsz"
            write(params, replace(read(params, String),
                r"DSROptStepDt +[^\n]+" => "DSROptStepDt 0.002",
                r"NVMCCalMode +\d+" => "NVMCCalMode $cal",
                r"NSROptItrStep +\d+" => "NSROptItrStep 2",
                r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                r"NVMCSample +\d+" => "NVMCSample 256",
                r"NLanczosMode +\d+" => "NLanczosMode $(Int(lanczos))"))
            train_job(input, "initial.def")
        end
    end
end

for cal in (0, 1)
    mktempdir() do dir
        (; input, initial) = prepare_backflow(dir, "real", cal)
        if cal == 1
            params = joinpath(input, "modpara.def")
            write(params, replace(read(params, String), r"NLanczosMode +0" => "NLanczosMode 1"))
        end
        train_job(input, initial)
    end
end
mktempdir() do dir
    (; input, opt_para) = prepare_lanczos2(dir, "hubbard_chain_real")
    train_job(input, opt_para)
end
MPI.Barrier(MPI.COMM_WORLD)
MPI.Finalize()
