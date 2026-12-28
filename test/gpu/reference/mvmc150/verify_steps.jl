# Optional C/CUDA integration check. See README.md for the two C binaries.
using CUDA, MVMCOptimizers, Test
include("capture.jl")
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)

function verify_steps(dir, model, records; steps, samples)
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
    history = stack(rows(joinpath(dir, "output", "zvo_var_001.dat")))
    final = only(rows(joinpath(dir, "output", "zqp_opt.dat")))
    @test size(history, 2) == steps
    # zvo_var contains parameters before each update. With NSROptItrSmp=1,
    # zqp_opt holds the parameters just after the last update.
    reference = hcat(history[7:3:end, 2:end], final[7:3:end])
    parameters = similar(reference)
    sites = saved_sites(records)
    @test size(sites, 2) == steps * samples
    batch(step) = sites[:, (step-1)*samples+1:step*samples]
    function next_batch!(step, state, _)
        parameters[:,step] .= Array(state.parameters)
        @test Array(state.configurations) == batch(step)
        if step < steps
            # Replace the samples only. Carry the CUDA parameters through
            # all steps, and recompute their overlaps on the new samples.
            copyto!(state.configurations, batch(step+1))
            gpu_wavefunctions!(state)
        end
    end
    result = gpu_para_opt!(data; configurations=batch(1), nsteps=steps,
                           warmup=0, interval=0, callback=next_batch!)
    @test result.status == 0
    @test result.parameters == parameters[:,end]
    energy_error = maximum(abs, result.energies - history[1,:])
    parameter_error = maximum(abs, parameters - reference)
    @info model steps samples parameters=length(parameters) energy_error parameter_error
    @test energy_error < 1e-9
    @test parameter_error < 1e-8
end

if abspath(PROGRAM_FILE) == @__FILE__
    binaries = reference_binaries(ARGS)
    @testset "C mVMC 1.5.0 direct SR history for $model" for model in models
        with_c_samples(model, false, binaries...; steps=20) do dir, records
            verify_steps(dir, model, records; steps=20, samples=32)
        end
    end
end
