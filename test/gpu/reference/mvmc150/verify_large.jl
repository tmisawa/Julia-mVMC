# Optional comparison of the large CUDA kernels with unmodified C mVMC.
# See README.md for the C executables. No GPU input or output is committed.
using CUDA, MVMCOptimizers, Test
include("capture.jl")
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)

const large_input = joinpath(@__DIR__, "..", "..", "..", "..", "benchmark",
                             "cuda", "inputs", "hubbard_chain_L128")

function large_optimization(dir, binaries)
    path = joinpath(dir, "modpara.def")
    write(path, replace(read(path, String),
        r"(?m)^NSROptItrStep\s+.*$" => "NSROptItrStep 5",
        r"(?m)^NSROptItrSmp\s+.*$" => "NSROptItrSmp 1"))
    cfg = Int32.(stack(record_samples(dir, binaries...)))
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
    history = stack(rows(joinpath(dir, "output", "zvo_var_001.dat")))
    final = only(rows(joinpath(dir, "output", "zqp_opt.dat")))
    reference = hcat(history[7:3:end, 2:end], final[7:3:end])
    @test size(cfg) == (128, 1500)
    @test size(reference) == (772, 5)

    energies = Float64[]
    parameters = similar(reference)
    for step in 1:5
        # A new batch needs a new inverse cache. gpu_para_opt! writes the
        # updated parameters to data, so the GPU's own updates carry over.
        batch = cfg[:, (step-1)*300+1:step*300]
        result = gpu_para_opt!(data; configurations=batch, nsteps=1, warmup=0, interval=0)
        @test result.status == 0
        @test Array(result.state.configurations) == batch
        push!(energies, only(result.energies))
        parameters[:,step] .= result.parameters
    end
    energy_error = maximum(abs, energies - history[1,:])
    parameter_error = maximum(abs, parameters - reference)
    @info "L128 direct SR" energy_error parameter_error
    @test energy_error < 1e-9
    @test parameter_error < 1e-8
end

function large_measurement(dir, binaries)
    path = joinpath(dir, "modpara.def")
    write(path, replace(read(path, String),
        r"(?m)^NVMCCalMode\s+.*$" => "NVMCCalMode 1",
        r"(?m)^NDataQtySmp\s+.*$" => "NDataQtySmp 8",
        r"(?m)^NVMCSample\s+.*$" => "NVMCSample 1"))
    cfg = Int32.(stack(record_samples(dir, binaries...; initial=["zqp_opt.dat"])))
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def");
        opt_para=joinpath(dir, "zqp_opt.dat"), physcal=true)
    @test size(cfg) == (128, 8)
    # The chain requests one-body and direct two-body Green functions.
    expected = stack(read_observation(dir, i; factored=false) for i in 1:8)
    @test size(expected) == (1025, 8)
    state = gpu_state(data; configurations=cfg)
    work = gpu_observables_workspace(state, data)
    gpu_observables!(state, work)
    actual = Array(work.values)
    @test size(actual) == size(expected)
    result = gpu_phys_cal!(data; configurations=cfg, nsamples=1, warmup=0, interval=0)
    @test result.status == 0
    @test Array(result.state.configurations) == cfg
    means = vcat(result.energy, result.green_one, result.green_two, result.green_two_ex)
    sample_error = maximum(abs, actual - expected)
    mean_error = maximum(abs, means - vec(sum(expected; dims=2)) / size(cfg, 2))
    @info "L128 PhysCal" sample_error mean_error
    @test sample_error < 1e-9
    @test mean_error < 1e-9
end

const binaries = reference_binaries(ARGS)
@testset "C mVMC 1.5.0 and CUDA on the 128-site Hubbard chain" begin
    mktempdir() do tmp
        opt, phys = joinpath(tmp, "opt"), joinpath(tmp, "phys")
        cp(large_input, opt)
        large_optimization(opt, binaries)
        # Measure the same C checkpoint to isolate the estimators.
        cp(large_input, phys)
        cp(joinpath(opt, "output", "zqp_opt.dat"), joinpath(phys, "zqp_opt.dat"))
        large_measurement(phys, binaries)
    end
end
