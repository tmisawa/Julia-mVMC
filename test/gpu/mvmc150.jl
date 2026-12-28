using CUDA, MVMCOptimizers, Test, TOML
const GPU = Base.get_extension(MVMCOptimizers, :MVMCCUDAExt)
CUDA.device!(parse(Int, get(ENV, "JULIA_MVMC_GPU_DEVICE", "0")))
CUDA.allowscalar(false)
include("reference/mvmc150/inputs.jl")

# C uses one SFMT chain, whereas CUDA uses independent XORWOW chains. Replay
# the configurations retained by C to test the estimators and optimizer
# independently of the choice of random generator.
@testset "C mVMC 1.5.0 on fixed configurations" begin
    for model in models
        reference = TOML.parsefile(joinpath(@__DIR__, "reference", "mvmc150", model * ".toml"))
        @testset "$model PhysCal" begin
            fixed_input(model, true) do dir
                data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def");
                    opt_para=joinpath(dir, "zqp_opt.dat"), physcal=true)
                samples = reference["phys"]
                cfg = Int32.(hcat((s["sites"] for s in samples)...))
                expected = hcat((s["values"] for s in samples)...)
                state = gpu_state(data; configurations=cfg)
                work = gpu_observables_workspace(state, data)
                gpu_observables!(state, work)
                # Compare each walker, including direct and factored Green
                # functions. A batch mean alone can hide sign or ordering bugs.
                actual = Array(work.values)
                @test size(actual) == size(expected)
                @test maximum(abs, actual - expected) < 1e-9
                result = gpu_phys_cal!(data; configurations=cfg, nsamples=1, warmup=0, interval=0)
                @test result.status == 0
                @test Array(result.state.configurations) == cfg
                means = vcat(result.energy, result.green_one, result.green_two, result.green_two_ex)
                @test maximum(abs, means - vec(sum(expected; dims=2)) / length(samples)) < 1e-9
            end
        end
        @testset "$model direct SR, max_cutoff=$max_cutoff" for max_cutoff in (false, true)
            fixed_input(model, false; max_cutoff) do dir
                data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
                opt = reference["opt"]
                cfg = Int32.(hcat(opt["sites"]...))
                result = gpu_para_opt!(data; configurations=cfg, nsteps=1, warmup=0, interval=0)
                @test result.status == 0
                @test Array(result.state.configurations) == cfg
                @test abs(only(result.energies) - opt["energy"]) < 1e-9
                # The damped covariance solve amplifies reduction roundoff,
                # particularly for the Heisenberg chain with DSROptStaDel=1e-5.
                key = max_cutoff ? "max_cutoff_parameters" : "parameters"
                @test maximum(abs, result.parameters - opt[key]) < 1e-8
            end
        end
    end
end

@testset "Reject unsupported C 1.5 inputs before CUDA sampling" begin
    ref = joinpath(@__DIR__, "..", "integration", "reference", "mvmc150")
    for (message, definitions) in (
        ("BackFlow", ("BFRange"=>"bf/rangebf.def", "BF"=>"bf/bf.def")),
        ("InUpdateWeight", ("InUpdateWeight"=>"weights.def",)),
        ("N-body", ("NBodyG"=>"nbody.def",)),
        ("N-body", ("NBodyInterAll"=>"nbodyint.def",)),
    )
        fixed_input("hubbard_chain_real", false) do dir
            list = joinpath(dir, "namelist.def")
            open(list, "a") do io
                for (key, file) in definitions
                    cp(joinpath(ref, file), joinpath(dir, basename(file)))
                    println(io, "\n$key ", basename(file))
                end
            end
            @test_throws message GPU.prepared_gpu_data(list)
        end
    end
    gc = joinpath(ref, "gc", "AntiParallel", "inputs", "namelist.def")
    @test_throws "Grand-canonical" GPU.prepared_gpu_data(gc)
    fixed_input("hubbard_chain_real", false) do dir
        path = joinpath(dir, "namelist.def")
        data, _ = GPU.prepared_gpu_data(path)
        cfg = reshape(Int32[0, 1, 2, 3, 4, 5], :, 1)
        data.modpara.reweight = 1
        @test_throws "reweighting" gpu_state(data; configurations=cfg)
        data.modpara.reweight = 0
        data.modpara.dsr_opt_step_dt = -0.01
        @test_throws "Diagonalization" gpu_para_opt!(data; configurations=cfg, nsteps=1)
    end
end
