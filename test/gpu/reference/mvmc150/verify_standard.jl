# First optimization step of the upstream examples, including the sampler.
# See README.md for the serial C build and the sampler recording hooks.
include("verify_sampler.jl")
include("checkpoint.jl")
include("standard_inputs.jl")

function standard_update(dir, records, particles)
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
    sites = saved_sites(records)
    @test size(sites) == (particles, 1000)
    before = only(rows(joinpath(dir, "output", "zvo_var_001.dat")))
    after = only(rows(joinpath(dir, "output", "zqp_opt.dat")))
    result = gpu_para_opt!(data; configurations=sites, nsteps=1, warmup=0, interval=0)
    @test result.status == 0
    @test Array(result.state.configurations) == sites
    energy_error = abs(only(result.energies) - first(before))
    parameter_error = maximum(abs, result.parameters - after[7:3:end])
    @info "Standard direct SR" parameters=length(result.parameters) energy_error parameter_error
    @test energy_error < 1e-9
    @test parameter_error < 1e-8
end

function verify_standard(args)
    root, binaries, dry = standard_binaries(args)
    @testset "C mVMC 1.5.0 Standard $model" failfast=true for (model, particles, observables) in standard_cases
        mktempdir() do tmp
            opt, phys = joinpath(tmp, "opt"), joinpath(tmp, "phys")
            standard_input(opt, root, model, dry)
            cp(opt, phys)
            records = verify_sampler(opt, binaries; samples=1000)
            standard_update(opt, records, particles)
            cp(joinpath(opt, "output", "zqp_opt.dat"), joinpath(phys, "zqp_opt.dat"))
            verify_checkpoint(phys, binaries, particles, observables)
        end
    end
    @testset "Kitaev requires general complex orbitals" begin
        mktempdir() do tmp
            dir = joinpath(tmp, "Kitaev")
            standard_input(dir, root, "Spin/Kitaev", dry)
            @test_throws ArgumentError GPU.prepared_gpu_data(joinpath(dir, "namelist.def"))
        end
    end
end

verify_standard(ARGS)
