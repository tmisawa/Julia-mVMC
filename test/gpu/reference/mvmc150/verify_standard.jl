# First optimization step of the upstream examples, including the sampler.
# See README.md for the serial C build and the sampler recording hooks.
include("verify_sampler.jl")
include("checkpoint.jl")

# (Standard input, electrons, number of energies and Green values per sample)
const standard_cases = (
    ("Hubbard/square", 8, 65),
    ("Hubbard/triangular", 8, 65),
    ("Kondo/Chain", 8, 123),
    ("Spin/HeisenbergChain", 16, 99),
    ("Spin/HeisenbergSquare", 16, 99),
    ("Spin/Kagome", 30, 547),
)

function standard_input(dir, root, model, dry)
    mkdir(dir)
    cp(joinpath(root, "samples", "Standard", model, "StdFace.def"), joinpath(dir, "StdFace.def"))
    run(pipeline(Cmd(`$dry StdFace.def`; dir), stdout=devnull))
    # Preserve the original warm-up, sample count, seed and projection.
    path = joinpath(dir, "modpara.def")
    write(path, replace(read(path, String),
        r"(?m)^NSROptItrStep\s+.*$" => "NSROptItrStep 1",
        r"(?m)^NSROptItrSmp\s+.*$" => "NSROptItrSmp 1"))
end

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
    length(args) == 3 || error("Pass the C source root, original executable and sampler recording executable")
    root = abspath(first(args))
    binaries = reference_binaries(args[2:3])
    dry = joinpath(dirname(first(binaries)), "vmcdry.out")
    isfile(dry) || error("Missing C Standard input generator at $dry")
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
