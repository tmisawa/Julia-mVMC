# Check one-body and direct two-body measurements on a shared C checkpoint.
function verify_checkpoint(dir, binaries, particles, observables)
    path = joinpath(dir, "modpara.def")
    write(path, replace(read(path, String),
        r"(?m)^NVMCCalMode\s+.*$" => "NVMCCalMode 1",
        r"(?m)^NDataQtySmp\s+.*$" => "NDataQtySmp 8",
        r"(?m)^NVMCSample\s+.*$" => "NVMCSample 1"))
    records = record_samples(dir, binaries...; initial=["zqp_opt.dat"])
    cfg = saved_sites(records)
    data, _ = GPU.prepared_gpu_data(joinpath(dir, "namelist.def");
        opt_para=joinpath(dir, "zqp_opt.dat"), physcal=true)
    @test size(cfg) == (particles, 8)
    expected = stack(read_observation(dir, i; factored=false) for i in 1:8)
    @test size(expected) == (observables, 8)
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
    @info "C checkpoint PhysCal" particles observables sample_error mean_error
    @test sample_error < 1e-9
    @test mean_error < 1e-9
end
