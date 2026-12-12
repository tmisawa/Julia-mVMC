# mpiexec 配下で NSRCG=1 の vmc_para_opt! end-to-end path を C rank2
# reference と比較する worker。
# 使い方: julia --project=<workspace> test/mpi/mpi_srcg_e2e_smoke.jl <output_dir>
using Test
using MPI
using MVMCOptimizers

const refdir = joinpath(@__DIR__, "..", "integration", "reference",
                        "heisenberg_chain_real_nsrcg")
const fixture = joinpath(refdir, "inputs", "namelist.def")
const outdir = ARGS[1]
const expected_ncols = 6
const tol_default = 1e-10
const tol_loose = 1e-9
const loose_cols = (3, 4)
# Same tolerance class as the serial NSRCG=1 parameter gate: truncated SR-CG is
# sensitive to BLAS/reduction order even when the energy row remains tight.
const nsrcg_param_tol = 1e-2

function parse_zvo_row(path)
    row = parse.(Float64, split(strip(readline(path))))
    @test length(row) == expected_ncols
    return row
end

include(joinpath(@__DIR__, "..", "restart_triplets.jl"))

function parse_complex_pairs(path)
    vals = parse.(Float64, split(read(path, String)))
    @test iseven(length(vals))
    return [ComplexF64(vals[2*i-1], vals[2*i]) for i = 1:div(length(vals), 2)]
end

try
    result = MVMCOptimizers.run_para_opt_from_namelist(
        fixture; nsteps = 1, nsmp = 1, mode = :real, output_dir = outdir)

    if isempty(result.zvo_first_n)
        @test isnan(result.final_energy_per_site)
        println("srcg-e2e worker: non-root rank ok")
    else
        @test result.status == 0
        @test length(result.zvo_first_n) == 1

        ours_vals = parse.(Float64, split(strip(result.zvo_first_n[1])))
        ref_vals = parse_zvo_row(joinpath(refdir, "zvo_out_mpi2_first1.dat"))
        @test length(ours_vals) == expected_ncols
        for j in eachindex(ours_vals)
            tol = j in loose_cols ? tol_loose : tol_default
            @test abs(ours_vals[j] - ref_vals[j]) <= tol
        end

        @test strip.(readlines(joinpath(outdir, "zvo_SRinfo.dat"))) ==
              strip.(readlines(joinpath(refdir, "zvo_SRinfo_mpi2_1step.dat")))

        # NSROptItrSmp=1: E/E², then unique Para (two projection, 12 orbital).
        c_pairs = parse_complex_pairs(joinpath(refdir, "zqp_opt_mpi2_1step.dat"))
        julia_pairs = read_restart_triplets(joinpath(outdir, "zqp_opt.dat"))
        @test length(c_pairs) == 2 + 14
        @test length(julia_pairs) == length(c_pairs)
        if length(julia_pairs) == length(c_pairs) == 16
            @test abs(julia_pairs[1] - c_pairs[1]) <= tol_default
            @test abs(julia_pairs[2] - c_pairs[2]) <= tol_loose
            @test maximum(abs.(julia_pairs[3:4] .- c_pairs[3:4])) <= tol_default
            @test maximum(abs.(julia_pairs[5:end] .- c_pairs[5:end])) <= nsrcg_param_tol
        end

        println("srcg-e2e worker: root rank ok")
    end
catch err
    @error "mpi_srcg_e2e_smoke worker failed" exception = (err, catch_backtrace())
    if MPI.Initialized() && !MPI.Finalized()
        MPI.Abort(MPI.COMM_WORLD, 1)
    end
    rethrow()
end
