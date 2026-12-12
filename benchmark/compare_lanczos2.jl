# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t1 --project=. benchmark/compare_lanczos2.jl /path/to/vmc.out
using LinearAlgebra
using MVMCOptimizers
include(joinpath(@__DIR__, "..", "test", "integration", "lanczos2_inputs.jl"))

function compare_lanczos2(c, name; samples = 256, repetitions = 5, stabilized = false)
    mktempdir() do dir
        (; list, input, mode, opt_para) = prepare_lanczos2(dir, name; samples)
        if stabilized
            open(joinpath(input, "modpara.def"), "a") do io
                println(io, "NLanczosEstimatorMode 1")
            end
        end
        output_dir = joinpath(dir, "native")
        cmd = Cmd(`$c namelist.def $opt_para`; dir = input)
        function native()
            redirect_stdout(devnull) do
                run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
            end
        end
        tasks = (() -> run(pipeline(cmd; stdout = devnull)), native)
        times = zeros(2, repetitions)
        for trial = 0:repetitions
            for i in (iseven(trial) ? (1, 2) : (2, 1))
                t = @elapsed tasks[i]()
                trial == 0 || (times[i, trial] = t)
            end
        end
        function values(dir)
            path = joinpath(dir, stabilized ? "zvo_pl_out_001.dat" : "zvo_ls2_out_001.dat")
            return parse.(Float64, split(last(readlines(path))))
        end
        delta = maximum(abs, values(output_dir)-values(joinpath(input, "output")))
        @assert all(
            isapprox.(
                values(output_dir),
                values(joinpath(input, "output"));
                atol = 1e-8,
                rtol = stabilized ? 1e-9 : 0,
            ),
        )
        println("$name stabilized=$stabilized samples=$samples max_abs=$delta")
        for (i, impl) in enumerate(("C", "Julia"))
            elapsed = times[i, :]
            println("$impl median=$(sort(elapsed)[cld(repetitions,2)]) times=$elapsed")
        end
    end
end

BLAS.set_num_threads(1)
c = abspath(only(ARGS))
println(read(`$c -v`, String))
for name in (
    "hubbard_chain_real",
    "hubbard_chain_cmp",
    "hubbard_projected",
    "heisenberg_chain_real",
    "heisenberg_chain_cmp",
)
    compare_lanczos2(c, name)
    compare_lanczos2(c, name; stabilized = true)
end
