# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t1 --project=. benchmark/compare_grand_canonical.jl /path/to/vmc.out
using LinearAlgebra
using MVMCOptimizers

include("../test/integration/backflow_inputs.jl")

function compare_gc(c, name; repetitions = 5, backflow = false)
    root =
        joinpath(@__DIR__, "..", "test", "integration", "reference", "mvmc150", "gc", name)
    mktempdir() do dir
        if backflow
            (; input, list, initial, mode) = prepare_backflow(dir, name, 1)
            opt_para = initial
            files = ["zvo_$(table)_001.dat" for table in ("out", "cisajs", "cisajscktalt")]
        else
            input = joinpath(dir, "inputs")
            cp(joinpath(root, "inputs"), input)
            list = joinpath(input, "namelist.def")
            mode = name=="APBC_chain" ? :fsz : :cmp
            opt_para = joinpath(input, "initial.def")
            files = readdir(joinpath(root, "expected"))
        end
        output_dir = joinpath(dir, "julia")
        cmd = Cmd(`$c namelist.def initial.def`; dir = input)
        native() = run_phys_cal_from_namelist(list; mode, opt_para, output_dir)
        external() = run(pipeline(cmd; stdout = devnull, stderr = devnull))
        times = zeros(2, repetitions)
        for trial = 0:repetitions
            for i in (iseven(trial) ? (1, 2) : (2, 1))
                t = @elapsed (i==1 ? external() : native())
                trial==0 || (times[i, trial] = t)
            end
        end
        delta = 0.0
        for file in files
            ref = file=="zvo_gc.dat" ? input : joinpath(input, "output")
            numbers(path) = parse.(Float64, split(read(joinpath(path, file), String)))
            delta = max(delta, maximum(abs, numbers(output_dir)-numbers(ref)))
        end
        @assert delta < 1e-9
        println("$name max_abs=$delta")
        for (i, impl) in enumerate(("C", "Julia"))
            ts = times[i, :]
            println("$impl median=$(sort(ts)[cld(repetitions,2)]) times=$ts")
        end
    end
end
BLAS.set_num_threads(1)
c = abspath(only(ARGS))
println(read(`$c -v`, String))
for name in
    ("AntiParallel", "MomentumProjection", "APBC_chain", "SpinProjection", "S1", "S2")
    compare_gc(c, name)
end
for name in ("real", "cmp", "mom", "fsz", "fixed")
    compare_gc(c, name; backflow = true)
end
