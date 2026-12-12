# julia -t1 --project=. benchmark/cpu_l128/compare_150.jl vmc.out mvmc inputs [steps reps opt|phys|both]
using MVMCOptimizers, LinearAlgebra, Statistics

function compare_l128(c, rust, root, workload, steps, reps)
    opt = workload == "opt"
    mktempdir() do dir
        for impl in ("C", "Rust", "Julia")
            input = joinpath(dir, impl)
            cp(joinpath(root, workload), input)
            params = joinpath(input, "modpara.def")
            write(
                params,
                replace(
                    read(params, String),
                    r"NSROptItrStep +\d+"=>"NSROptItrStep $steps",
                ),
            )
        end
        function external(bin, name)
            args = opt ? ["namelist.def"] : ["namelist.def", "zqp_opt.dat"]
            cmd = Cmd(`$bin $args`; dir = joinpath(dir, name))
            run(pipeline(cmd; stdout = devnull))
        end
        function native()
            input = joinpath(dir, "Julia")
            list = joinpath(input, "namelist.def")
            output_dir = joinpath(input, "output")
            result = if opt
                run_para_opt_from_namelist(list; nsteps = steps, mode = :real, output_dir)
            else
                run_phys_cal_from_namelist(
                    list;
                    opt_para = joinpath(input, "zqp_opt.dat"),
                    mode = :real,
                    output_dir,
                )
            end
            @assert result.status==0
        end
        tasks = (() -> external(c, "C"), () -> external(rust, "Rust"), native)
        times = zeros(3, reps)
        for trial = 0:reps
            for k = 1:3
                i = mod1(k+trial, 3)
                elapsed = @elapsed tasks[i]()
                println("$workload trial=$trial impl=$i seconds=$elapsed")
                flush(stdout)
                trial==0 || (times[i, trial]=elapsed)
            end
        end
        function table(name, kind)
            file = "zvo_"*kind*(opt && name!="C" ? ".dat" : "_001.dat")
            rows = readlines(joinpath(dir, name, "output", file))
            @assert length(rows)>0
            kind=="out" && @assert length(rows)==(opt ? steps : 1)
            return [parse(Float64, x) for row in rows for x in split(row)]
        end
        for (i, name) in enumerate(("C", "Rust", "Julia"))
            println("$name median=$(median(times[i,:]))")
        end
        for kind in (opt ? ("out",) : ("out", "cisajs", "cisajscktalt"))
            ref = table("C", kind)
            for name in ("Rust", "Julia")
                data = table(name, kind)
                delta = maximum(abs, data-ref)
                println("$name $kind max_abs=$delta")
                @assert delta <= 1e-8
            end
        end
    end
end

BLAS.set_num_threads(1)
c, rust, root = abspath.(ARGS[1:3])
steps = parse(Int, get(ARGS, 4, "20"))
reps = parse(Int, get(ARGS, 5, "3"))
workload = get(ARGS, 6, "both")
@assert steps>0 && reps>0 && workload in ("opt", "phys", "both")
for kind in ("opt", "phys")
    workload in (kind, "both") && compare_l128(c, rust, root, kind, steps, reps)
end
