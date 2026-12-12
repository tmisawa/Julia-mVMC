# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t1 --project=. benchmark/compare_150.jl /path/to/vmc.out /path/to/mvmc
using LinearAlgebra
using MVMCOptimizers

function compare_150(c, rust, mode; samples = 3000, steps = 10, repetitions = 5)
    fixture = joinpath(
        @__DIR__,
        "..",
        "test",
        "integration",
        "reference",
        "hubbard_chain_$mode",
        "inputs",
    )
    mktempdir() do dir
        for impl in ("C", "Rust", "Julia")
            dest = joinpath(dir, impl)
            cp(fixture, dest)
            path = joinpath(dest, "modpara.def")
            write(
                path,
                replace(
                    read(path, String),
                    r"NSROptItrStep +\d+" => "NSROptItrStep $steps",
                    r"NSROptItrSmp +\d+" => "NSROptItrSmp 1",
                    r"NVMCSample +\d+" => "NVMCSample $samples",
                ),
            )
        end
        function external(bin, name)
            cmd = Cmd(`$bin namelist.def initial.def`; dir = joinpath(dir, name))
            run(pipeline(cmd; stdout = devnull))
        end
        jdir = joinpath(dir, "Julia")
        function native()
            run_para_opt_from_namelist(
                joinpath(jdir, "namelist.def");
                nsteps = steps,
                mode,
                initial_def = joinpath(jdir, "initial.def"),
                output_dir = joinpath(jdir, "output"),
            )
        end
        tasks = (() -> external(c, "C"), () -> external(rust, "Rust"), native)
        times = zeros(3, repetitions)
        for trial = 0:repetitions
            for k = 1:3
                i = mod1(k + trial, 3)
                elapsed = @elapsed tasks[i]()
                trial == 0 || (times[i, trial] = elapsed)
            end
        end
        function values(name, file)
            rows = readlines(joinpath(dir, name, "output", file))
            @assert length(rows) == steps
            return [parse(Float64, x) for row in rows for x in split(row)]
        end
        ref = values("C", "zvo_out_001.dat")
        @assert length(ref) == 6steps && all(isfinite, ref)
        println("mode=$mode steps=$steps samples=$samples")
        for (i, name) in enumerate(("C", "Rust", "Julia"))
            data = i == 1 ? ref : values(name, "zvo_out.dat")
            delta = maximum(abs, data - ref)
            elapsed = times[i, :]
            println(
                "$name median=$(sort(elapsed)[cld(repetitions, 2)]) max_abs=$delta times=$elapsed",
            )
            delta <= 1e-8 || error("output mismatch for $name")
        end
    end
end

BLAS.set_num_threads(1)
c, rust = abspath.(ARGS)
println(read(`$c -v`, String))
for mode in (:real, :cmp)
    compare_150(c, rust, mode)
end
