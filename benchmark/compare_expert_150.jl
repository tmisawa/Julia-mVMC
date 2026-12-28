# Run the bundled Expert optimizations against one serial, blocked C build.
# Both Julia samplers use the same input and C reference on each run.
include("compare_standard_150.jl")

const EXPERT_150 = ("heisenberg_chain_cmp", "heisenberg_chain_fsz",
                    "heisenberg_chain_real", "hubbard_chain_real")

function compare_parameter_tables(c, jl)
    files(dir) = Set(f for f in readdir(joinpath(dir, "output"))
                     if startswith(f, "zqp_") && endswith(f, "_opt.dat") && f != "zqp_opt.dat")
    names = files(c)
    !isempty(names) && names == files(jl) || error("Parameter file mismatch in $jl")
    for name in sort!(collect(names))
        compare_table(joinpath(c, "output", name), joinpath(jl, "output", name),
                      :indexed; exact=true)
    end
end

function compare_expert(binary, width, sample)
    mktempdir() do dir
        input = joinpath(dirname(@__DIR__), "examples", "inputs", sample)
        c = joinpath(dir, "C")
        cp(input, c)
        mkpath(joinpath(c, "output"))
        args = isfile(joinpath(c, "initial.def")) ? ["namelist.def", "initial.def"] : ["namelist.def"]
        run(pipeline(Cmd(`$binary -e $args`; dir=c); stdout=devnull))
        function check(path)
            println("Running $sample ($path)")
            jl = joinpath(dir, path)
            cp(input, jl)
            steps = compare_optimization(c, jl, joinpath(jl, "namelist.def"); exact=true)
            compare_parameter_tables(c, jl)
            return steps
        end
        steps = check("guarded")
        MVMCOptimizers.with_c_block_replay(width) do
            check("replay")
        end
        return steps
    end
end

function expert_main(args)
    length(args) >= 2 || error("Pass the blocked C executable, block width and optional Expert names")
    binary = abspath(first(args))
    isfile(binary) || error("Missing C executable at $binary")
    occursin(r"^mVMC version 1\.5\.0(\s|$)", readchomp(`$binary -v`)) ||
        error("Expected C mVMC 1.5.0")
    width = parse(Int, args[2])
    2 <= width <= 100 || error("The Expert examples need a block width between 2 and 100")
    samples = length(args) == 2 ? EXPERT_150 : args[3:end]
    all(in(EXPERT_150), samples) || error("Choose from $(join(EXPERT_150, ", "))")
    BLAS.set_num_threads(1)
    withenv("OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1",
            "VMC_BLOCK_UPDATE_SIZE"=>string(width)) do
        steps = sum(sample -> compare_expert(binary, width, sample), samples)
        println("Checked $(length(samples)) Expert cases over $steps SR steps per sampler at width $width")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && expert_main(ARGS)
