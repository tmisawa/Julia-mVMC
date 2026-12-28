# Run the complete upstream Standard optimizations without changing the checkout.
# See benchmark/README.md for the reference build and invocation.
using LinearAlgebra
using MVMCExpertModeParsers
using MVMCOptimizers

const STANDARD_150 = ("Hubbard/square", "Hubbard/triangular", "Kondo/Chain",
    "Spin/HeisenbergChain", "Spin/HeisenbergSquare", "Spin/Kagome", "Spin/Kitaev")

include("compare_table_150.jl")

function compare_optimization(c, jl, list; exact=false)
    data = parse_expert_mode_files(list)
    steps = data.modpara.nsr_opt_itr_step
    mode = data.i_flg_orbital_general != 0 ? :fsz :
        (MVMCOptimizers.get_all_complex_flag(data) ? :cmp : :real)
    output_dir = joinpath(jl, "output")
    job = run_para_opt_from_namelist(list; mode, nsteps=steps, output_dir)
    job.status == 0 || error("Julia optimization stopped with status $(job.status)")
    for (cfile, jfile, rows) in (("zvo_out_001.dat", "zvo_out.dat", steps),
                                 ("zvo_var_001.dat", "zvo_var.dat", steps),
                                 ("zvo_SRinfo.dat", "zvo_SRinfo.dat", steps),
                                 ("zqp_opt.dat", "zqp_opt.dat", 1))
        compare_table(joinpath(c, "output", cfile), joinpath(output_dir, jfile), rows; exact)
    end
    flush(stdout)
    return steps
end

function compare_standard(source, binary, sample; exact=false)
    input = joinpath(source, "samples", "Standard", sample, "StdFace.def")
    mktempdir() do dir
        println("Running $sample")
        flush(stdout)
        c, jl = mkdir(joinpath(dir, "C")), mkdir(joinpath(dir, "Julia"))
        cp(input, joinpath(c, "stan.in"))
        cp(input, joinpath(jl, "stan.in"))
        run(pipeline(Cmd(`$binary -s stan.in`; dir=c); stdout=devnull))
        # Call the native generator even when vmcdry.out is available on PATH.
        list = generate_standard_inputs(joinpath(jl, "stan.in"); output_dir=jl)
        return compare_optimization(c, jl, list; exact)
    end
end

function main(args)
    isempty(args) && error("Pass the mVMC v1.5.0 checkout and optionally one or more sample names")
    source = abspath(first(args))
    binary = abspath(get(ENV, "MVMC_150_BIN", joinpath(source, "build", "src", "mVMC", "vmc.out")))
    isfile(binary) || error("Set MVMC_150_BIN to the C executable")
    samples = length(args) == 1 ? STANDARD_150 : args[2:end]
    all(in(STANDARD_150), samples) || error("Choose sample names from $(join(STANDARD_150, ", "))")
    BLAS.set_num_threads(1)
    withenv("OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1") do
        steps = sum(sample -> compare_standard(source, binary, sample), samples)
        println("Compared $(length(samples)) Standard examples over $steps SR steps")
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
