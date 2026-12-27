# Run the complete upstream Standard optimizations without changing the checkout.
# See benchmark/README.md for the reference build and invocation.
using LinearAlgebra
using MVMCExpertModeParsers
using MVMCOptimizers

const STANDARD_150 = ("Hubbard/square", "Hubbard/triangular", "Kondo/Chain",
    "Spin/HeisenbergChain", "Spin/HeisenbergSquare", "Spin/Kagome", "Spin/Kitaev")

function compare_table(reference, actual, expected_rows)
    rows = 0
    differences = 0
    max_error = 0.0
    open(reference) do c
        open(actual) do jl
            while !eof(c) && !eof(jl)
                left, right = readline(c), readline(jl)
                if startswith(left, "#")
                    startswith(right, "#") || error("Missing header in $actual")
                    continue
                end
                rows += 1
                a, b = split(left), split(right)
                length(a) == length(b) > 0 || error("Column count differs in $actual row $rows")
                for col in eachindex(a)
                    x, y = parse(Float64, a[col]), parse(Float64, b[col])
                    isfinite(x) && isfinite(y) || error("Nonfinite value in $actual row $rows column $col")
                    differences += x != y
                    max_error = max(max_error, abs(x - y))
                    isapprox(x, y; atol=1e-8, rtol=1e-8) ||
                        error("$actual row $rows column $col has C=$x Julia=$y")
                end
            end
            eof(c) && eof(jl) || error("File lengths differ for $actual")
        end
    end
    rows == expected_rows || error("Expected $expected_rows rows in $actual, found $rows")
    println("  $(basename(reference))  rows=$rows  unequal=$differences  max_abs=$max_error")
end

function compare_standard(source, binary, sample)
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
        data = parse_expert_mode_files(list)
        steps = data.modpara.nsr_opt_itr_step
        mode = data.i_flg_orbital_general != 0 ? :fsz :
            (MVMCOptimizers.get_all_complex_flag(data) ? :cmp : :real)
        output_dir = joinpath(jl, "output")
        job = run_para_opt_from_namelist(list; mode, nsteps=steps, output_dir)
        job.status == 0 || error("$sample stopped with status $(job.status)")
        for (cfile, jfile, rows) in (("zvo_out_001.dat", "zvo_out.dat", steps),
                                     ("zvo_var_001.dat", "zvo_var.dat", steps),
                                     ("zvo_SRinfo.dat", "zvo_SRinfo.dat", steps),
                                     ("zqp_opt.dat", "zqp_opt.dat", 1))
            compare_table(joinpath(c, "output", cfile), joinpath(output_dir, jfile), rows)
        end
        flush(stdout)
        return steps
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
