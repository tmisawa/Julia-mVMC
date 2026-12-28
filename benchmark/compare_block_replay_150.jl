# Compare complete optimization trajectories, including the C sampler's
# accumulated roundoff. For guarded updates see compare_blocked_150.jl.
include("compare_standard_150.jl")

function compare_large_chain(binary)
    println("Running Hubbard/L128")
    flush(stdout)
    mktempdir() do dir
        c, jl = joinpath(dir, "C"), joinpath(dir, "Julia")
        cp(joinpath(@__DIR__, "cuda", "inputs", "hubbard_chain_L128"), c)
        path = joinpath(c, "modpara.def")
        write(path, replace(read(path, String),
            r"(?m)^NSROptItrStep\s+.*$" => "NSROptItrStep 5",
            r"(?m)^NSROptItrSmp\s+.*$" => "NSROptItrSmp 1"))
        cp(c, jl)
        mkpath(joinpath(c, "output"))
        run(pipeline(Cmd(`$binary -e namelist.def`; dir=c); stdout=devnull))
        return compare_optimization(c, jl, joinpath(jl, "namelist.def"); exact=true)
    end
end

function replay_main(args)
    length(args) >= 2 || error("Pass the mVMC checkout, block width and optional sample names")
    source = abspath(args[1])
    binary = abspath(get(ENV, "MVMC_150_BIN", joinpath(source, "build", "src", "mVMC", "vmc.out")))
    isfile(binary) || error("Set MVMC_150_BIN to a blocked C executable")
    width = parse(Int, args[2])
    cases = (STANDARD_150..., "Hubbard/L128")
    samples = length(args) == 2 ? cases : args[3:end]
    all(in(cases), samples) || error("Choose from $(join(cases, ", "))")
    width == 1 && any(!=("Hubbard/L128"), samples) &&
        error("Use width 2 or larger for Standard examples with two-electron moves")
    BLAS.set_num_threads(1)
    withenv("OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1",
            "VMC_BLOCK_UPDATE_SIZE"=>string(width)) do
        MVMCOptimizers.with_c_block_replay(width) do
            steps = 0
            for sample in samples
                steps += sample == "Hubbard/L128" ? compare_large_chain(binary) :
                    compare_standard(source, binary, sample; exact=true)
            end
            println("Replayed $(length(samples)) cases over $steps SR steps at width $width")
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && replay_main(ARGS)
