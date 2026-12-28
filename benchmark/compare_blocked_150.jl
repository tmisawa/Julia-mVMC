# Reproduce the SR diagnostics sensitive to delayed Pfaffian arithmetic.
# See benchmark/README.md for the C build and MPI requirements.
using MPI
include("compare_table_150.jl")

function set_parameters!(dir; fields...)
    path = joinpath(dir, "modpara.def")
    text = read(path, String)
    for (key, value) in fields
        pattern = Regex("(?m)^$key[ \\t]+.*\$")
        line = "$key $value"
        text = occursin(pattern, text) ? replace(text, pattern => line) : text * "\n$line\n"
    end
    write(path, text)
end

# The ten-site case follows the upstream RealRBM_sr_reweight input. The
# six-site case uses two hidden units and alternating optimization flags.
function general_rbm!(dir, six_sites)
    hidden, couplings = six_sites ? (2, 6) : (1, 4)
    physical = six_sites ? ["$i $s" for i in 0:5 for s in 0:1] :
                           ["$i $s" for s in 0:1 for i in 0:9]
    pairs = ["$p $k" for p in physical for k in 0:hidden-1]
    list = joinpath(dir, "namelist.def")
    entries = filter(line -> !startswith(strip(line), "GeneralRBM"), readlines(list))
    for (part, labels, count) in (("PhysLayer", physical, 4),
                                  ("HiddenLayer", string.(0:hidden-1), hidden),
                                  ("PhysHidden", pairs, couplings))
        name = "GeneralRBM_$part"
        push!(entries, "$name $name.def")
        open(joinpath(dir, "$name.def"), "w") do io
            println(io, "=====\nClasses $count\nComplexType 0\n=====\n=====")
            for (i, label) in enumerate(labels)
                println(io, label, " ", (i-1) % count)
            end
            for k in 0:count-1
                println(io, k, " ", six_sites ? 1 - k % 2 : 1)
            end
        end
    end
    six_sites && reverse!(entries)
    write(list, join(entries, "\n"), "\n")
    if six_sites
        file = joinpath(dir, "initial.def")
        params = split(read(file, String))
        offset = 3 * (2 + 2 + 5)  # energy, Gutzwiller and Jastrow triples
        rbm = ["$(0.003 * (i%11 - 5)) 0 0" for i in 0:11]
        write(file, join([params[1:offset]; rbm; params[offset+1:end]], " "), "\n")
        set_parameters!(dir; NSPGaussLeg=3, NVMCSample=80, NSplitSize=2, RndSeed=123,
                        DSROptRedCut=0.00001)
    else
        file = joinpath(dir, "orbitalidx.def")
        write(file, replace(read(file, String), r"ComplexType\s+1" => "ComplexType 0"))
        set_parameters!(dir; NVMCWarmUp=4, NVMCSample=40, RndSeed=39157)
    end
    set_parameters!(dir; NneuronGeneral=hidden, reweight=1, NSROptItrStep=4, NSROptItrSmp=2)
end

function compare_blocked(binary, case, width)
    root = dirname(@__DIR__)
    fixture = case == :rbm ? "general_rbm_cmp" : "hubbard_chain_real"
    ranks = case == :chains ? 4 : case == :split ? 2 : 1
    steps = case == :cg ? 1 : 4
    println("Running $case with block width $width and $ranks MPI rank(s)")
    flush(stdout)
    mktempdir() do dir
        c, jl = joinpath(dir, "C"), joinpath(dir, "Julia")
        cp(joinpath(root, "test", "integration", "reference", fixture, "inputs"), c)
        if case == :cg
            set_parameters!(c; NSROptItrStep=1, NSROptItrSmp=1, DSROptStepDt=0.01,
                            NSRCG=2, reweight=1)
        else
            general_rbm!(c, ranks > 1)
            if case == :chains
                set_parameters!(c; NSplitSize=1, NSRCG=1, NSROptCGMaxIter=512)
            end
        end
        cp(c, jl)
        args = ranks > 1 ? ["namelist.def", "initial.def"] : ["namelist.def"]
        tool = joinpath(root, "tool", "vmc.jl")
        native = `$(Base.julia_cmd()) -t1 --project=$root $tool`
        for (dest, exe) in ((c, `$binary`), (jl, native))
            mkpath(joinpath(dest, "output"))
            cmd = `$(MPI.mpiexec()) -n $ranks $exe -e $args`
            run(pipeline(addenv(Cmd(cmd; dir=dest), "VMC_BLOCK_UPDATE_SIZE"=>string(width),
                                "OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1");
                         stdout=devnull))
        end
        for name in ("zvo_SRinfo.dat", "zvo_out_001.dat", "zvo_var_001.dat", "zqp_opt.dat")
            compare_table(joinpath(c, "output", name), joinpath(jl, "output", name),
                          name == "zqp_opt.dat" ? 1 : steps; exact=name == "zvo_SRinfo.dat")
        end
    end
end

function main(args)
    length(args) == 1 || error("Pass the mVMC 1.5.0 executable built with MPI and PFAFFIAN_BLOCKED=ON")
    binary = abspath(only(args))
    isfile(binary) || error("Missing C executable at $binary")
    version = readchomp(`$(MPI.mpiexec()) -n 1 $binary -v`)
    occursin(r"^mVMC version 1\.5\.0(\s|$)", version) || error("Unexpected version: $version")
    for (case, width) in ((:cg, 1), (:cg, 2), (:rbm, 2), (:split, 4), (:chains, 2))
        compare_blocked(binary, case, width)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
