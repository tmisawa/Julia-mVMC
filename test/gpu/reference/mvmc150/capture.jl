# Optional CPU-only fixture regeneration. See README.md for the C builds.
using TOML
include("inputs.jl")

function reference_binaries(args)
    length(args) == 2 || error("Pass the original and recording mVMC 1.5.0 executables")
    binaries = abspath.(args)
    for binary in binaries
        version = readchomp(`$binary -v`)
        occursin(r"^mVMC version 1\.5\.0(\s|$)", version) || error("Unexpected version: $version")
    end
    return binaries
end

function rows(path)
    return [parse.(Float64, split(line)) for line in eachline(path) if !isempty(strip(line))]
end

function read_observation(dir, i; factored=true)
    suffix = "_" * lpad(i, 3, '0') * ".dat"
    table(name) = rows(joinpath(dir, "output", "zvo_" * name * suffix))
    green(name) = [row[end-1] for row in table(name)]
    extra = factored ? only(table("cisajscktaltex"))[1:2:end] : Float64[]
    return vcat(only(table("out"))[1], green("cisajs"), green("cisajscktalt"), extra)
end

# Sampler recordings also contain the initial state and proposals. Only
# samples saved for measurements start with a nonnegative site number.
saved_sites(records) = Int32.(stack(filter(row -> row[1] >= 0, records)))

function record_samples(dir, original, recording; initial=String[])
    mktempdir() do tmp
        recorded = joinpath(tmp, "recording")
        cp(dir, recorded)
        for (binary, path) in ((original, dir), (recording, recorded))
            mkpath(joinpath(path, "output"))
            command = Cmd(`$binary -e namelist.def $initial`; dir=path)
            withenv("OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1") do
                run(command)
            end
        end
        # Check that the recording hooks left every numerical result
        # byte-for-byte unchanged.
        for file in readdir(joinpath(dir, "output"))
            endswith(file, ".dat") || continue
            occursin(r"time|Timer", file) && continue
            read(joinpath(dir, "output", file)) == read(joinpath(recorded, "output", file)) ||
                error("recording changed $file in $dir")
        end
        return [parse.(Int, split(line)) for line in eachline(joinpath(recorded, "sample-index.txt"))]
    end
end

function with_c_samples(f, model, phys, original, recording; steps=1, max_cutoff=false)
    fixed_input(model, phys; steps, max_cutoff) do dir
        initial = phys ? ["zqp_opt.dat"] : isfile(joinpath(dir, "initial.def")) ? ["initial.def"] : String[]
        cfg = record_samples(dir, original, recording; initial)
        @assert length(cfg) == (phys ? 8 : 32 * steps)
        return f(dir, cfg)
    end
end

function capture(model, phys, original, recording; max_cutoff=false)
    with_c_samples(model, phys, original, recording; max_cutoff) do dir, cfg
        if phys
            return [Dict("sites"=>cfg[i], "values"=>read_observation(dir, i)) for i in eachindex(cfg)]
        end
        zqp = only(rows(joinpath(dir, "output", "zqp_opt.dat")))
        if max_cutoff
            info = last(readlines(joinpath(dir, "output", "zvo_SRinfo.dat")))
            parse(Int, split(info)[2]) == 1 || error("Expected one active SR parameter for $model")
        end
        return Dict("sites"=>cfg, "energy"=>zqp[1], "parameters"=>zqp[7:3:end])
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    original, recording = reference_binaries(ARGS)
    for model in models
        phys = capture(model, true, original, recording)
        opt = capture(model, false, original, recording)
        cutoff = capture(model, false, original, recording; max_cutoff=true)
        @assert cutoff["sites"] == opt["sites"] && cutoff["energy"] == opt["energy"]
        opt["max_cutoff_parameters"] = cutoff["parameters"]
        open(joinpath(@__DIR__, model * ".toml"), "w") do io
            TOML.print(io, Dict("opt"=>opt, "phys"=>phys); sorted=true)
        end
    end
end
