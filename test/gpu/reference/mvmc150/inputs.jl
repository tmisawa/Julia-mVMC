# Use existing Expert inputs and checkpoints. Only change the run lengths
# and switch off Lanczos so C and CUDA measure the same observables.
const models = ("hubbard_chain_real", "heisenberg_chain_real", "kondo_chain_real")
const large_input = joinpath(@__DIR__, "..", "..", "..", "..", "benchmark",
                             "cuda", "inputs", "hubbard_chain_L128")

function large_optimization_input(dir, steps)
    cp(large_input, dir)
    path = joinpath(dir, "modpara.def")
    write(path, replace(read(path, String),
        r"(?m)^NSROptItrStep\s+.*$" => "NSROptItrStep $steps",
        r"(?m)^NSROptItrSmp\s+.*$" => "NSROptItrSmp 1"))
end

function fixed_input(f, model, phys; steps=1, max_cutoff=false)
    ref = joinpath(@__DIR__, "..", "..", "..", "integration", "reference", model)
    source = phys ? joinpath(ref, "physcal_ref") : ref
    mktempdir() do tmp
        dir = joinpath(tmp, "case")
        cp(joinpath(source, "inputs"), dir)
        if phys
            cp(joinpath(source, "zqp_opt.dat"), joinpath(dir, "zqp_opt.dat"); force=true)
        end
        path = joinpath(dir, "modpara.def")
        settings = Dict("NLanczosMode"=>0, "NSRCG"=>0, "NSplitSize"=>1,
                        "NDataQtySmp"=>(phys ? 8 : 1), "NVMCSample"=>(phys ? 1 : 32),
                        "NSROptItrStep"=>steps, "NSROptItrSmp"=>1)
        max_cutoff && (settings["DSROptRedCut"] = 1)
        lines = readlines(path)
        for i in eachindex(lines)
            fields = split(lines[i])
            isempty(fields) && continue
            key = first(fields)
            haskey(settings, key) && (lines[i] = "$key $(settings[key])")
        end
        write(path, join(lines, '\n') * "\n")
        return f(dir)
    end
end
