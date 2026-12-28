# (Standard input, electrons, number of energies and Green values per sample)
const standard_cases = (
    ("Hubbard/square", 8, 65),
    ("Hubbard/triangular", 8, 65),
    ("Kondo/Chain", 8, 123),
    ("Spin/HeisenbergChain", 16, 99),
    ("Spin/HeisenbergSquare", 16, 99),
    ("Spin/Kagome", 30, 547),
)

function standard_input(dir, root, model, dry; steps=1)
    mkdir(dir)
    cp(joinpath(root, "samples", "Standard", model, "StdFace.def"), joinpath(dir, "StdFace.def"))
    run(pipeline(Cmd(`$dry StdFace.def`; dir), stdout=devnull))
    # Preserve the original warm-up, sample count, seed and projection.
    path = joinpath(dir, "modpara.def")
    text = read(path, String)
    if isnothing(steps)
        steps = parse(Int, match(r"(?m)^NSROptItrStep\s+(\d+)", text)[1])
    end
    write(path, replace(text,
        r"(?m)^NSROptItrStep\s+.*$" => "NSROptItrStep $steps",
        r"(?m)^NSROptItrSmp\s+.*$" => "NSROptItrSmp 1"))
    return steps
end

function standard_binaries(args)
    length(args) == 3 || error("Pass the C source root, original executable and recording executable")
    root = abspath(first(args))
    binaries = reference_binaries(args[2:3])
    dry = joinpath(dirname(first(binaries)), "vmcdry.out")
    isfile(dry) || error("Missing C Standard input generator at $dry")
    return root, binaries, dry
end
