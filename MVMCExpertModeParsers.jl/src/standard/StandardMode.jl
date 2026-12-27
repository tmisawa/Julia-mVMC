# Julia implementation of the mVMC 1.5.0 StdFace input format.
# StdFace copyright (C) 2015 The University of Tokyo, GPL-3.0-or-later.
module StandardMode

using Printf

function read_options(path)
    options = Dict{String,String}()
    for (line, raw) in enumerate(eachline(path))
        # StdFace removes punctuation before splitting on the equals sign.
        # Keep quotes paired and allow the Julia reader's inline comments.
        text = strip(replace(first(split(raw, r"//|#"; limit=2)), r"[:;\\\x08\x0b]" => ""))
        isempty(text) && continue
        pair = match(r"""^("?)([a-zA-Z0-9_' ]+)\1\s*=\s*(?:"([^"]+)"|([^"=]+))$""", text)
        isnothing(pair) && throw(ArgumentError("$path:$line expected keyword = value"))
        key = lowercase(replace(pair[2], " " => ""))
        key == "nelec" && (key = "ncond")
        haskey(options, key) && throw(ArgumentError("$path:$line duplicate $key"))
        value = strip(something(pair[3], pair[4]))
        isempty(value) && throw(ArgumentError("$path:$line expected a value for $key"))
        options[key] = value
    end
    return options
end

function option!(options, name, default)
    raw = pop!(options, lowercase(name), nothing)
    isnothing(raw) && return default
    # TrimSpaceQuote also joins words inside a quoted model, lattice,
    # output mode or prefix and removes spaces in a signed scalar.
    raw = replace(raw, " " => "")
    default isa String && return raw
    value = if default isa Int
        # StoreWithCheckDup_i uses %d, including on decimal spellings.
        digits = match(r"^[+-]?[0-9]+", raw)
        digits === nothing ? nothing : tryparse(Cint, digits.match; base=10)
    else
        tryparse(Float64, raw)
    end
    (isnothing(value) || !isfinite(value)) && throw(ArgumentError("Invalid $name = $raw"))
    return convert(typeof(default), value)
end

include("lattice.jl")
include("spin.jl")
include("wannier.jl")

# Each neighbor shell accepts either a shared coefficient or individual
# directions. Consume shared values once and reject conflicting names.
function bond_parameters!(read!, options, grid, prefix)
    if grid.kind == :ladder
        # Ladder inputs use only directional coefficients, even when
        # the width is one and the transverse bonds do not contribute.
        values = Dict(s => read!(options, prefix * s) for s in ("0", "1", "1'", "2", "2'"))
        return [values[b.suffix] for b in grid.bonds]
    end
    names = map(grid.bonds) do bond
        suffix = bond.suffix
        # The four body diagonals use one coefficient. On pyrochlore,
        # both primed and unprimed bonds belong to the first shell.
        suffix == "''" && return prefix * suffix
        key = grid.kind == :pyrochlore ? prefix : prefix * suffix[2:end]
        shared = haskey(options, key) ||
                 (prefix == "j" && any(axis -> haskey(options, key * axis), SPIN_COMPONENTS))
        return shared ? key : prefix * suffix
    end
    values = Dict(key => read!(options, key) for key in unique(names))
    return [values[key] for key in names]
end

# StdFace accepts t = real,imag, with either component optional. Commas
# belong to the hopping syntax only, including directional and primed t.
function hopping!(options, key)
    raw = pop!(options, key, nothing)
    isnothing(raw) && return 0.0 + 0.0im
    # StdFace tokenizes repeated delimiters as a single comma. Keep a
    # leading empty component for imaginary-only hopping.
    parts = strip.(split(replace(raw, r",(?:\s*,)+" => ","), ','))
    (length(parts) <= 2 && !all(isempty, parts)) ||
        throw(ArgumentError("Invalid $key = $raw"))
    function component(s)
        isempty(s) && return 0.0
        value = tryparse(Float64, s)
        (isnothing(value) || !isfinite(value)) && throw(ArgumentError("Invalid $key = $raw"))
        return value
    end
    return complex(component(parts[1]), length(parts) == 2 ? component(parts[2]) : 0.0)
end

function model_parameters!(options, model, grid)
    field = option!(options, "h", 0.0)
    transverse = complex(option!(options, "Gamma", 0.0), option!(options, "Gamma_y", 0.0)) / 2
    if grid.kind == :wannier90
        return (; field, transverse, wannier_parameters!(options, model, grid)...)
    end
    if model == :spin
        j = bond_parameters!(spin_coupling!, options, grid, "j")
        return (; field, transverse, j, anisotropy=option!(options, "D", 0.0))
    end
    scalar!(options, key) = option!(options, key, 0.0)
    t = bond_parameters!(hopping!, options, grid, "t")
    v = bond_parameters!(scalar!, options, grid, "v")
    u, mu = option!(options, "U", 0.0), option!(options, "mu", 0.0)
    # C mVMC 1.5.0 rejects the J keyword on all ladders, including Kondo.
    j = if model == :kondo
        grid.kind == :ladder ? spin_tensor(0.0, 0.0, 0.0) : spin_coupling!(options, "j")
    end
    return (; field, transverse, t, v, u, mu, j)
end

# StdFace's lattice readers reject some unused couplings explicitly and
# leave others unreferenced. Only match the latter after consuming the
# active couplings, so conflicting shared and directional terms still fail.
function unused_bond(kind, model, key)
    m = match(r"^([jtv])([012]?'{1,2})([xyz]*)$", key)
    isnothing(m) && return false
    family, suffix, component = m.captures
    spin = family == "j"
    isempty(component) || (spin && component in SPIN_COMPONENTS) || return false
    if kind == :ladder
        return suffix in ("0'", "''", "0''", "1''", "2''")
    elseif kind == :kagome
        return endswith(suffix, "''")
    elseif kind == :chain
        suffix in ("1''", "2''") && return true
        return spin ? model != :spin && suffix in ("'", "''") :
                      model == :spin && suffix in ("0'", "''", "0''")
    elseif kind == :square
        suffix == "2''" && return true
        return spin && model != :spin && suffix in ("0'", "1'", "''", "0''", "1''")
    elseif kind == :triangular
        return spin && model != :spin && suffix in ("'", "''")
    elseif kind == :honeycomb
        return spin ? model != :spin && (endswith(suffix, "''") || suffix in ("0'", "1'", "2'")) :
                      model == :spin && endswith(suffix, "''")
    end
    return false
end

function check_unused!(options, model, grid)
    isempty(options) && return
    ignored = String[]
    for key in sort!(collect(keys(options)))
        if grid.kind != :wannier90 && (key in ("lambda", "lambda_j", "lambda_u", "alpha", "doublecounting") ||
                occursin(r"^cutoff_(length_[tuj]|[tuj]([wlh]|_a[012][wlh])?)$", key))
            option!(options, key, key == "doublecounting" ? "" : 0.0)
        elseif !grid.three_dimensional && key in ("hlength", "hx", "hy", "hz", "wz", "lz", "phase2")
            # StdFace_InitSite resets these values for all planar lattices.
            option!(options, key, 0.0)
        elseif unused_bond(grid.kind, model, key)
            startswith(key, "t") ? hopping!(options, key) : option!(options, key, 0.0)
        else
            continue
        end
        push!(ignored, key)
    end
    isempty(options) || throw(ArgumentError("Unsupported Standard keywords: " *
                                             join(sort!(collect(keys(options))), ", ")))
    @warn "mVMC 1.5 ignores these Standard keywords for $(grid.kind) $model" keywords=join(ignored, ", ")
end

function settings(options, input_dir)
    take(name, default) = option!(options, name, default)
    name = lowercase(take("model", ""))
    # The StdFace GC suffix releases Sz while retaining a fixed particle
    # count. Its output omits 2Sz, which the Expert reader defaults to -1.
    free_spin = endswith(name, "gc")
    free_spin && (name = chop(name; tail=2))
    model = if name in ("hubbard", "fermionhubbard")
        :hubbard
    elseif name == "spin"
        :spin
    elseif name in ("kondo", "kondolattice")
        :kondo
    else
        throw(ArgumentError("Expected model Hubbard, Spin or Kondo"))
    end
    grid = lattice_settings!(options, input_dir)
    ncells, sub = length(grid.cells), length(grid.translations)
    # Kondo places all localized spins before the itinerant sites.
    layers = model == :kondo ? 2 : 1
    ncells <= isqrt(typemax(Cint)) ÷ layers ÷ grid.basis ||
        throw(ArgumentError("Nsite² exceeds C index range"))
    n = ncells * grid.basis
    nsite = layers * n
    # One Kondo cell already contains a local spin and an itinerant site.
    nsite >= 2 || throw(ArgumentError("Expected at least two sites"))
    nlocal = model == :hubbard ? 0 : n
    electrons = model == :spin ? 0 : take("Ncond", -1)
    if model != :spin && !(0 < electrons <= 2n)
        throw(ArgumentError("Specify Ncond or nelec in 1:$(2n)"))
    end
    iseven(nlocal + electrons) || throw(ArgumentError("NlocalSpin + Ncond must be even"))
    if model == :spin && !free_spin && !haskey(options, "2sz")
        throw(ArgumentError("Specify 2Sz for the Spin model"))
    end
    two_sz = free_spin ? nothing : take("2Sz", 0)
    max_spin = nlocal + min(electrons, 2n - electrons)
    if !free_spin && two_sz != -1 && !(iseven(two_sz) && abs(two_sz) <= max_spin)
        throw(ArgumentError("Incompatible 2Sz for NlocalSpin and Ncond"))
    end
    parallel = free_spin || two_sz != 0
    update = model == :hubbard ? 0 : model == :spin ? 2 : free_spin ? 3 : 1
    complex_type = take("ComplexType", Int(parallel))
    complex_type in (0, 1) || throw(ArgumentError("Expected ComplexType 0 or 1"))
    output = lowercase(take("OutputMode", "correlation"))
    correlations = if output in ("cor", "corr", "correlation")
        :correlation
    elseif output in ("non", "none", "off")
        :none
    elseif output in ("raw", "all", "full")
        # The two-body file contains every ordered pair of one-body rows.
        # Check its C integer header before generating any files.
        rows = 4 * (nsite^2 - nlocal * (nlocal - 1))
        rows <= isqrt(typemax(Cint)) || throw(ArgumentError("Full TwoBodyG count exceeds C index range"))
        :full
    else
        throw(ArgumentError("Unsupported OutputMode $output"))
    end
    mode = take("NVMCCalMode", 0)
    mode in (0, 1) || throw(ArgumentError("Expected NVMCCalMode 0 or 1"))
    mode == 0 && haskey(options, "ndataqtysmp") &&
        throw(ArgumentError("NDataQtySmp is only used in measurement mode"))
    mode == 1 && haskey(options, "nsroptitrsmp") &&
        throw(ArgumentError("NSROptItrSmp is only used in optimization mode"))
    translations = take("NMPTrans", -1)
    1 <= abs(translations) <= sub || throw(ArgumentError("Expected 1 ≤ abs(NMPTrans) ≤ $sub"))
    steps = take("NSROptItrStep", 1000)
    window = take("NSROptItrSmp", max(1, steps ÷ 10))
    mode == 0 && !(1 <= window <= steps) &&
        throw(ArgumentError("Expected 1 ≤ NSROptItrSmp ≤ NSROptItrStep"))
    head = take("CParaFileHead", "zqp")
    occursin(r"^[a-zA-Z0-9_.-]+$", head) || throw(ArgumentError("Invalid CParaFileHead"))
    parameters = (
        CDataFileHead="zvo", CParaFileHead=head, NVMCCalMode=mode,
        NLanczosMode=take("NLanczosMode", 0), NDataIdxStart=take("NDataIdxStart", 1),
        NDataQtySmp=take("NDataQtySmp", 1), Nsite=nsite, Ncond=electrons, var"2Sz"=two_sz,
        NSPGaussLeg=parallel ? nothing : take("NSPGaussLeg", 8),
        NSPStot=parallel ? nothing : take("NSPStot", 0),
        NMPTrans=translations, NSROptItrStep=steps, NSROptItrSmp=window,
        DSROptRedCut=take("DSROptRedCut", 0.001), DSROptStaDel=take("DSROptStaDel", 0.02),
        DSROptStepDt=take("DSROptStepDt", 0.02), NVMCWarmUp=take("NVMCWarmUp", 10),
        NVMCInterval=take("NVMCInterval", 1), NVMCSample=take("NVMCSample", 1000),
        NExUpdatePath=update, RndSeed=take("RndSeed", 123456789),
        NSplitSize=take("NSplitSize", 1), NStore=take("NStore", 1), NSRCG=take("NSRCG", 0),
    )
    couplings = model_parameters!(options, model, grid)
    check_unused!(options, model, grid)
    return (; model, n, ncells, sub, nsite, nlocal, layers, parallel, grid, complex_type, correlations,
            parameters, couplings)
end

function write_modpara(io, parameters)
    rule = "-"^20
    println(io, rule, "\nModel_Parameters   0\n", rule, "\nVMC_Cal_Parameters\n", rule)
    for (name, value) in pairs(parameters)
        isnothing(value) && continue
        name in (:NVMCCalMode, :NDataIdxStart, :Nsite) && println(io, rule)
        print(io, rpad(string(name), 15))
        if value isa Float64
            @printf(io, "%.10f\n", value)
        else
            println(io, value)
        end
    end
end

function header(io, label, count, description; width=45, complex_type=nothing)
    rule = "="^width
    println(io, rule)
    @printf(io, "%s %10d\n", label, count)
    isnothing(complex_type) || @printf(io, "ComplexType %10d\n", complex_type)
    println(io, rule)
    isnothing(complex_type) && println(io, description)
    println(io, rule)
end

include("definitions.jl")
include("parallel_orbitals.jl")
include("plots.jl")

"""
    generate_standard_inputs(path; output_dir=pwd(), check_hamiltonian=true)

Generate Expert definition files and geometry.dat for a Standard-mode Hubbard,
spin or Kondo model on a chain, ladder, square, triangular, honeycomb, kagome,
orthorhombic, face-centered orthorhombic or pyrochlore lattice.
Write lattice.gp for chains, ladders and planar lattices, or lattice.xsf
for three-dimensional and Wannier90 inputs.
For a Wannier90 Hubbard or spin model, read zvo_geom.dat and the associated
matrices from output_dir if it contains the geometry, otherwise from the
directory containing the Standard input. Also write wan2site.dat and,
when double-counting corrections are enabled, initial.def for UHF.
For nonzero 2Sz or a GC model suffix, include parallel
orbitals and the equivalent general orbital table. GC here denotes unfixed
spin at fixed particle number, distinct from Expert NGrandCanonical.
Return the path to namelist.def. Unimplemented settings are rejected
before writing files. Like vmcdry.out, replace generated files on a rerun.

Set `check_hamiltonian=false` for the vmcdry.out behavior of writing complex
terms with real wave functions and spin-changing InterAll at fixed Sz.
The solver still rejects incompatible combinations when reading these files.
"""
function generate_standard_inputs(path; output_dir=pwd(), check_hamiltonian::Bool=true)
    input_dir = isfile(joinpath(output_dir, "zvo_geom.dat")) ? output_dir : dirname(abspath(path))
    p = settings(read_options(path), input_dir)
    mkpath(output_dir)
    mktempdir(output_dir) do dir
        files = Pair{String,String}[]
        function emit(writer, name, filename)
            open(writer, joinpath(dir, filename), "w")
            push!(files, name => filename)
        end
        emit(io -> write_modpara(io, p.parameters), "ModPara", "modpara.def")
        write_hamiltonian(emit, p; check_hamiltonian)
        p.correlations != :none && write_correlations(emit, p)
        write_variational(emit, p)
        open(io -> write_geometry(io, p), joinpath(dir, "geometry.dat"), "w")
        open(joinpath(dir, "namelist.def"), "w") do io
            for (key, filename) in files
                if key == "OrbitalGeneral"
                    # StdFace supplies this as a commented alternative to
                    # the active Orbital + OrbitalParallel pair.
                    println(io, "# OrbitalGeneral  ", filename)
                else
                    @printf(io, "%16s  %s\n", key, filename)
                end
            end
        end
        names = [last.(files); "geometry.dat"; "namelist.def"]
        if p.grid.three_dimensional
            open(io -> write_xsf(io, p.grid), joinpath(dir, "lattice.xsf"), "w")
            push!(names, "lattice.xsf")
        else
            # Kondo labels refer to the itinerant layer above the local spins.
            open(io -> write_gnuplot(io, p.grid, p.nsite - p.n), joinpath(dir, "lattice.gp"), "w")
            push!(names, "lattice.gp")
        end
        if p.grid.kind == :wannier90
            open(io -> write_wannier_sites(io, p), joinpath(dir, "wan2site.dat"), "w")
            push!(names, "wan2site.dat")
            if !isnothing(p.couplings.correction)
                open(io -> write_wannier_initial(io, p), joinpath(dir, "initial.def"), "w")
                push!(names, "initial.def")
            end
        end
        for name in names
            dest = joinpath(output_dir, name)
            (isdir(dest) || samefile(path, dest)) &&
                throw(ArgumentError("Cannot overwrite $dest"))
        end
        for name in names
            mv(joinpath(dir, name), joinpath(output_dir, name); force=true)
        end
    end
    return joinpath(output_dir, "namelist.def")
end

# Both mVMC executables report the same compatibility version and revision.
function print_mvmc_version(io=stdout)
    root = normpath(@__DIR__, "..", "..", "..")
    revision = try
        strip(read(pipeline(`git -C $root rev-parse --short=8 HEAD`; stderr=devnull), String))
    catch
        "unknown"
    end
    println(io, "Julia-mVMC version 1.5.0 ($revision)")
end

function vmcdry(args; io=stdout, program=PROGRAM_FILE, output_dir=pwd())
    if isempty(args)
        println(io, "Usage: $program StdFace.def")
        return 1
    elseif first(args) in ("-v", "--version")
        print_mvmc_version(io)
    else
        # Like src/mVMC/vmcdry.c, process just the first argument. The
        # standalone generator can produce files for later manual editing.
        generate_standard_inputs(first(args); output_dir, check_hamiltonian=false)
    end
    return 0
end

end # module
