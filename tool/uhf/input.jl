# Unlike mVMC, UHF has no sampling parameters and may work with an odd
# number of electrons if no pair-orbital output is requested.
const FILE_KEYS = split(lowercase("""
    ModPara LocSpin Trans CoulombIntra CoulombInter Hund PairHop Exchange
    Gutzwiller Jastrow DH2 DH4 Orbital OrbitalAntiParallel OrbitalParallel
    OrbitalGeneral TransSym InGutzwiller InJastrow InDH2 InDH4 InOrbital
    OneBodyG TwoBodyG TwoBodyGEx InterAll OptTrans InOptTrans Initial
    """))

# ComplexUHF reads ModPara values with %lf before assigning integer
# settings. Definition headers and site indices still require integers.
function modpara_integer(key, field)
    value = trunc(finite_number(field))
    typemin(Cint) <= value <= typemax(Cint) ||
        error("UHF setting $key is outside the C integer range")
    return Int(value)
end

function keywords(path; directory=nothing)
    entries = Dict{String,String}()
    for (lineno, line) in enumerate(eachline(path))
        fields = split(first(split(line, '#'; limit=2)))
        isempty(fields) && continue
        key = lowercase(fields[1])
        if isnothing(directory)
            startswith(key, "-") && continue
            key in ("model_parameters", "vmc_cal_parameters") && continue
            key == "nelectron" && (key = "ne")
        elseif !(key in FILE_KEYS)
            @warn "Warning: unknown UHF keyword $(fields[1])"
            continue
        end
        length(fields) >= 2 || error("$path:$lineno missing value for $key")
        value = fields[2]
        if !isnothing(directory)
            key == "orbital" && (key = "orbitalantiparallel")
            haskey(entries, key) && error("Duplicate definition for $key")
            value = joinpath(directory, value)
            isfile(value) || error("Missing UHF input file $value")
        elseif key == "2sz" && modpara_integer(key, value) == -1
            # The C reader stops at this record even if another 2Sz follows.
            error("Explicit 2Sz cannot be -1")
        end
        entries[key] = value
    end
    return entries
end

function records(files, key; expected=nothing, flags=false)
    if !haskey(files, key)
        key == "locspin" && error("Missing LocSpin entry")
        return 0, String[]
    end
    path = files[key]
    lines = readlines(path)
    length(lines) >= 5 || error("$path needs a five-line header")
    header = split(lines[2])
    length(header) >= 2 || error("Missing record count in $path")
    count = Int(parse(Cint, header[2]))
    count >= 0 || error("Negative record count in $path")
    rows = filter(!isempty, strip.(lines[6:end]))
    n = something(expected, count)
    # An existing Green function dump can supply just its first NInitial entries.
    key == "initial" && length(rows) > n && resize!(rows, n)
    if flags && length(rows) == n + count
        # Orbital files can end in a block of optimization flags.
        for row in @view rows[n+1:end]
            f = split(row)
            length(f) == 2 && 0 <= parse(Int, f[1]) < count && parse(Int, f[2]) in 0:1 ||
                error("Invalid orbital flag in $path")
        end
        resize!(rows, n)
    end
    length(rows) == n || error("Expected $n records in $path, found $(length(rows))")
    return count, rows
end

function index(field, limit)
    i = parse(Int, field)
    0 <= i < limit || error("Index $i outside [0, $limit)")
    return i+1
end

function spinorbital(fields, offset, n)
    return index(fields[offset], n) + (index(fields[offset+1], 2)-1)*n
end

function finite_number(field)
    x = parse(Float64, field)
    isfinite(x) || error("Expected finite UHF coefficient, got $field")
    return x
end

function coefficient(fields, i)
    length(fields) in (i, i+1) || error("Wrong number of fields in UHF record")
    return complex(finite_number(fields[i]), length(fields) > i ? finite_number(fields[i+1]) : 0.0)
end

function one_body(files, key, n; print_initial=false)
    _, rows = records(files, key)
    matrix = key == "onebodyg" ? nothing : zeros(ComplexF64, 2n, 2n)
    print_initial && println("#[s]output initial Green functions")
    for (k,row) in enumerate(rows)
        fields = split(row)
        length(fields) >= 4 || error("Incomplete $key record")
        i = spinorbital(fields, 1, n)
        j = spinorbital(fields, 3, n)
        if key == "trans"
            matrix[i,j] -= coefficient(fields, 5)
        elseif key == "initial"
            matrix[i,j] = coefficient(fields, 5)
            if print_initial
                @printf("%d %f %f\n", k-1, real(matrix[i,j]), imag(matrix[i,j]))
            end
        elseif length(fields) != 4 || (i <= n) != (j <= n)
            error("UHF OneBodyG must specify a spin-conserving pair")
        end
    end
    print_initial && println("#[e]output initial Green functions")
    return matrix, !isempty(rows)
end

# All input channels lower to products (c†_a c_b)(c†_c c_d). The ordering
# correction δ_bc c†_a c_d applies only to the explicit InterAll channel.
struct Interaction
    a::Int
    b::Int
    c::Int
    d::Int
    value::ComplexF64
    ordered::Bool
end

Interaction(a, b, c, d, value) = Interaction(a, b, c, d, value, false)

function interactions(files, n)
    terms = Interaction[]
    for key in ("coulombintra", "coulombinter", "hund", "exchange", "pairhop", "interall")
        _, rows = records(files, key)
        for row in rows
            f = split(row)
            if key == "interall"
                length(f) in (9,10) || error("Invalid InterAll record")
                a,b,c,d = ntuple(k -> spinorbital(f, 2k-1, n), 4)
                push!(terms, Interaction(a,b,c,d,coefficient(f, 9),true))
                continue
            end
            length(f) == (key == "coulombintra" ? 2 : 3) || error("Invalid $key record")
            i = index(f[1], n)
            v = finite_number(f[end])
            if key == "coulombintra"
                push!(terms, Interaction(i,i,i+n,i+n,v))
                continue
            end
            j = index(f[2], n)
            if key == "coulombinter"
                for a in (i, i+n), b in (j, j+n)
                    push!(terms, Interaction(a,a,b,b,v))
                end
            elseif key == "hund"
                push!(terms, Interaction(i,i,j,j,-v), Interaction(i+n,i+n,j+n,j+n,-v))
            elseif key == "exchange"
                push!(terms, Interaction(i,j,j+n,i+n,v), Interaction(i+n,j+n,j,i,v))
            else
                push!(terms, Interaction(i,j,i+n,j+n,v), Interaction(j,i,j+n,i+n,v))
            end
        end
    end
    return terms
end

struct OrbitalMap
    kind::Symbol
    count::Int
    # Each entry is (spin-orbital i, spin-orbital j, parameter, sign).
    entries::Vector{NTuple{4,Int}}
end

function read_orbitals(files, n, sz)
    ap = haskey(files, "orbitalantiparallel")
    parallel = haskey(files, "orbitalparallel")
    general = haskey(files, "orbitalgeneral")
    general && (ap || parallel) && error("OrbitalGeneral excludes other pairing files")
    parallel && !ap && error("OrbitalParallel requires OrbitalAntiParallel")
    ap && !parallel && sz != 0 && error("Antiparallel pairing requires 2Sz=0")
    (general || parallel) && sz != -1 && isodd(sz) && error("2Sz must be even")
    maps = OrbitalMap[]
    for kind in (:AP, :P, :General)
        key = kind == :AP ? "orbitalantiparallel" : kind == :P ? "orbitalparallel" : "orbitalgeneral"
        haskey(files, key) || continue
        expected = kind == :AP ? n*n : kind == :P ? n*(n-1)÷2 : n*(2n-1)
        count, rows = records(files, key; expected, flags=true)
        entries = NTuple{4,Int}[]
        for row in rows
            f = split(row)
            k = kind == :General ? 5 : 3
            length(f) in (k,k+1) || error("Invalid $key record")
            param = index(f[k], count)
            sign = length(f) == k ? 1 : parse(Int, f[k+1])
            sign in (-1,1) || error("Invalid $key sign")
            if kind == :General
                i, j = spinorbital(f,1,n), spinorbital(f,3,n)
                push!(entries, (i,j,param,sign))
            else
                i, j = index(f[1], n), index(f[2], n)
                if kind == :AP
                    push!(entries, (i,j+n,param,sign))
                else
                    i == j && error("Parallel orbitals require distinct sites")
                    if i > j
                        i, j, sign = j, i, -sign
                    end
                    push!(entries, (i,j,2param-1,sign), (i+n,j+n,2param,sign))
                end
            end
        end
        push!(maps, OrbitalMap(kind, kind == :P ? 2count : count, entries))
    end
    return maps
end

function read_model(namelist, directory)
    files = keywords(namelist; directory)
    haskey(files, "modpara") || error("Missing ModPara entry")
    params = keywords(files["modpara"])
    integer(key, default) = haskey(params, key) ? modpara_integer(key, params[key]) : default
    n = integer("nsite", 0)
    n > 0 || error("Nsite must be positive")
    local_count, rows = records(files, "locspin"; expected=n)
    seen = falses(n)
    spins = 0
    for row in rows
        fields = split(row)
        length(fields) == 2 || error("Invalid LocSpin record")
        i = index(fields[1], n)
        seen[i] && error("Repeated LocSpin site $(i-1)")
        seen[i] = true
        spins += index(fields[2], 2)-1
    end
    spins == local_count || error("NlocalSpin does not match the site flags")
    cond = integer("ncond", -1)
    cond >= -1 || error("Ncond cannot be negative")
    occupied = cond == -1 ? 2*integer("ne",-1) : local_count + cond
    0 < occupied < 2n && occupied >= local_count ||
        error("Expected Ne or Ncond giving 0 < NlocalSpin + Ncond < 2Nsite")
    sz = integer("2sz", -1)
    maps = read_orbitals(files, n, sz)
    isempty(maps) || iseven(occupied) || error("Pair orbitals require an even electron count")
    hopping, _ = one_body(files, "trans", n)
    initial, initialized = one_body(files, "initial", n; print_initial=integer("print", 0) == 1)
    haskey(files, "onebodyg") && one_body(files, "onebodyg", n)
    terms = interactions(files, n)
    mix = finite_number(get(params, "mix", "0.5"))
    steps = integer("iterationmax", 2000)
    steps > 0 || error("IterationMax must be positive")
    eps = 0.1^max(integer("eps", 10), 0)
    noise = 10.0^(-integer("epsslater", 6))
    seed = integer("rndseed", 0)
    data = joinpath(directory, get(params, "cdatafilehead", "zvo"))
    para = joinpath(directory, get(params, "cparafilehead", "zqp"))
    return (; n, occupied, terms, hopping, initial, initialized, maps, mix, steps, eps, noise, seed, data, para)
end
