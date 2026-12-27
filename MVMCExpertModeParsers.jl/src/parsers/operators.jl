# Fixed-width files count physical lines. N-body and anomalous files skip
# blank lines and full-line comments after the five-line header (readdef.c).
function checked_operator_lines(path, kind)
    lines = readlines(path)
    length(lines) >= 5 || error("$kind requires a five-line header")
    header = split(lines[2])
    length(header) == 2 || error("invalid $kind count header")
    declared = tryparse(Cint, header[2]; base=10)
    !isnothing(declared) && declared >= 0 || error("invalid $kind count")
    rows = 6:length(lines)
    anomalous = kind in ("AnomalousTerm", "AnomalousG")
    if anomalous
        header[1] == "N$kind" || error("expected N$kind count header")
        # GetInfoAnomalousTerm and GetInfoAnomalousG skip the body at zero.
        iszero(declared) && return lines, 6:5
    end
    if anomalous || kind in ("NBodyG", "NBodyInterAll")
        rows = filter(rows) do i
            line = lstrip(lines[i])
            !isempty(line) && !startswith(line, '#')
        end
    end
    declared == length(rows) ||
        error("$kind declared $declared rows, found $(length(rows))")
    return lines, rows
end

function read_interaction_rows(path, kind, nsite, ::Type{T}) where {T}
    lines, rows = checked_operator_lines(path, kind)
    nindices = T === CoulombIntraTerm ? 1 : 2
    terms = T[]
    sizehint!(terms, length(rows) * (T === PairHopTerm ? 2 : 1))
    for line in rows
        row = split(lines[line])
        length(row) == nindices + 1 || error("invalid $kind row at line $line")
        sites = ntuple(k -> parse(Int, row[k]), nindices)
        all(i -> 0 <= i < nsite, sites) || error("invalid $kind site at line $line")
        value = parse(Float64, row[end])
        isfinite(value) || error("nonfinite $kind coefficient at line $line")
        push!(terms, T(sites..., value))
        # ReadPairHopValue stores each input bond immediately followed by its reverse.
        T === PairHopTerm && push!(terms, T(sites[2], sites[1], value))
    end
    return terms
end

function read_operator_rows(path, kind, nsite)
    lines, rows = checked_operator_lines(path, kind)
    variable = kind in ("NBodyG", "NBodyInterAll")
    coefficient = kind in ("Trans", "InterAll", "NBodyInterAll")
    fixed = kind in ("Trans", "OneBodyG") ? 1 : 2
    terms = NBodyTerm[]
    for line in rows
        fields = split(lines[line])
        isempty(fields) && error("empty $kind row at line $line")
        order = variable ? parse(Int, fields[1]) : fixed
        width = length(fields) - variable - 2 * coefficient
        order > 0 && width > 0 && divrem(width, 4) == (order, 0) || error(
            "invalid $kind row at line $line (order $order, $(length(fields)) fields)",
        )
        factors = NTuple{4,Int}[]
        for k = 0:(order-1)
            pair = ntuple(i -> parse(Int, fields[variable+4k+i]), 4)
            i, s, j, t = pair
            0 <= i < nsite && 0 <= j < nsite && s in 0:1 && t in 0:1 ||
                error("invalid $kind site or spin at line $line")
            push!(factors, pair)
        end
        value =
            coefficient ?
            complex(parse(Float64, fields[end-1]), parse(Float64, fields[end])) :
            1.0 + 0.0im
        isfinite(value) || error("nonfinite $kind coefficient at line $line")
        push!(terms, NBodyTerm(factors, value))
    end
    return terms
end

_operator_spin(s) = s == 0 ? :up : :down

function _one_body(term)
    i, s, j, t = only(term.factors)
    return GreenOneTerm(i, j, _operator_spin(s), _operator_spin(t))
end

function _two_body(term)
    (i, s, j, t), (k, u, l, v) = term.factors
    return GreenTwoTerm(
        i,
        j,
        k,
        l,
        _operator_spin(s),
        _operator_spin(t),
        _operator_spin(u),
        _operator_spin(v),
    )
end

function read_update_weights(path)
    lines = readlines(path)
    length(lines) >= 5 || error("incomplete InUpdateWeight header")
    header = split(lines[2])
    length(header) == 2 && header[1] == "NUpdateWeight" || error("expected NUpdateWeight")
    count = parse(Int, header[2])
    1 <= count <= 3 || error("NUpdateWeight must be 1, 2 or 3")
    names = ("Exchange", "LocalSpinFlip", "PairSpinFlip")
    weights = zeros(3)
    seen = falses(3)
    total = 0.0
    for line in @view lines[6:end]
        row = strip(line)
        (isempty(row) || startswith(row, '#')) && continue
        fields = split(row)
        length(fields) == 2 || error("invalid InUpdateWeight row $line")
        index = findfirst(==(fields[1]), names)
        index === nothing && error("unknown update $(fields[1])")
        seen[index] && error("duplicate update $(fields[1])")
        seen[index] = true
        weight = parse(Float64, fields[2])
        weight >= 0 || error("negative or invalid update weight")
        weights[index] = weight
        total += weight
    end
    sum(seen) == count || error("NUpdateWeight count mismatch")
    isfinite(total) && total > 0 || error("total weight must be finite and positive")
    return ntuple(i -> weights[i] / total, 3)
end

function read_anomalous(path, interaction, nsite)
    kind = interaction ? "AnomalousTerm" : "AnomalousG"
    lines, rows = checked_operator_lines(path, kind)
    terms = AnomalousTerm[]
    for line in rows
        row = split(lines[line])
        length(row) == (interaction ? 7 : 5) || error("Invalid anomalous operator row")
        create = Bool(parse(Int, row[1]))
        ij = ntuple(k -> parse(Int, row[k+1]), 4)
        i, s, j, t = ij
        0 <= i < nsite && 0 <= j < nsite && s in 0:1 && t in 0:1 ||
            error("Invalid anomalous site or spin")
        i == j && s == t && error("Anomalous operator repeats a spin orbital")
        value =
            interaction ? complex(parse(Float64, row[6]), parse(Float64, row[7])) : 1.0+0im
        isfinite(value) || error("Nonfinite anomalous coefficient")
        push!(terms, AnomalousTerm(create, ij, value))
    end
    if interaction
        iseven(length(terms)) || error("AnomalousTerm requires adjacent adjoint pairs")
        for k = 1:2:length(terms)
            a, b = terms[k], terms[k+1]
            i, s, j, t = a.indices
            a.create != b.create && (j, t, i, s) == b.indices && abs(a.value - conj(b.value)) <= 1e-12 ||
                error("Invalid AnomalousTerm adjoint pair")
        end
    end
    return terms
end

# C GetInfoInterAll checks the two bilinears separately, including for
# general orbitals at fixed magnetization. Grand-canonical antiparallel
# pairing checks the net spin change of the entire product in its solver.
function validate_interall_spins(data::ExpertModeData)
    p = data.modpara
    (p.two_sz == -1 || (p.grand_canonical && data.i_flg_orbital_general == 0)) && return
    for (i, term) in enumerate(data.inter_all_terms)
        (term.spin0 == term.spin1 && term.spin2 == term.spin3) ||
            throw(ArgumentError("spin-changing InterAll row $i requires 2Sz=-1"))
    end
    for term in data.ls_terms
        length(term.factors) == 2 || continue  # LsTrans has one bilinear.
        all(f -> f[2] == f[4], term.factors) ||
            throw(ArgumentError("spin-changing LsInterAll requires 2Sz=-1"))
    end
    return nothing
end
