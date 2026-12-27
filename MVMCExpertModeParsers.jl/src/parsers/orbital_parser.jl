"""
Orbital Parser

Parser for orbital.def files containing orbital parameter terms.
"""

"""
    parse_orbital_def(filepath::String) -> Tuple{ParseResult{Vector{OrbitalTerm}}, Dict{Int, Int}, Int}

Parse orbital.def file from file path.
Returns orbital terms, OptFlag dictionary (idx -> opt_flag), and the header
declared parameter count (`NOrbitalIdx` / `NOrbitalParallel`). The declared count
is what C reads via `ReadBuffIntCmpFlg` (`iNOrbitalAntiParallel`/`iNOrbitalParallel`),
and is the authoritative parameter count even when some indices are unreferenced.
"""
function parse_orbital_def(
    filepath::String,
)::Tuple{ParseResult{Vector{OrbitalTerm}},Dict{Int,Int},Int}
    try
        content = read_def_file(filepath)
        return parse_orbital_content(content)
    catch e
        return (
            ParseResult{Vector{OrbitalTerm}}(false, nothing, "Error reading file: $e", 0),
            Dict{Int,Int}(),
            0,
        )
    end
end

"""
    parse_orbital_content(content::String) -> Tuple{ParseResult{Vector{OrbitalTerm}}, Dict{Int, Int}, Int}

Parse orbital.def content from string.
Returns orbital terms, OptFlag dictionary (idx -> opt_flag), and the header
declared parameter count (0 for the headerless legacy format, where it falls
back to `max(idx)+1`).
"""
function parse_orbital_content(
    content::String,
)::Tuple{ParseResult{Vector{OrbitalTerm}},Dict{Int,Int},Int}
    context = ParsingContext("orbital.def")
    terms = OrbitalTerm[]

    lines = split(content, '\n')

    declared = orbital_header_count(lines)
    has_header = !isnothing(declared)
    start_line = has_header ? 6 : 1
    is_complex_flag = has_header && _index_complex_flag(lines)

    # Parse all OrbitalIdx entries (3-column lines: site1 site2 idx)
    # Note: orbitalidx.def has N_site * N_site OrbitalIdx entries (256 for 16 sites),
    # followed by NOrbitalIdx OptFlag entries (idx opt_flag format, 2 columns).
    # The NOrbitalIdx value is the number of unique orbital parameters, NOT the number of OrbitalIdx entries.
    processing_orbital_idx = true  # Flag to track if we're still in OrbitalIdx section
    opt_flags = Dict{Int,Int}()  # Store OptFlag: idx -> opt_flag

    for line_num = start_line:length(lines)
        line = lines[line_num]
        context.line_number = line_num
        clean_line_str = clean_line(line)

        if isempty(clean_line_str)
            continue
        end

        tokens = split(clean_line_str)

        # 2-column lines are OptFlag (idx opt_flag format)
        # Once we see 2-column lines after 3-column lines, we're done with OrbitalIdx
        if length(tokens) == 2
            if processing_orbital_idx && !isempty(terms)
                # We've finished OrbitalIdx section, now in OptFlag section
                processing_orbital_idx = false
            end

            # Parse OptFlag: idx opt_flag
            if !processing_orbital_idx
                try
                    parse(Cint, tokens[1]; base=10)
                    opt_flags[length(opt_flags)] = parse(Cint, tokens[2]; base=10)
                catch e
                    push!(context.errors, "Line $line_num: Error parsing OptFlag: $e")
                end
            end
            continue
        end

        if length(tokens) < 3
            continue
        end

        # Only process 3-column lines in OrbitalIdx section
        if !processing_orbital_idx
            continue
        end

        try
            # Pass is_complex_flag to parse_orbital_term
            term = parse_orbital_term(tokens, context, is_complex_flag)
            if term !== nothing
                push!(terms, term)
            end
        catch e
            push!(context.errors, "Line $line_num: Error parsing orbital term: $e")
        end
    end

    # Note: NOrbitalIdx is the number of unique orbital parameters, not the number of OrbitalIdx entries.
    # All OrbitalIdx entries (site pairs) should be parsed, even if there are more than NOrbitalIdx.

    success = length(context.errors) == 0
    result = ParseResult{Vector{OrbitalTerm}}(
        success,
        success ? terms : nothing,
        join(context.errors, "; "),
        context.line_number,
    )
    # Declared parameter count from the header. C reads this directly as
    # iNOrbitalAntiParallel / iNOrbitalParallel (ReadBuffIntCmpFlg), so it is the
    # authoritative count even when some indices are unreferenced by site pairs.
    # Fall back to max(idx)+1 only for the headerless legacy orbital.def format.
    declared_count = if has_header
        declared
    elseif !isempty(terms)
        maximum(t.idx for t in terms) + 1
    else
        0
    end
    return (result, opt_flags, declared_count)
end

"""
    parse_orbital_term(tokens::AbstractVector{<:AbstractString}, context::ParsingContext, is_complex_flag::Bool) -> Union{OrbitalTerm, Nothing}

Parse a single orbital term from tokens.
For orbitalidx.def format, tokens[3] is the orbital index (idx), not a value.
The is_complex_flag comes from the ComplexType header in the file.
"""
function parse_orbital_term(
    tokens::AbstractVector{<:AbstractString},
    context::ParsingContext,
    is_complex_flag::Bool = false,
)::Union{OrbitalTerm,Nothing}
    if length(tokens) < 3
        push!(context.warnings, "Insufficient tokens for orbital term")
        return nothing
    end

    # Parse site indices
    site1 = safe_parse_int(tokens[1], -1)
    site2 = safe_parse_int(tokens[2], -1)

    if site1 < 0 || site2 < 0
        push!(context.errors, "Invalid site indices: $site1, $site2")
        return nothing
    end

    # Parse third token and optional fourth token (sign)
    # For orbitalidx.def: this is the orbital index (idx), not a value
    # For orbital.def (legacy format): this might be a value
    # Try to parse as integer first (orbitalidx.def format)
    idx = safe_parse_int(tokens[3], -1)

    # Parse sign (4th token, optional, default: 1)
    sign = 1
    if length(tokens) >= 4
        sign_parsed = safe_parse_int(tokens[4], 1)
        if sign_parsed == 1 || sign_parsed == -1
            sign = sign_parsed
        end
    end

    if idx >= 0
        # This is orbitalidx.def format: site1 site2 idx [sgn]
        # Value is not specified here, initialize to 0.0
        # The actual value will be set from InOrbital.def or during initialization
        value = ComplexF64(0.0, 0.0)
        # Store idx in OrbitalTerm
        return OrbitalTerm(site1, site2, idx, value, is_complex_flag, sign)
    else
        # Try to parse as a value (legacy orbital.def format)
        value = safe_parse_complex(tokens[3])
        # For legacy format, check if value has imaginary part
        # But prefer the is_complex_flag if provided
        if is_complex_flag
            # Use flag from header
        elseif imag(value) != 0.0
            # Fallback to checking value if flag not provided
            is_complex_flag = true
        end
        # Use is_complex_flag from ComplexType header (C implementation's iComplexFlgOrbital)
        # This matches C implementation: ComplexType 0 = real, ComplexType != 0 = complex
        return OrbitalTerm(site1, site2, 0, value, is_complex_flag, sign)
    end
end

const _orbital_keys = ("Orbital", "OrbitalAntiParallel", "OrbitalParallel", "OrbitalGeneral")

# ReadBuffIntCmpFlg consumes a label and a count. Numbered site rows
# without the five-line header belong to Julia's legacy orbital.def format.
function orbital_header_count(lines)
    length(lines) >= 5 || return nothing
    fields = split_def_line(lines[2])
    length(fields) >= 2 || return nothing
    # A numeric first record can be a legacy site row with no header.
    first_row = split_def_line(lines[1])
    if length(first_row) >= 3 && !isnothing(tryparse(Int, first_row[1]))
        return nothing
    end
    if isempty(first_row) && length(fields) >= 3 && !isnothing(tryparse(Int, fields[1]))
        return nothing
    end
    count = parse(Cint, fields[2]; base=10)
    count > 0 || error("Expected a positive orbital count")
    return Int(count)
end

# GetInfoOpt and GetInfoOptOrbitalParalell read pairs of integers with
# fscanf. The first integer is a label, and the position selects the slot.
function positional_opt_flags(lines, count; strict=true)
    flags = Dict{Int,Int}()
    label = true
    for line in lines, token in eachsplit(clean_line(line))
        value = parse(Cint, token; base=10)
        if !label
            length(flags) < count || error("Too many optimization flags")
            flags[length(flags)] = value
        end
        label = !label
    end
    label || error("Missing optimization flag after label")
    strict && length(flags) != count && error("Expected $count optimization flags")
    return flags
end

function read_indexed_orbitals(path, nsite, parallel; strict)
    content = read_def_file(path)
    lines = split(content, '\n')
    count = orbital_header_count(lines)
    if isnothing(count) || nsite == 0
        strict && error("Orbital calculations require a header and positive Nsite")
        result, flags, declared = parse_orbital_content(content)
        result.success || error(result.error_message)
        return result.data, declared, flags, !isnothing(count) && _index_complex_flag(lines)
    end
    count <= sizeof(content) || error("Orbital count exceeds file size")
    is_complex = _index_complex_flag(lines)
    npairs = parallel ? nsite * (nsite - 1) ÷ 2 : nsite^2
    terms = OrbitalTerm[]
    sizehint!(terms, min(npairs, length(lines)))
    row = 6
    while row <= length(lines) && length(terms) < npairs
        line = lines[row]
        parsed = parse_int_tokens_fast(line, 4)
        isnothing(parsed) && (parsed = parse_int_tokens_fast(clean_line(line), 4))
        isnothing(parsed) && error("Invalid orbital record on line $row")
        tok, s1, s2, idx, sgn = parsed
        tok == 2 && !strict && break # partial file for inspection
        row += 1
        tok == 0 && continue
        tok >= 3 || error("Incomplete orbital pair table")
        0 <= s1 < nsite && 0 <= s2 < nsite && 0 <= idx < count ||
            error("Invalid orbital index on line $(row-1)")
        parallel && s1 >= s2 && error("OrbitalParallel needs upper triangle pairs")
        sign = tok == 4 && sgn == -1 ? -1 : 1
        push!(terms, OrbitalTerm(s1, s2, idx, zero(ComplexF64), is_complex, sign))
    end
    strict && length(terms) != npairs && error("Incomplete orbital pair table")
    flags = positional_opt_flags(@view(lines[row:end]), count; strict)
    return terms, count, flags, is_complex
end

# Keep the flags with the block until all projection/RBM offsets are known.
# The declared width includes slots with no matching pair in the table.
function read_orbital_block!(data, kind, path; strict=false)
    n = data.modpara.nsite
    if kind == "OrbitalGeneral"
        terms, count, flags, is_complex = read_general_orbitals(path, n, data.modpara.nmp_trans < 0)
        data.orbital_terms = terms
        data.modpara.n_orbital_idx = count
        data.i_flg_orbital_general = 1
    else
        parallel = kind == "OrbitalParallel"
        terms, count, flags, is_complex = read_indexed_orbitals(path, n, parallel; strict)
        if parallel
            offset = data.n_orbital_anti_parallel
            # One input parameter contributes both up-up and down-down slots.
            for term in terms, spin in 0:1
                idx = offset + 2 * term.idx + spin
                push!(data.orbital_terms, OrbitalTerm(term.site1, term.site2, idx,
                    term.value, term.is_complex, term.sign))
            end
            flags = Dict(offset + 2 * i + spin => flag for (i,flag) in flags for spin in 0:1)
            data.i_flg_orbital_parallel = 1
            data.modpara.n_orbital_idx = offset + 2 * count
        else
            data.orbital_terms = terms
            data.i_flg_orbital_anti_parallel = 1
            data.modpara.n_orbital_idx = data.n_orbital_anti_parallel = count
        end
    end
    return (; flags, is_complex)
end

# OrbitalGeneral indexes the full spin-orbital matrix. The first four
# columns are two site/spin pairs, even for purely real parameters.
function read_general_orbitals(path,nsite,antiperiodic)
    lines = readlines(path)
    while !isempty(lines) && isempty(strip(last(lines)))
        pop!(lines)
    end
    length(lines) >= 5 || error("Missing OrbitalGeneral header")
    count = parse(Cint, split(lines[2])[2]; base = 10)
    count > 0 || error("OrbitalGeneral requires at least one parameter")
    complex_flag = _index_complex_flag(lines)
    pairs = nsite*(2nsite-1)
    length(lines) >= 5+pairs || error("Incomplete OrbitalGeneral table")
    seen = Set{Tuple{Int,Int}}()
    terms = OrbitalTerm[]
    flattened = !antiperiodic && length(split(lines[6])) == 4
    for line in @view lines[6:5+pairs]
        values = parse.(Int, split(line); base = 10)
        # Preserve Julia's original flattened spin-orbital input.
        if flattened
            length(values)==4 || error("Inconsistent OrbitalGeneral row format")
            a,b,idx,sign = values
            values = (a%nsite,a÷nsite,b%nsite,b÷nsite,idx,sign)
        end
        length(values)==6 || (!antiperiodic && length(values)==5) ||
            error("Invalid OrbitalGeneral columns")
        i,s,j,t,idx = values
        0<=i<nsite && 0<=j<nsite && s in 0:1 && t in 0:1 && 0<=idx<count ||
            error("Invalid OrbitalGeneral index")
        sign = (flattened || antiperiodic) ? values[6] : 1
        abs(sign) == 1 || error("Invalid OrbitalGeneral sign")
        a,b = i+s*nsite,j+t*nsite
        a < b && !((a,b) in seen) || error("Expected a unique upper triangle pair")
        push!(seen,(a,b))
        push!(terms,OrbitalTerm(a,b,idx,zero(ComplexF64),complex_flag,sign))
    end
    rows = @view lines[6+pairs:end]
    if !antiperiodic
        return terms, count, positional_opt_flags(rows, count), complex_flag
    end

    # GetInfoOrbitalGeneralAPOpt uses the explicit index and one pair per row.
    length(rows) == count || error("OrbitalGeneral row count mismatch")
    flags = Dict{Int,Int}()
    for line in rows
        fields = split(line)
        length(fields) == 2 || error("Invalid OrbitalGeneral optimization flag")
        idx,flag = parse.(Int, fields; base = 10)
        0<=idx<count && !haskey(flags, idx) && flag in (0,1) ||
            error("Invalid OrbitalGeneral optimization flag")
        flags[idx] = flag
    end
    return terms, count, flags, complex_flag
end

# C 1.5 GCAntiReadHeader / GCAntiReadOrbitals. Unlike the legacy reader,
# this format has exact block lengths and a mandatory OptFlag permutation.
function read_gc_antiparallel!(data::ExpertModeData, path::String)
    n = data.modpara.nsite
    apbc = data.modpara.nmp_trans < 0
    lines = readlines(path; keep=true)
    for (row, line) in enumerate(lines)
        ncodeunits(line) - endswith(line, '\n') <= 4094 ||
            error("$path:$row GC orbital line too long")
    end
    length(lines) >= 5 || error("$path incomplete GC orbital header")
    function integer(token, row)
        x = tryparse(Int64, token; base=10)
        isnothing(x) && error("$path:$row expected a decimal integer")
        return x
    end
    function header(row)
        fields = split(lines[row])
        length(fields) == 2 || error("$path:$row expected a label and one integer")
        return integer(fields[2], row)
    end
    count = header(2)
    1 <= count <= typemax(Cint) ÷ 2 || error("$path:2 invalid GC orbital count")
    kind = header(3)
    kind in (0, 1) || error("$path:3 ComplexType must be 0 or 1")
    is_complex = kind == 1
    # Check the file length before allocating tables from the declared sizes.
    last_pair = 5 + n*n
    last_flag = last_pair + count
    length(lines) >= last_flag || error("$path incomplete GC orbital table")
    for row in (last_flag+1):length(lines)
        isempty(strip(lines[row])) || error("$path:$row unexpected content after OptFlag")
    end
    terms = Vector{OrbitalTerm}(undef, n*n)
    seen = falses(n, n)
    for row in 6:last_pair
        fields = split(lines[row])
        length(fields) == 4 || (!apbc && length(fields) == 3) ||
            error("$path:$row invalid GC orbital column count")
        i, j, idx = ntuple(k -> integer(fields[k], row), 3)
        0 <= i < n && 0 <= j < n && 0 <= idx < count ||
            error("$path:$row GC orbital index out of range")
        seen[i+1, j+1] && error("$path:$row duplicate GC orbital pair ($i,$j)")
        seen[i+1, j+1] = true
        # A periodic file may include a fourth integer, but its sign is ignored.
        sign = length(fields) == 4 ? integer(fields[4], row) : 1
        # PBC ignores the sign only after checking that it fits a C int.
        typemin(Cint) <= sign <= typemax(Cint) || error("$path:$row GC orbital sign out of range")
        apbc && !(sign in (-1, 1)) && error("$path:$row expected sign +1 or -1")
        terms[row-5] = OrbitalTerm(i, j, idx, zero(ComplexF64), is_complex, apbc ? sign : 1)
    end
    flags = Dict{Int,Int}()
    for row in (last_pair+1):last_flag
        fields = split(lines[row])
        length(fields) == 2 || error("$path:$row expected index and OptFlag")
        idx, flag = integer(fields[1], row), integer(fields[2], row)
        0 <= idx < count && flag in (0, 1) || error("$path:$row invalid GC orbital OptFlag")
        haskey(flags, idx) && error("$path:$row duplicate GC orbital OptFlag $idx")
        flags[idx] = flag
    end
    data.orbital_terms = terms
    data.i_flg_orbital_anti_parallel = 1
    data.modpara.n_orbital_idx = data.n_orbital_anti_parallel = count
    return (; flags, is_complex)
end
