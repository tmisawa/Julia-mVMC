"""
Jastrow Parser

Parser for jastrow.def files containing Jastrow factor terms.
"""

"""
    parse_jastrow_def(filepath::String) -> ParseResult{Vector{JastrowTerm}}

Parse jastrow.def file from file path.
"""
function parse_jastrow_def(filepath::String)::ParseResult{Vector{JastrowTerm}}
    try
        content = read_def_file(filepath)
        return parse_jastrow_content(content)
    catch e
        return ParseResult{Vector{JastrowTerm}}(false, nothing, "Error reading file: $e", 0)
    end
end

"""
    parse_jastrow_content(content::String) -> ParseResult{Vector{JastrowTerm}}

Parse jastrow.def content from string.
"""
function parse_jastrow_content(content::String)::ParseResult{Vector{JastrowTerm}}
    result = parse_jastrow_content_extended(content)
    return ParseResult{Vector{JastrowTerm}}(
        result.success,
        result.terms,
        result.error_message,
        result.line_number
    )
end

"""
    JastrowParseResult

Extended result for Jastrow parsing that includes opt flags.
"""
struct JastrowParseResult
    success::Bool
    terms::Union{Vector{JastrowTerm}, Nothing}
    n_jastrow_idx::Int
    opt_flags::Dict{Int, Int}  # idx -> opt_flag mapping
    is_complex_flag::Bool
    error_message::String
    line_number::Int
end

"""
    parse_jastrow_content_extended(content::String) -> JastrowParseResult

Parse jastrow.def content from string, returning extended result with opt flags.
"""
function parse_jastrow_content_extended(content::String)::JastrowParseResult
    context = ParsingContext("jastrow.def")
    terms = JastrowTerm[]
    opt_flags = Dict{Int, Int}()  # idx -> opt_flag mapping

    lines = split(content, '\n')

    # Skip header lines (first 5 lines) for jastrowidx.def format
    # Format: =============================================
    #         NJastrowIdx          N
    #         ComplexType          flag
    #         =============================================
    #         =============================================
    # Then data lines: site1 site2 idx (Nsite*(Nsite-1) lines), then idx opt_flag (NPara lines)
    IGNORE_LINES_IN_DEF = 5
    start_line = 1

    # Read NJastrowIdx from header (line 2: "NJastrowIdx N")
    n_jastrow_idx = 0
    has_header = false
    if length(lines) > 1
        header_line = clean_line(lines[2])
        tokens = split_def_line(header_line)
        if length(tokens) >= 2 && tokens[1] == "NJastrowIdx"
            n_jastrow_idx = safe_parse_int(tokens[2], 0)
            has_header = true
        end
    end

    # Read ComplexType from header (line 3: "ComplexType flag")
    # This corresponds to C implementation's iComplexFlgJastrow
    complex_type = 0
    if has_header && length(lines) > 2
        complex_type_line = clean_line(lines[3])
        tokens = split_def_line(complex_type_line)
        if length(tokens) >= 2 && tokens[1] == "ComplexType"
            complex_type = safe_parse_int(tokens[2], 0)
        end
    end
    # Convert to boolean: 0 = false (real), != 0 = true (complex)
    is_complex_flag = (complex_type != 0)

    # Check if this looks like jastrowidx.def format (has header)
    if length(lines) > IGNORE_LINES_IN_DEF && has_header
        first_data_line = clean_line(lines[IGNORE_LINES_IN_DEF+1])
        if !isempty(first_data_line)
            tokens = split_def_line(first_data_line)
            # If first data line has at least 3 tokens (site1 site2 idx), skip header
            if length(tokens) >= 3
                start_line = IGNORE_LINES_IN_DEF + 1
            end
        end
    end

    # If no header, process all lines normally (jastrow.def format)
    if !has_header
        start_line = 1
    end

    in_opt_section = false
    for line_num = start_line:length(lines)
        line = lines[line_num]
        context.line_number = line_num
        clean_line_str = clean_line(line)

        if isempty(clean_line_str)
            continue
        end

        tokens = split(clean_line_str)

        if length(tokens) == 2
            if !isempty(terms)
                in_opt_section = true
            else
                continue
            end
        end

        if in_opt_section
            if length(tokens) >= 2
                idx = safe_parse_int(tokens[1], -1)
                opt_flag = safe_parse_int(tokens[2], -1)
                if idx >= 0 && opt_flag >= 0
                    opt_flags[idx] = opt_flag
                end
            end
            continue
        end

        if length(tokens) < 3
            continue
        end

        try
            # Pass is_complex_flag to parse_jastrow_term
            term = parse_jastrow_term(tokens, context, is_complex_flag)
            if term !== nothing
                push!(terms, term)
            end
        catch e
            push!(context.errors, "Line $line_num: Error parsing Jastrow term: $e")
        end
    end

    # If NJastrowIdx is specified and we have more terms, limit to unique idx values
    if n_jastrow_idx > 0 && length(terms) > n_jastrow_idx
        # For now, just take first n_jastrow_idx terms
        terms = terms[1:min(n_jastrow_idx, length(terms))]
    end

    success = length(context.errors) == 0
    return JastrowParseResult(
        success,
        success ? terms : nothing,
        n_jastrow_idx,
        opt_flags,
        is_complex_flag,
        join(context.errors, "; "),
        context.line_number,
    )
end

"""
    parse_jastrow_term(tokens::AbstractVector{<:AbstractString}, context::ParsingContext, is_complex_flag::Bool) -> Union{JastrowTerm, Nothing}

Parse a single Jastrow term from tokens.
For jastrowidx.def format, tokens[3] is the idx, not a value.
The is_complex_flag comes from the ComplexType header in the file.
"""
function parse_jastrow_term(
    tokens::AbstractVector{<:AbstractString},
    context::ParsingContext,
    is_complex_flag::Bool = false,
)::Union{JastrowTerm,Nothing}
    if length(tokens) < 3
        push!(context.warnings, "Insufficient tokens for Jastrow term")
        return nothing
    end

    # Parse site indices
    site1 = safe_parse_int(tokens[1], -1)
    site2 = safe_parse_int(tokens[2], -1)

    if site1 < 0 || site2 < 0
        push!(context.errors, "Invalid site indices: $site1, $site2")
        return nothing
    end

    # Parse third token
    # For jastrowidx.def: this is the idx, not a value
    # For jastrow.def (legacy format): this might be a value
    # Try to parse as integer first (jastrowidx.def format)
    idx = safe_parse_int(tokens[3], -1)

    if idx >= 0
        # This is jastrowidx.def format: site1 site2 idx
        # Value is not specified here, initialize to 0.0
        # The actual value will be set from InJastrow.def or during initialization
        value = ComplexF64(0.0, 0.0)
    else
        # Try to parse as a value (legacy jastrow.def format)
        value = safe_parse_complex(tokens[3])
        # For legacy format, check if value has imaginary part
        # But prefer the is_complex_flag if provided
        if !is_complex_flag && imag(value) != 0.0
            # Fallback to checking value if flag not provided
            is_complex_flag = true
        end
    end

    # Use is_complex_flag from ComplexType header (C implementation's iComplexFlgJastrow)
    # This matches C implementation: ComplexType 0 = real, ComplexType != 0 = complex
    return JastrowTerm(site1, site2, value, is_complex_flag)
end

"""
    build_jastrow_idx_matrix(filepath::String, nsite::Int) -> Tuple{Matrix{Int}, Int}

Build the JastrowIdx matrix from jastrowidx.def file.
Returns (jastrow_idx_matrix, n_jastrow_idx).
The matrix has size (nsite, nsite) where jastrow_idx[site1+1, site2+1] = idx.
"""
function build_jastrow_idx_matrix(filepath::String, nsite::Int)::Tuple{Matrix{Int},Int}
    if nsite <= 0
        return (Matrix{Int}(undef, 0, 0), 0)
    end

    # Initialize with -1 (invalid index)
    jastrow_idx = fill(-1, nsite, nsite)
    n_jastrow_idx = 0

    try
        content = read_def_file(filepath)
        lines = split(content, '\n')

        # Read NJastrowIdx from header (line 2: "NJastrowIdx N")
        if length(lines) > 1
            header_line = clean_line(lines[2])
            tokens = split_def_line(header_line)
            if length(tokens) >= 2 && tokens[1] == "NJastrowIdx"
                n_jastrow_idx = safe_parse_int(tokens[2], 0)
            end
        end

        # Skip header lines (first 5 lines)
        IGNORE_LINES_IN_DEF = 5

        for line_num = (IGNORE_LINES_IN_DEF+1):length(lines)
            line = lines[line_num]
            clean_line_str = clean_line(line)

            if isempty(clean_line_str)
                continue
            end

            tokens = split(clean_line_str)

            # Skip 2-column lines (idx opt_flag format)
            if length(tokens) == 2
                break
            end

            if length(tokens) < 3
                continue
            end

            # Parse site1 site2 idx
            site1 = safe_parse_int(tokens[1], -1)
            site2 = safe_parse_int(tokens[2], -1)
            idx = safe_parse_int(tokens[3], -1)

            if site1 >= 0 && site1 < nsite && site2 >= 0 && site2 < nsite && idx >= 0
                # Store both directions for symmetric access
                jastrow_idx[site1+1, site2+1] = idx
                jastrow_idx[site2+1, site1+1] = idx  # Symmetric
            end
        end

    catch e
        @warn "Error building JastrowIdx matrix: $e"
    end

    return (jastrow_idx, n_jastrow_idx)
end

"""
    jastrow_idx_matrix_c_contract(content::AbstractString, nsite::Int, n_jastrow_idx::Int)
        -> Matrix{Int}

Strict reader of the jastrowidx.def body, C mVMC 1.4.0 `GetInfoJastrow`
(`readdef.c:2477-2587`). After the five header lines C reads exactly
`Nsite*(Nsite-1)` integer triples `i j n` and then the `idx flag` pairs:

- `i != j`, `0 <= i, j < Nsite` and `0 <= n < NJastrowIdx`;
- every directed pair `(i, j)` exactly once (no duplicates, none missing);
- `(i, j)` and `(j, i)` carry the same class;
- exactly `NJastrowIdx` opt-flag rows follow (`GetInfoOpt` count).

Returns the symmetric table (`-1` on the diagonal, 0-based classes); throws an
`ErrorException` naming the first violation, where C reports `ReadDefFileError`.
1.3.0 accepted inconsistent, duplicated or incomplete tables silently.
"""
function jastrow_idx_matrix_c_contract(
    content::AbstractString,
    nsite::Int,
    n_jastrow_idx::Int,
)::Matrix{Int}
    nsite > 0 || error("Jastrow: Nsite must be positive before reading jastrowidx.def")
    table = fill(-1, nsite, nsite)
    n_jastrow_idx > 0 || return table
    lines = split(content, '\n')
    IGNORE_LINES_IN_DEF = 5
    length(lines) >= IGNORE_LINES_IN_DEF || error("Jastrow: missing header lines")
    expected = nsite * (nsite - 1)
    UNREAD = -2
    directed = [i == j ? -1 : UNREAD for i = 1:nsite, j = 1:nsite]

    # Parse the Nsite*(Nsite-1) three-column rows directly. The former version
    # flattened every token into one 49k-element String vector and allocated a
    # temporary per row; this keeps only the current line's three substrings.
    line_idx = IGNORE_LINES_IN_DEF + 1
    row = 0
    while row < expected
        line_idx <= length(lines) ||
            error("Jastrow: failed to read Jastrow row $(row + 1)")
        clean_line_str = clean_line(lines[line_idx])
        line_idx += 1
        isempty(clean_line_str) && continue
        parts = split(clean_line_str)
        length(parts) == 3 ||
            error("Jastrow: failed to read Jastrow row $(row + 1)")
        pi = tryparse(Int, parts[1])
        pj = tryparse(Int, parts[2])
        pn = tryparse(Int, parts[3])
        (pi === nothing || pj === nothing || pn === nothing) &&
            error("Jastrow: failed to read Jastrow row $(row + 1)")
        i, j, n = pi, pj, pn
        i == j && error("Jastrow: [Condition] i neq j at row $(row + 1)")
        (0 <= i < nsite && 0 <= j < nsite) ||
            error("Jastrow: Site index is incorrect at row $(row + 1)")
        0 <= n < n_jastrow_idx ||
            error("Jastrow: class index $n out of range [0, $n_jastrow_idx) at row $(row + 1)")
        directed[i+1, j+1] == UNREAD ||
            error("Jastrow: duplicated pair ($i,$j) at row $(row + 1)")
        directed[i+1, j+1] = n
        a, b = minmax(i, j)
        if table[a+1, b+1] == -1
            table[a+1, b+1] = n
            table[b+1, a+1] = n
        elseif table[a+1, b+1] != n
            error("Jastrow: inconsistent class for pair ($a,$b) at row $(row + 1)")
        end
        row += 1
    end

    # Remaining two-column OptFlag tokens (C GetInfoOpt counts each `%d` read
    # until EOF).
    remaining_tokens = 0
    for li in line_idx:length(lines)
        clean_line_str = clean_line(lines[li])
        isempty(clean_line_str) && continue
        parts = split(clean_line_str)
        remaining_tokens += length(parts)
        all(t -> tryparse(Int, t) !== nothing, parts) ||
            error("Jastrow: invalid opt-flag row")
    end
    n_opt = cld(remaining_tokens, 2)
    n_opt == n_jastrow_idx ||
        error("Jastrow: $n_opt opt-flag rows, expected NJastrowIdx = $n_jastrow_idx")
    return table
end

"""
    parse_jastrow_def_fast(filepath, nsite) -> Union{Nothing, Tuple}

Specialized single-pass reader for the header-bearing `jastrowidx.def` format
(header + Nsite*(Nsite-1) three-column rows + two-column OptFlag rows). Builds
the term vector, the symmetric JastrowIdx table and the OptFlags together.
Returns `nothing` for any other layout, so the generic parser keeps its
diagnostics and legacy-format support.
"""
function parse_jastrow_def_fast(filepath::AbstractString, nsite::Int; spin = false)
    content = read_def_file(filepath)
    lines = split(content, '\n')
    length(lines) >= 5 || return nothing
    header = split(clean_line(lines[2]))
    (length(header) >= 2 && startswith(header[1], spin ? "NSpinJastrowIdx" : "NJastrowIdx")) || return nothing
    n_jastrow_idx = safe_parse_int(header[2], -1)
    n_jastrow_idx >= 0 || return nothing
    is_complex_flag = false
    if length(lines) >= 3
        ct = split(clean_line(lines[3]))
        if length(ct) == 2 && ct[1] == "ComplexType"
            is_complex_flag = safe_parse_int(ct[2], 0) != 0
        end
    end
    expected = spin && n_jastrow_idx == 0 ? 0 : nsite * (nsite - 1)
    table = fill(-1, nsite, nsite)
    directed = fill(false, nsite, nsite)
    terms = Vector{JastrowTerm}(undef, spin ? 0 : expected)
    row = 0
    li = 6
    zero = ComplexF64(0.0, 0.0)
    while row < expected
        li <= length(lines) || return nothing
        parsed = parse_int_tokens_fast(lines[li], 3)
        parsed === nothing && return nothing
        tok, i, j, n, _ = parsed
        li += 1
        tok == 0 && continue
        tok == 3 || return nothing
        (i != j && 0 <= i < nsite && 0 <= j < nsite && 0 <= n < n_jastrow_idx) ||
            return nothing
        directed[i+1, j+1] && return nothing
        directed[i+1, j+1] = true
        a, b = minmax(i, j)
        if table[a+1, b+1] == -1
            table[a+1, b+1] = n
            table[b+1, a+1] = n
        elseif table[a+1, b+1] != n
            return nothing
        end
        spin || (terms[row+1] = JastrowTerm(i, j, zero, is_complex_flag))
        row += 1
    end
    opt_flags = Dict{Int,Int}()
    n_opt_tokens = 0
    for k in li:length(lines)
        parsed = parse_int_tokens_fast(lines[k], 2)
        parsed === nothing && return nothing
        tok, idx, flag, _, _ = parsed
        tok == 0 && continue
        tok == 2 || return nothing
        if spin
            0 <= idx < n_jastrow_idx && !haskey(opt_flags, idx) && flag in (0, 1) || return nothing
        end
        n_opt_tokens += 2
        idx >= 0 && (opt_flags[idx] = flag)
    end
    cld(n_opt_tokens, 2) == n_jastrow_idx || return nothing
    result = JastrowParseResult(
        true, terms, n_jastrow_idx, opt_flags, is_complex_flag, "", length(lines),
    )
    return result, table
end

# Read this block after Gutzwiller and Jastrow so namelist order cannot move
# its flags. Only the symmetric class matrix and dense coefficients are needed.
function read_spinjastrow!(data::ExpertModeData, path::String)
    isfile(path) || error("Required SpinJastrow file not found: $path")
    data.modpara.nsite > 0 || error("SpinJastrow requires Nsite")
    parsed = parse_jastrow_def_fast(path, data.modpara.nsite; spin = true)
    isnothing(parsed) && error("Invalid SpinJastrow definition in $path")
    result, table = parsed
    result.is_complex_flag && error("SpinJastrow requires ComplexType 0")
    data.spinjastrow_idx = table
    data.spinjastrow_params = zeros(ComplexF64, result.n_jastrow_idx)
    layout = projection_layout(data)
    ensure_optimization_flags_size!(data, 2 * layout.n_proj)
    for (idx, flag) in result.opt_flags
        real_idx = 2 * (layout.spinjastrow_offset + idx) + 1
        data.optimization_flags[real_idx] = Bool(flag)
        data.optimization_flags[real_idx+1] = false
    end
end
