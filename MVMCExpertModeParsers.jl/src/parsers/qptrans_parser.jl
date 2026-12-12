"""
QPTrans Parser

Parser for qptrans.def files containing quantum projection translation terms.
"""

"""
    parse_qptrans_def(filepath::String) -> ParseResult{Vector{QPTransTerm}}

Parse qptrans.def file from file path.
"""
function parse_qptrans_def(filepath::String)::ParseResult{Vector{QPTransTerm}}
    try
        content = read_def_file(filepath)
        return parse_qptrans_content(content)
    catch e
        return ParseResult{Vector{QPTransTerm}}(false, nothing, "Error reading file: $e", 0)
    end
end

"""
    parse_qptrans_content(content::String) -> ParseResult{Vector{QPTransTerm}}

Parse qptrans.def content from string.
"""
function parse_qptrans_content(content::String)::ParseResult{Vector{QPTransTerm}}
    context = ParsingContext("qptrans.def")
    terms = QPTransTerm[]

    lines = split(content, '\n')

    for (line_num, line) in enumerate(lines)
        context.line_number = line_num
        clean_line_str = clean_line(line)

        if isempty(clean_line_str)
            continue
        end

        tokens = split(clean_line_str)
        if length(tokens) < 2
            continue
        end

        try
            term = parse_qptrans_term(tokens, context)
            if term !== nothing
                push!(terms, term)
            end
        catch e
            push!(context.errors, "Line $line_num: Error parsing QPTrans term: $e")
        end
    end

    success = length(context.errors) == 0
    return ParseResult{Vector{QPTransTerm}}(
        success,
        success ? terms : nothing,
        join(context.errors, "; "),
        context.line_number,
    )
end

"""
    parse_qptrans_term(tokens::AbstractVector{<:AbstractString}, context::ParsingContext) -> Union{QPTransTerm, Nothing}

Parse a single QPTrans term from tokens.
"""
function parse_qptrans_term(
    tokens::AbstractVector{<:AbstractString},
    context::ParsingContext,
)::Union{QPTransTerm,Nothing}
    if length(tokens) < 2
        push!(context.warnings, "Insufficient tokens for QPTrans term")
        return nothing
    end

    # Parse site index
    site = safe_parse_int(tokens[1], -1)

    if site < 0
        push!(context.errors, "Invalid site index: $site")
        return nothing
    end

    # Parse momentum vector (can be 1D, 2D, or 3D)
    momentum = Float64[]
    if length(tokens) >= 2
        for i = 2:length(tokens)
            push!(momentum, safe_parse_float(tokens[i]))
        end
    end

    # Parse phase (optional, default to 0.0)
    phase = 0.0
    if length(tokens) >= 3
        phase = safe_parse_float(tokens[end])
    end

    return QPTransTerm(site, momentum, phase)
end

"""
    parse_qptransidx_def(filepath::String) -> ParseResult{Vector{QPTransTerm}}

Parse qptransidx.def file from file path.
Format: first 5 lines are header, then NQPTrans lines are idx value (ParaQPTrans),
then Nsite * NQPTrans lines are i j itmp itmpsgn (QPTrans indices).
"""
function parse_qptransidx_def(filepath::String)::ParseResult{Vector{QPTransTerm}}
    try
        content = read_def_file(filepath)
        return parse_qptransidx_content(content)
    catch e
        return ParseResult{Vector{QPTransTerm}}(false, nothing, "Error reading file: $e", 0)
    end
end

"""
    parse_qptransidx_content(content::String) -> ParseResult{Vector{QPTransTerm}}

Parse qptransidx.def content from string.
"""
function parse_qptransidx_content(content::String)::ParseResult{Vector{QPTransTerm}}
    try
        lines = readlines(IOBuffer(content))
        projection = _read_projection(lines, "TransSym", 0, false, false)
        terms = _translation_terms(projection.weights)
        return ParseResult{Vector{QPTransTerm}}(true, terms, "", length(lines))
    catch e
        return ParseResult{Vector{QPTransTerm}}(false, nothing, sprint(showerror, e), 0)
    end
end

_translation_terms(weights) = [QPTransTerm(0, Float64[], real(w)) for w in weights]

function _projection_int(tok, path, line, field)
    value = tryparse(Cint, tok; base = 10)
    isnothing(value) && error("$path:$line invalid $field '$tok'")
    return Int(value)
end

# The two tables share the same permutation and sign contract in mVMC 1.5.
# An OptTrans coefficient is real. TransSym also permits an imaginary column.
function _read_projection(lines, path, nsite, antiperiodic, opt)
    keyword = opt ? "NQPOptTrans" : "NQPTrans"
    length(lines) >= 5 || error("$path missing five-line header")
    header = split(lines[2])
    length(header) == 2 && header[1] == keyword || error("$path:2 expected $keyword count")
    count = _projection_int(header[2], path, 2, keyword)
    1 <= count <= typemax(Cint) || error("$path:2 invalid $keyword count")
    # Check the actual number of rows before allocating from untrusted counts.
    size, remainder = divrem(length(lines) - 5, count)
    remainder == 0 && size >= 2 && (nsite == 0 || size == nsite + 1) ||
        error("$path incorrect projection row count")
    nsite = size - 1
    weights = Vector{ComplexF64}(undef, count)
    seen = falses(count)
    for line in 6:(5+count)
        fields = split(lines[line])
        length(fields) == 2 || (!opt && length(fields) == 3) ||
            error("$path:$line invalid projection coefficient row")
        idx = _projection_int(fields[1], path, line, "projection index")
        0 <= idx < count || error("$path:$line projection index out of range")
        seen[idx+1] && error("$path:$line duplicate projection index $idx")
        seen[idx+1] = true
        re = _parse_float_strict(fields[2], path, line, "real part")
        im = length(fields) == 3 ? _parse_float_strict(fields[3], path, line, "imaginary part") : 0.0
        weights[idx+1] = complex(re, im)
    end
    forward = [fill(-1, nsite) for _ in 1:count]
    inverse = [fill(-1, nsite) for _ in 1:count]
    signs = [ones(Int, nsite) for _ in 1:count]
    for line in (6+count):length(lines)
        fields = split(lines[line])
        length(fields) == 4 || (!antiperiodic && length(fields) == 3) ||
            error("$path:$line invalid projection mapping columns")
        idx = _projection_int(fields[1], path, line, "projection index")
        src = _projection_int(fields[2], path, line, "source site")
        dst = _projection_int(fields[3], path, line, "destination site")
        sign = length(fields) == 4 ? _projection_int(fields[4], path, line, "sign") : 1
        0 <= idx < count && 0 <= src < nsite && 0 <= dst < nsite ||
            error("$path:$line projection mapping index out of range")
        sign in (-1, 1) || error("$path:$line sign must be +1 or -1")
        forward[idx+1][src+1] == -1 || error("$path:$line duplicate source $src for projection $idx")
        inverse[idx+1][dst+1] == -1 || error("$path:$line duplicate destination $dst for projection $idx")
        forward[idx+1][src+1] = dst
        inverse[idx+1][dst+1] = src
        antiperiodic && (signs[idx+1][src+1] = sign)
    end
    return (; weights, forward, inverse, signs)
end

function parse_opttrans_def!(data::ExpertModeData, filepath::String)
    p = data.modpara
    p.nsite > 0 || error("OptTrans requires Nsite before $filepath")
    table = _read_projection(readlines(filepath), filepath, p.nsite, p.nmp_trans < 0, true)
    data.n_qp_opt_trans = length(table.weights)
    data.para_qp_opt_trans = table.weights
    data.opt_trans = copy(table.weights)
    data.qp_opt_trans = table.forward
    data.qp_opt_trans_sgn = table.signs
    return data
end
