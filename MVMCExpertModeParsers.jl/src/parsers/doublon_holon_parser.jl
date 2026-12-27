"""
Doublon-Holon Parser

C-compatible parsers for `DH2` / `DH4` (`doublonholon2siteidx.def` /
`doublonholon4siteidx.def`). These files define neighbor index tables; the
projection parameters live in the C `Proj` slice and are stored separately.
"""

function read_dh_indices(content, nsite, neighbors, index_type)
    name = "DH$neighbors"
    nsite > 0 || error("Nsite must be positive before parsing $name")
    lines = split(content, '\n')
    count = index_parameter_count(lines, name)
    values = index_integers(@view lines[6:end])
    width = neighbors + 2
    nrows = nsite * count
    nflags = 2 * (neighbors + 1) * count
    nrows <= length(values) ÷ width && length(values) == width * nrows + 2 * nflags ||
        error("$name expects $nrows neighbor records and $nflags optimization flags")
    indices = [index_type(fill(-1, nsite, neighbors)) for _ in 1:count]
    for row in 1:nrows
        start = (row - 1) * width
        site, idx = values[start+1], values[start+width]
        0 <= site < nsite && 0 <= idx < count || error("Invalid $name index at row $row")
        table = indices[idx+1].neighbors
        table[site+1,1] == -1 || error("Duplicate $name row for index $idx site $site")
        for k in 1:neighbors
            target = values[start+1+k]
            0 <= target < nsite || error("Invalid $name neighbor at row $row")
            table[site+1,k] = target
        end
    end
    flags = @view values[width*nrows+2:2:end]
    all(f -> f in (0,1), flags) || error("$name optimization flags must be 0 or 1")
    return indices, Bool.(flags), _index_complex_flag(lines), length(lines)
end

"""
    parse_doublon_holon_2site_def(filepath::String, nsite::Int)

Parse a C-compatible DH2 definition file. The optimization-table first column
is intentionally ignored, matching C `GetInfoOpt`; file row order controls the
local DH parameter order.
"""
function parse_doublon_holon_2site_def(
    filepath::String,
    nsite::Int,
)::ParseResult{DoublonHolon2SiteDefinition}
    try
        content = read_def_file(filepath)
        return parse_doublon_holon_2site_content(content, nsite)
    catch e
        return ParseResult{DoublonHolon2SiteDefinition}(
            false,
            nothing,
            "Error reading/parsing file: $e",
            0,
        )
    end
end

function parse_doublon_holon_2site_content(
    content::String,
    nsite::Int,
)::ParseResult{DoublonHolon2SiteDefinition}
    try
        indices, flags, complex, last_line = read_dh_indices(content, nsite, 2, DoublonHolon2SiteIndex)
        data = DoublonHolon2SiteDefinition(indices, flags, complex)
        return ParseResult{DoublonHolon2SiteDefinition}(true, data, "", last_line)
    catch e
        return ParseResult{DoublonHolon2SiteDefinition}(false, nothing, sprint(showerror, e), 0)
    end
end

"""
    parse_doublon_holon_4site_def(filepath::String, nsite::Int)

Parse a C-compatible DH4 definition file. The optimization-table first column
is intentionally ignored, matching C `GetInfoOpt`; file row order controls the
local DH parameter order.
"""
function parse_doublon_holon_4site_def(
    filepath::String,
    nsite::Int,
)::ParseResult{DoublonHolon4SiteDefinition}
    try
        content = read_def_file(filepath)
        return parse_doublon_holon_4site_content(content, nsite)
    catch e
        return ParseResult{DoublonHolon4SiteDefinition}(
            false,
            nothing,
            "Error reading/parsing file: $e",
            0,
        )
    end
end

function parse_doublon_holon_4site_content(
    content::String,
    nsite::Int,
)::ParseResult{DoublonHolon4SiteDefinition}
    try
        indices, flags, complex, last_line = read_dh_indices(content, nsite, 4, DoublonHolon4SiteIndex)
        data = DoublonHolon4SiteDefinition(indices, flags, complex)
        return ParseResult{DoublonHolon4SiteDefinition}(true, data, "", last_line)
    catch e
        return ParseResult{DoublonHolon4SiteDefinition}(false, nothing, sprint(showerror, e), 0)
    end
end

"""
    parse_doublon_holon_2site_def(filepath::String)

Deprecated compatibility shim for the pre-DH-1 value-bearing DH2 parser. The
runtime parser is `parse_doublon_holon_2site_def(filepath, nsite)`.
"""
function parse_doublon_holon_2site_def(
    filepath::String,
)::ParseResult{Vector{DoublonHolon2SiteTerm}}
    try
        content = read_def_file(filepath)
        return parse_doublon_holon_2site_content(content)
    catch e
        return ParseResult{Vector{DoublonHolon2SiteTerm}}(
            false,
            nothing,
            "Error reading file: $e",
            0,
        )
    end
end

function parse_doublon_holon_2site_content(
    content::String,
)::ParseResult{Vector{DoublonHolon2SiteTerm}}
    context = ParsingContext("DoublonHolon2Site")
    terms = DoublonHolon2SiteTerm[]

    lines = split(content, '\n')
    for (line_num, line) in enumerate(lines)
        context.line_number = line_num
        clean_line_str = clean_line(line)
        if isempty(clean_line_str) || startswith(clean_line_str, "#")
            continue
        end

        tokens = split(clean_line_str)
        length(tokens) < 4 && continue

        try
            site1 = safe_parse_int(tokens[1], 0)
            site2 = safe_parse_int(tokens[2], 0)
            value = safe_parse_complex(tokens[3], 0.0 + 0.0im)
            is_complex = length(tokens) >= 5 ? safe_parse_int(tokens[5], 0) != 0 : false
            push!(terms, DoublonHolon2SiteTerm(site1, site2, value, is_complex))
        catch e
            push!(
                context.errors,
                "Line $line_num: Error parsing DoublonHolon2Site term: $e",
            )
        end
    end

    success = isempty(context.errors)
    return ParseResult{Vector{DoublonHolon2SiteTerm}}(
        success,
        success ? terms : nothing,
        join(context.errors, "; "),
        context.line_number,
    )
end

"""
    parse_doublon_holon_4site_def(filepath::String)

Deprecated compatibility shim for the pre-DH-1 value-bearing DH4 parser. The
runtime parser is `parse_doublon_holon_4site_def(filepath, nsite)`.
"""
function parse_doublon_holon_4site_def(
    filepath::String,
)::ParseResult{Vector{DoublonHolon4SiteTerm}}
    try
        content = read_def_file(filepath)
        return parse_doublon_holon_4site_content(content)
    catch e
        return ParseResult{Vector{DoublonHolon4SiteTerm}}(
            false,
            nothing,
            "Error reading file: $e",
            0,
        )
    end
end

function parse_doublon_holon_4site_content(
    content::String,
)::ParseResult{Vector{DoublonHolon4SiteTerm}}
    context = ParsingContext("DoublonHolon4Site")
    terms = DoublonHolon4SiteTerm[]

    lines = split(content, '\n')
    for (line_num, line) in enumerate(lines)
        context.line_number = line_num
        clean_line_str = clean_line(line)
        if isempty(clean_line_str) || startswith(clean_line_str, "#")
            continue
        end

        tokens = split(clean_line_str)
        length(tokens) < 5 && continue

        try
            site1 = safe_parse_int(tokens[1], 0)
            site2 = safe_parse_int(tokens[2], 0)
            site3 = safe_parse_int(tokens[3], 0)
            site4 = safe_parse_int(tokens[4], 0)
            value = safe_parse_complex(tokens[5], 0.0 + 0.0im)
            is_complex = length(tokens) >= 6 ? safe_parse_int(tokens[6], 0) != 0 : false
            push!(
                terms,
                DoublonHolon4SiteTerm(site1, site2, site3, site4, value, is_complex),
            )
        catch e
            push!(
                context.errors,
                "Line $line_num: Error parsing DoublonHolon4Site term: $e",
            )
        end
    end

    success = isempty(context.errors)
    return ParseResult{Vector{DoublonHolon4SiteTerm}}(
        success,
        success ? terms : nothing,
        join(context.errors, "; "),
        context.line_number,
    )
end
