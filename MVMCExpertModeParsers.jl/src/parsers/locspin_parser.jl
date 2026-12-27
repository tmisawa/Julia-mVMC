"""
    parse_locspin_def(file_path; nsite=nothing) -> ParseResult{Vector{LocSpinTerm}}

Read the local spin flags for all sites. Without ModPara, infer the number
of sites from the number of records after the five-line header.
"""
function parse_locspin_def(file_path::String; nsite=nothing)
    content = try
        read_def_file(file_path)
    catch e
        return ParseResult{Vector{LocSpinTerm}}(false, nothing, "Error reading file: $e", 0)
    end
    return parse_locspin_content(content; nsite)
end

function parse_locspin_content(content::String; nsite=nothing)
    Result = ParseResult{Vector{LocSpinTerm}}
    invalid(line, message) = Result(false, nothing, "LocSpin line $line: $message", line)
    lines = readlines(IOBuffer(content); keep=true)
    length(lines) >= 5 || return invalid(1, "Incomplete five-line header")

    # ReadBuffInt accepts any label on line two. Its second token is
    # a complete decimal integer, even when further columns follow.
    header = split(lines[2])
    length(header) >= 2 && occursin(r"^[+-]?[0-9]+$", header[2]) ||
        return invalid(2, "Invalid NLocalSpin header")
    declared = tryparse(Cint, header[2]; base=10)
    sites = isnothing(nsite) ? length(lines) - 5 : nsite
    sites > 0 && declared !== nothing && 0 <= declared <= sites ||
        return invalid(2, "Invalid LocSpin dimensions")
    # Bound allocations by the input size even if Nsite is very large.
    length(lines) - 5 >= sites || return invalid(length(lines)+1, "Missing LocSpin site index")
    seen = falses(sites)
    terms = LocSpinTerm[]
    count = 0
    for i in 6:length(lines)
        # GetLocSpinInfo reads each physical line with fgets(..., 256)
        # and two %d conversions. A trailing annotation is allowed.
        ncodeunits(lines[i]) <= 255 || return invalid(i, "LocSpin record too long")
        row = match(r"^\s*([+-]?[0-9]++)\s*([+-]?[0-9]+)", lines[i])
        row === nothing && return invalid(i, "Malformed LocSpin definition")
        site = tryparse(Cint, row[1]; base=10)
        flag = tryparse(Cint, row[2]; base=10)
        site !== nothing && 0 <= site < sites || return invalid(i, "Site index is incorrect")
        flag in (0, 1) || return invalid(i, "LocSpin flag must be 0 or 1")
        seen[site+1] && return invalid(i, "Duplicate LocSpin site index $site")
        seen[site+1] = true
        count += flag
        push!(terms, LocSpinTerm(site, flag))
    end
    count == declared || return invalid(2,
        "NLocalSpin header ($declared) does not match LocSpin flag count ($count)")
    return Result(true, terms, "", 0)
end
