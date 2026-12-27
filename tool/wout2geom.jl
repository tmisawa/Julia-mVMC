# SPDX-License-Identifier: GPL-3.0-or-later
# Read Wannier90 output for the mVMC 1.5.0 Standard-mode geometry reader.
module Wout2Geom

using Printf

function number(field, line)
    x = tryparse(Float64, replace(strip(field), r"[dD]" => "e"))
    x !== nothing && isfinite(x) || throw(ArgumentError("Invalid number on line $line"))
    return x
end

function read_wout(io)
    direct = NTuple{3,Float64}[]
    reciprocal = similar(direct)
    centres = similar(direct)
    count = 0
    final = false
    for (line, text) in enumerate(eachline(io))
        vector = match(r"^\s*([ab])_([123])\s+(\S+)\s+(\S+)\s+(\S+)\s*$", text)
        if vector !== nothing
            rows = vector[1] == "a" ? direct : reciprocal
            parse(Int, vector[2]) == length(rows)+1 ||
                throw(ArgumentError("Unexpected lattice vector on line $line"))
            push!(rows, ntuple(i -> number(vector[i+2], line), 3))
        elseif occursin("Number of Wannier Functions", text)
            match_count = match(r"Number of Wannier Functions\s*:\s*(\d+)\s*\|?\s*$", text)
            match_count === nothing && throw(ArgumentError("Invalid Wannier count on line $line"))
            count = parse(Int, match_count[1])
            count > 0 || throw(ArgumentError("Expected a positive Wannier count"))
        elseif strip(text) == "Final State"
            final = true
            empty!(centres)
        elseif final && occursin("WF centre and spread", text)
            # Formatted output can put a minus sign directly after a
            # comma. Field positions in a whitespace split are unreliable.
            row = match(r"WF centre and spread\s+(\d+)\s*\(([^,]+),([^,]+),([^)]+)\)", text)
            row !== nothing && parse(Int, row[1]) == length(centres)+1 ||
                throw(ArgumentError("Unexpected Wannier centre on line $line"))
            push!(centres, ntuple(i -> number(row[i+1], line), 3))
        end
    end
    length(direct) == length(reciprocal) == 3 ||
        throw(ArgumentError("Expected three direct and three reciprocal lattice vectors"))
    count > 0 || throw(ArgumentError("Missing number of Wannier functions"))
    final || throw(ArgumentError("Missing Final State in Wannier90 output"))
    length(centres) == count ||
        throw(ArgumentError("Expected $count final Wannier centres, got $(length(centres))"))
    # Use the printed reciprocal basis as in tool/wout2geom.sh. Keep
    # centres outside the home cell at their original translations.
    fractional = map(centres) do position
        point = ntuple(i -> sum(position .* reciprocal[i]) / (2π), 3)
        all(isfinite, point) || throw(ArgumentError("Nonfinite fractional centre"))
        # The shell helper's decimal arithmetic has no signed zero.
        map(x -> iszero(x) ? 0.0 : x, point)
    end
    return direct, fractional
end

function write_geometry(io, direct, centres, indexed)
    for (x, y, z) in direct
        @printf(io, "%.6f %.6f %.6f\n", x, y, z)
    end
    println(io, length(centres))
    for (i, (x, y, z)) in enumerate(centres)
        indexed && print(io, i-1, ' ')
        @printf(io, "%.6f %.6f %.6f\n", x, y, z)
    end
end

"""
    wout2geom(input, output=stdout; indexed=false)

Convert a Wannier90 `.wout` path to the mVMC 1.5.0 geometry format.
`output` can be a path or an IO stream. Use `indexed=true` only for the
legacy shell helper's extra zero-based column.
"""
function wout2geom(input, output=stdout; indexed=false)
    direct, centres = open(read_wout, input)
    if output isa IO
        write_geometry(output, direct, centres, indexed)
    else
        samefile(input, output) && throw(ArgumentError("Input and output must differ"))
        open(output, "w") do io
            write_geometry(io, direct, centres, indexed)
        end
    end
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    indexed = !isempty(ARGS) && first(ARGS) == "--indexed"
    args = indexed ? ARGS[2:end] : ARGS
    1 <= length(args) <= 2 ||
        error("Usage: julia wout2geom.jl [--indexed] seed.wout [seed_geom.dat]")
    Wout2Geom.wout2geom(args...; indexed)
end
