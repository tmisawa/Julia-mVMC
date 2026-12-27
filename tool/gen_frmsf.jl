# SPDX-License-Identifier: GPL-3.0-or-later
# Convert the legacy four-header correlation table read by mVMC's gen_frmsf.sh.
module GenFrmsf

using Printf

const CHANNELS = ("up", "down", "density", "s2")
const COLUMNS = (4, 6, 8, 14)

function number(field, line)
    x = tryparse(Float64, field)
    x !== nothing && isfinite(x) || throw(ArgumentError("Invalid number on line $line"))
    return x
end

function read_grid(io, dims)
    all(>(0), dims) || throw(ArgumentError("Grid dimensions must be positive"))
    count = prod(big, dims)
    count <= typemax(Int) || throw(ArgumentError("Grid dimensions overflow"))
    nx, ny, nz = dims
    # The shell tool reads the first point one step along each axis.
    # With a singleton axis the mesh does not determine that vector.
    all(>(1), dims) || throw(ArgumentError(
        "The legacy table needs at least two points per axis to infer reciprocal vectors"))
    steps = (2, 1+nx, 1+nx*ny)
    vectors = Vector{NTuple{3,Float64}}(undef, 3)
    rows = 0
    for (line, text) in enumerate(eachline(io))
        if line <= 4
            startswith(strip(text), "# k-length[") && throw(ArgumentError(
                "This is a greenr2k path table. Use the .frmsf files written by greenr2k."))
            continue
        end
        rows += 1
        rows <= count || throw(ArgumentError("Too many grid points on line $line"))
        fields = split(text)
        length(fields) >= last(COLUMNS) ||
            throw(ArgumentError("Expected at least 14 columns on line $line"))
        point = ntuple(i -> number(fields[i], line), 3)
        for axis in 1:3
            if rows == steps[axis]
                vectors[axis] = point .* dims[axis]
                all(isfinite, vectors[axis]) || throw(ArgumentError("Invalid reciprocal vector"))
            end
        end
        for i in COLUMNS
            number(fields[i], line)
        end
    end
    rows == count || throw(ArgumentError("Expected $count grid points, found $rows"))
    return vectors
end

# Match awk's default six significant digits for computed coordinates.
axis_value(x) = isinteger(x) && typemin(Cint) <= x <= typemax(Cint) ?
    string(Int(x)) : @sprintf("%.6g", x)

"""
    gen_frmsf(path, nk1, nk2, nk3)

Write the up, down, density and s2 FermiSurfer grids for a legacy correlation
table. The first grid index varies fastest. Return the four output paths.
"""
function gen_frmsf(path::AbstractString, nk1::Int, nk2::Int, nk3::Int)
    dims = (nk1, nk2, nk3)
    paths = [string(path, '.', tag, ".frmsf") for tag in CHANNELS]
    open(path) do input
        # Validate before opening the outputs. Stream both scalar blocks
        # from the source to preserve precision with bounded memory.
        vectors = read_grid(input, dims)
        outputs = IOStream[]
        try
            for file in paths
                io = open(file, "w")
                push!(outputs, io)
                println(io, join(reverse(dims), " "), "\n1\n1")
                for v in Iterators.reverse(vectors)
                    println(io, join(axis_value.(v), " "))
                end
            end
            for _ in 1:2
                seekstart(input)
                for (line, text) in enumerate(eachline(input))
                    line <= 4 && continue
                    fields = split(text)
                    for (io, column) in zip(outputs, COLUMNS)
                        println(io, fields[column])
                    end
                end
            end
        finally
            foreach(close, outputs)
        end
    end
    return paths
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 4 || error("Usage: julia gen_frmsf.jl filename nk1 nk2 nk3")
    for path in GenFrmsf.gen_frmsf(ARGS[1], parse.(Int, ARGS[2:4])...)
        println("Writing $path ... done")
    end
end
