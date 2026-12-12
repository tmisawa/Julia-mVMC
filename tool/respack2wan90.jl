# SPDX-License-Identifier: GPL-3.0-or-later
# Julia port of mVMC 1.5.0 tool/respack2wan90.py (DCore).
# Copyright (C) 2017 The University of Tokyo
module Respack2Wan90

using LinearAlgebra
using Printf

# RESPACK delimits translation blocks with whitespace-only lines. Accept
# EOF after the last value, with or without a trailing line terminator.
function read_blocks(path)
    blocks = Tuple{NTuple{3,Int},Matrix{ComplexF64}}[]
    open(path) do io
        for _ in 1:3
            readline(io)
        end
        while !eof(io)
            header = split(readline(io))
            isempty(header) && continue
            length(header) >= 3 || error("Missing translation vector in $path")
            vector = ntuple(i -> parse(Int, header[i]), 3)
            entries = Tuple{Int,Int,ComplexF64}[]
            while !eof(io)
                fields = split(readline(io))
                isempty(fields) && break
                length(fields) >= 4 || error("Incomplete matrix entry at $vector in $path")
                i, j = parse(Int, fields[1]), parse(Int, fields[2])
                z = complex(parse(Float64, fields[3]), parse(Float64, fields[4]))
                push!(entries, (i, j, z))
            end
            n = isempty(blocks) ? isqrt(length(entries)) : size(first(blocks)[2], 1)
            n > 0 && length(entries) == n^2 || error("Invalid matrix size at $vector in $path")
            mat = Matrix{ComplexF64}(undef, n, n)
            seen = falses(n, n)
            for (i, j, z) in entries
                checkbounds(Bool, mat, i, j) || error("Invalid orbital index ($i,$j) in $path")
                seen[i,j] && error("Duplicate orbital pair ($i,$j) at $vector in $path")
                seen[i,j] = true
                mat[i,j] = z
            end
            push!(blocks, (vector, mat))
        end
    end
    isempty(blocks) && error("No translation blocks in $path")
    return blocks
end

function res2wan(input, output)
    blocks = read_blocks(input)
    n = size(first(blocks)[2], 1)
    open(output, "w") do io
        println(io, "Converted from RESPACK\n", n, "\n", length(blocks))
        for i in eachindex(blocks)
            print(io, "    1")
            (i % 15 == 0 || i == length(blocks)) && println(io)
        end
        for ((x, y, z), mat) in blocks, j in 1:n, i in 1:n
            v = mat[i,j]
            @printf(io, "%5d%5d%5d%5d%5d%12.6f%12.6f\n", x, y, z, i, j, real(v), imag(v))
        end
    end
end

function geometry(dir, output)
    # Store each lattice vector in a column. RESPACK centres are Cartesian
    # coordinates in Bohr, while the output uses fractional coordinates.
    point(line) = parse.(Float64, split(line)[1:3])
    lattice = open(joinpath(dir, "dir-wfn", "dat.lattice")) do io
        hcat((point(readline(io)) for _ in 1:3)...)
    end
    centres = open(joinpath(dir, "dir-wan", "dat.wan-center")) do io
        readline(io)
        readline(io)
        [point(line) for line in eachline(io) if !isempty(strip(line))]
    end
    basis = lu(lattice)
    open(output, "w") do io
        for v in eachcol(lattice .* 0.529177249)
            @printf(io, "%.6f %.6f %.6f\n", v[1], v[2], v[3])
        end
        println(io, length(centres))
        for centre in centres
            x, y, z = basis \ centre
            @printf(io, "%.6f %.6f %.6f\n", x, y, z)
        end
    end
end

"""Convert RESPACK Hamiltonian, interactions and geometry to Wannier90/mVMC files."""
function respack2wan90(seed="zvo"; dir=pwd())
    prefix = joinpath(dir, seed)
    res2wan(joinpath(dir, "dir-wan", "dat.h_mat_r"), prefix * "_hr.dat")
    res2wan(joinpath(dir, "dir-intW", "dat.Wmat"), prefix * "_ur.dat")
    res2wan(joinpath(dir, "dir-intJ", "dat.Jmat"), prefix * "_jr.dat")
    geometry(dir, prefix * "_geom.dat")
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) <= 1 || error("Usage: julia respack2wan90.jl [seedname]")
    Respack2Wan90.respack2wan90(ARGS...)
end
