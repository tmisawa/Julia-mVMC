# Cell numbers follow StdFace's traversal with W varying fastest. On a chain
# L is the second axis even though its boundary angle is called phase0.
function grid_coordinates(dims, i)
    plane, x = divrem(i, dims[1])
    z, y = divrem(plane, dims[2])
    return (x, y, z)
end

function grid_index(dims, position)
    x, y, z = mod.(position, dims)
    return x + dims[1] * (y + dims[2] * z)
end

function boundary_sign(grid, position)
    wraps = fld.(position, grid.dims)
    return isodd(sum(wraps .* grid.anti)) ? -1 : 1
end

# A bond connects two basis sites in cells separated by a lattice vector.
struct Bond
    suffix::String
    shift::NTuple{3,Int}
    source::Int
    target::Int
end
Bond(suffix, shift) = Bond(suffix, shift, 0, 0)

# List of directed bonds from each cell, in StdFace emission order. A
# suffix 0, 1 or 2 selects a direction and primes denote neighbor shells.
function lattice_bonds(kind)
    if kind == :chain
        return [Bond("0", (0,1,0)), Bond("0'", (0,2,0)), Bond("0''", (0,3,0))]
    elseif kind == :square
        return [Bond("0", (1,0,0)), Bond("1", (0,1,0)),
                Bond("0'", (1,1,0)), Bond("1'", (1,-1,0)),
                Bond("0''", (2,0,0)), Bond("1''", (0,2,0))]
    elseif kind == :triangular
        return [Bond("0", (1,0,0)), Bond("1", (0,1,0)), Bond("2", (1,-1,0)),
                Bond("1'", (2,-1,0)), Bond("2'", (1,1,0)), Bond("0'", (-1,2,0)),
                Bond("0''", (2,0,0)), Bond("1''", (0,2,0)), Bond("2''", (2,-2,0))]
    elseif kind == :honeycomb
        return [
            Bond("0", (0,0,0), 0,1), Bond("1", (1,0,0), 1,0), Bond("2", (0,1,0), 1,0),
            Bond("2'", (1,0,0), 0,0), Bond("2'", (1,0,0), 1,1),
            Bond("1'", (0,1,0), 0,0), Bond("1'", (0,1,0), 1,1),
            Bond("0'", (1,-1,0), 0,0), Bond("0'", (1,-1,0), 1,1),
            Bond("1''", (1,-1,0), 0,1), Bond("0''", (-1,-1,0), 0,1), Bond("2''", (-1,1,0), 0,1),
        ]
    elseif kind == :kagome
        return [
            Bond("2", (0,0,0), 0,1), Bond("1", (0,0,0), 0,2), Bond("0", (0,0,0), 1,2),
            Bond("2", (1,0,0), 1,0), Bond("1", (0,1,0), 2,0), Bond("0", (1,-1,0), 1,2),
            Bond("1'", (1,0,0), 2,0), Bond("0'", (1,0,0), 1,2),
            Bond("2'", (0,1,0), 1,0), Bond("0'", (0,1,0), 2,1),
            Bond("1'", (1,-1,0), 0,2), Bond("2'", (-1,1,0), 0,1),
        ]
    end
    throw(ArgumentError("Unknown lattice $kind"))
end

function lattice_settings!(options)
    take(name, default) = option!(options, name, default)
    name = lowercase(take("lattice", ""))
    kind = if name in ("chain", "chainlattice")
        :chain
    elseif name in ("square", "squarelattice", "tetragonal", "tetragonallattice")
        :square
    elseif name in ("triangular", "triangularlattice")
        :triangular
    elseif name in ("honeycomb", "honeycomblattice")
        :honeycomb
    elseif name in ("kagome", "kagomelattice")
        :kagome
    else
        throw(ArgumentError("Unsupported Standard lattice $name"))
    end
    basis = kind == :honeycomb ? 2 : kind == :kagome ? 3 : 1
    chain = kind == :chain
    dims = (chain ? 1 : take("W", 0), take("L", 0), 1)
    all(>(0), dims) && (basis > 1 || prod(dims) >= 2) ||
        throw(ArgumentError("Expected positive lattice dimensions and at least two sites"))
    # A partially specified sublattice uses 1 for omitted axes. With no
    # sublattice keywords StdFace uses the entire supercell.
    subdims = if haskey(options, "wsub") || haskey(options, "lsub")
        (take("Wsub", 1), take("Lsub", 1), 1)
    else
        dims
    end
    all(>(0), subdims) && all(iszero, mod.(dims, subdims)) ||
        throw(ArgumentError("Wsub and Lsub must divide W and L, respectively"))
    phase0 = take("phase0", 0.0)
    phases = chain ? (0.0, phase0, 0.0) : (phase0, take("phase1", 0.0), 0.0)
    all(x -> x in (0, 180), phases) ||
        throw(ArgumentError("Boundary phases must be 0 or 180 degrees"))
    anti = phases .== 180
    a = take("a", 1.0)
    w, l = take("Wlength", a), take("Llength", a)
    triangular = kind in (:triangular, :honeycomb, :kagome)
    lx, ly = triangular ? (l / 2, l / 2 * sqrt(3.0)) : (0.0, l)
    vectors = ((take("Wx", w), take("Wy", 0.0), 0.0),
               (take("Lx", lx), take("Ly", ly), 0.0), (0.0, 0.0, 1.0))
    return (; dims, subdims, basis, phases, anti, vectors, bonds=lattice_bonds(kind))
end

function write_geometry(io, p)
    grid = p.grid
    for row in (grid.vectors..., grid.phases)
        @printf(io, "%25.15e %25.15e %25.15e\n", row...)
    end
    w, l, h = grid.dims
    println(io, w, " 0 0\n0 ", l, " 0\n0 0 ", h)
    for layer in 0:p.layers-1, i in 0:p.ncells-1, a in 0:grid.basis-1
        @printf(io, "%d %d %d %d\n", grid_coordinates(grid.dims, i)..., layer * grid.basis + a)
    end
end
