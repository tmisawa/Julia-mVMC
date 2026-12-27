include("supercell.jl")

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
    box = if chain
        l = take("L", 0)
        l >= 2 || throw(ArgumentError("Expected L ≥ 2 for a chain"))
        Supercell(((1,0,0), (0,l,0), (0,0,1)))
    else
        read_box!(options, "", UNIT_CELL)
    end
    box.count * basis >= 2 || throw(ArgumentError("Expected at least two sites"))
    subbox = read_box!(options, "sub", box.vectors)
    mapping = cell_map(box, subbox)
    phase0 = take("phase0", 0.0)
    phases = chain ? (0.0, phase0, 0.0) : (phase0, take("phase1", 0.0), 0.0)
    twists = map(angle -> complex(cosd(angle), sind(angle)), phases)
    # The phase on a hopping can be complex. Orbital and translation
    # signs recognise only an antiperiodic boundary, as in StdFace.
    anti = map(z -> abs(z + 1) < 1e-6, twists)
    a = take("a", 1.0)
    w, l = take("Wlength", a), take("Llength", a)
    triangular = kind in (:triangular, :honeycomb, :kagome)
    lx, ly = triangular ? (l / 2, l / 2 * sqrt(3.0)) : (0.0, l)
    vectors = ((take("Wx", w), take("Wy", 0.0), 0.0),
               (take("Lx", lx), take("Ly", ly), 0.0), (0.0, 0.0, 1.0))
    return (; mapping..., basis, phases, twists, anti, vectors, bonds=lattice_bonds(kind))
end

function write_geometry(io, p)
    grid = p.grid
    for row in (grid.vectors..., grid.phases)
        @printf(io, "%25.15e %25.15e %25.15e\n", row...)
    end
    for row in grid.box.vectors
        @printf(io, "%d %d %d\n", row...)
    end
    for layer in 0:p.layers-1, point in grid.cells, a in 0:grid.basis-1
        relative = point .- first(grid.cells)
        @printf(io, "%d %d %d %d\n", relative..., layer * grid.basis + a)
    end
end
