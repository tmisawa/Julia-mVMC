include("supercell.jl")
include("wannier_reader.jl")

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
    elseif kind == :orthorhombic
        return [
            Bond("0", (1,0,0)), Bond("1", (0,1,0)), Bond("2", (0,0,1)),
            Bond("0'", (0,1,1)), Bond("0'", (0,1,-1)),
            Bond("1'", (1,0,1)), Bond("1'", (-1,0,1)),
            Bond("2'", (1,1,0)), Bond("2'", (1,-1,0)),
            Bond("''", (1,1,1)), Bond("''", (-1,1,1)), Bond("''", (1,-1,1)), Bond("''", (1,1,-1)),
        ]
    elseif kind == :fco
        return [
            Bond("0", (1,0,0)), Bond("0", (0,1,-1)),
            Bond("1", (0,1,0)), Bond("1", (-1,0,1)),
            Bond("2", (0,0,1)), Bond("2", (1,-1,0)),
            Bond("0'", (-1,1,1)), Bond("1'", (1,-1,1)), Bond("2'", (1,1,-1)),
        ]
    elseif kind == :pyrochlore
        return [
            Bond("0", (0,0,0), 0,1), Bond("1", (0,0,0), 0,2), Bond("2", (0,0,0), 0,3),
            Bond("0'", (0,0,0), 2,3), Bond("1'", (0,0,0), 3,1), Bond("2'", (0,0,0), 1,2),
            Bond("0", (1,0,0), 1,0), Bond("1", (0,1,0), 2,0), Bond("2", (0,0,1), 3,0),
            Bond("0'", (0,-1,1), 3,2), Bond("1'", (1,0,-1), 1,3), Bond("2'", (-1,1,0), 2,1),
        ]
    end
    throw(ArgumentError("Unknown lattice $kind"))
end

# A ladder is periodic along L. Across its width, legs within each
# rung form the basis. StdFace writes the local terms and outgoing bonds
# of a leg together before proceeding to the next leg.
function ladder_bonds(width)
    bonds = Bond[]
    groups = Tuple{UnitRange{Int},UnitRange{Int}}[]
    for a in 0:width-1
        start = length(bonds) + 1
        push!(bonds, Bond("1", (0,1,0), a,a), Bond("1'", (0,2,0), a,a))
        if a+1 < width
            push!(bonds, Bond("0", (0,0,0), a,a+1), Bond("2", (0,1,0), a,a+1),
                  Bond("2'", (0,-1,0), a,a+1))
        end
        push!(groups, (a:a, start:length(bonds)))
    end
    return bonds, groups
end

function lattice_vectors!(options, kind, basis, three_dimensional, name)
    take(name, default) = option!(options, name, default)
    a = take("a", 1.0)
    w, l = take("Wlength", a), take("Llength", a)
    if three_dimensional
        h = take("Hlength", a)
        defaults = if kind in (:fco, :pyrochlore)
            ((0.0, l/2, h/2), (w/2, 0.0, h/2), (w/2, l/2, 0.0))
        else
            ((w, 0.0, 0.0), (0.0, l, 0.0), (0.0, 0.0, h))
        end
        vectors = map(("W", "L", "H"), defaults) do axis, row
            (take(axis * "x", row[1]), take(axis * "y", row[2]), take(axis * "z", row[3]))
        end
        # StdFace uses the input spelling, including the distinction between
        # orthorhombic and cubic aliases, to select the XSF CONVVEC block.
        conventional = name in ("orthorhombic", "face-centeredorthorhombic",
                                "fcorthorhombic", "fco", "pyrochlore")
        return vectors, conventional ? (w, l, h) : nothing
    end
    triangular = kind in (:triangular, :honeycomb, :kagome)
    lx, ly = triangular ? (l / 2, l / 2 * sqrt(3.0)) : (0.0, l)
    wx = take("Wx", w)
    # A ladder cell spans the entire rung in geometry.dat.
    vectors = ((kind == :ladder ? Float64(basis) : wx, take("Wy", 0.0), 0.0),
               (take("Lx", lx), take("Ly", ly), 0.0), (0.0, 0.0, 1.0))
    return vectors, nothing
end

function lattice_settings!(options, input_dir)
    take(name, default) = option!(options, name, default)
    name = replace(lowercase(take("lattice", "")), r"\s+" => "")
    kind = if name in ("chain", "chainlattice")
        :chain
    elseif name in ("ladder", "ladderlattice")
        :ladder
    elseif name in ("square", "squarelattice", "tetragonal", "tetragonallattice")
        :square
    elseif name in ("triangular", "triangularlattice")
        :triangular
    elseif name in ("honeycomb", "honeycomblattice")
        :honeycomb
    elseif name in ("kagome", "kagomelattice")
        :kagome
    elseif name in ("orthorhombic", "simpleorthorhombic", "cubic", "simplecubic")
        :orthorhombic
    elseif name in ("face-centeredorthorhombic", "fcorthorhombic", "fco",
                    "face-centeredcubic", "fccubic", "fcc")
        :fco
    elseif name == "pyrochlore"
        :pyrochlore
    elseif name == "wannier90"
        :wannier90
    else
        throw(ArgumentError("Unsupported Standard lattice $name"))
    end
    ladder = kind == :ladder
    wannier = kind == :wannier90 ? wannier_geometry(input_dir) : nothing
    basis = if ladder
        take("W", 0)
    elseif !isnothing(wannier)
        length(wannier.centres)
    else
        get((honeycomb=2, kagome=3, pyrochlore=4), kind, 1)
    end
    basis > 0 || throw(ArgumentError("Expected a positive number of ladder legs W"))
    linear = kind in (:chain, :ladder)
    three_dimensional = kind in (:orthorhombic, :fco, :pyrochlore, :wannier90)
    rectangular = any(key -> haskey(options, key), ("w", "l", "height"))
    box = if linear
        l = take("L", 0)
        l > 0 || throw(ArgumentError("Expected positive length L"))
        take("Height", 1) == 1 || throw(ArgumentError("Chains and ladders require Height=1"))
        Supercell(((1,0,0), (0,l,0), (0,0,1)))
    else
        read_box!(options, "", UNIT_CELL)
    end
    box.count <= isqrt(typemax(Cint)) ÷ basis || throw(ArgumentError("Nsite² exceeds C index range"))
    subbox = read_box!(options, "sub", box.vectors)
    mapping = cell_map(box, subbox)
    if !three_dimensional && any(point -> point[3] != 0, mapping.cells)
        # StdFace_FindSite searches for the source at height zero without
        # folding it first. A skew box may have no such representative.
        all(p -> haskey(mapping.index, (p[1], p[2], 0)), mapping.cells) ||
            throw(ArgumentError("A planar lattice needs every bond source at height zero"))
        @warn "In planar mVMC 1.5 lattices, Height repeats bonds at height zero. Local terms use every cell."
    end
    phase0 = take("phase0", 0.0)
    phase2 = three_dimensional ? take("phase2", 0.0) : 0.0
    phases = linear ? (0.0, phase0, 0.0) : (phase0, take("phase1", 0.0), phase2)
    twists = map(angle -> complex(cosd(angle), sind(angle)), phases)
    # The phase on a hopping can be complex. Orbital and translation
    # signs recognise only an antiperiodic boundary, as in StdFace.
    anti = map(z -> abs(z + 1) < 1e-6, twists)
    vectors, conventional = isnothing(wannier) ?
        lattice_vectors!(options, kind, basis, three_dimensional, name) : (wannier.vectors, nothing)
    if ladder
        bonds, groups = ladder_bonds(basis)
    else
        bonds = isnothing(wannier) ? lattice_bonds(kind) : Bond[]
        groups = [(0:basis-1, 1:length(bonds))]
    end
    return (; mapping..., kind, basis, phases, twists, anti, vectors, bonds, groups,
            wannier, rectangular, three_dimensional, conventional)
end

# StdFace_SetLabel always passes iH=0 for a planar lattice. The local
# Hamiltonian and the variational parameters retain the full cell index.
bond_origin(grid, p) = grid.three_dimensional ? p : (p[1], p[2], 0)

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
