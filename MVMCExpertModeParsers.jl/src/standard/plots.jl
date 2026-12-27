# StdFace places sites at fractional offsets from each integer cell. Labels
# use the folded site index while plot coordinates retain the periodic images.
function basis_offset(grid, a)
    grid.kind == :wannier90 && return grid.wannier.centres[a+1]
    grid.kind == :ladder && return (a / grid.basis, 0.0, 0.0)
    grid.kind == :honeycomb && return (a / 3, a / 3, 0.0)
    # Kagome and pyrochlore put each additional site halfway along one axis.
    return ntuple(i -> i == a ? 0.5 : 0.0, 3)
end

function write_xsf(io, grid)
    w, l, h = grid.vectors
    cartesian(v) = v[1] .* w .+ v[2] .* l .+ v[3] .* h
    println(io, "CRYSTAL\nPRIMVEC")
    for row in grid.box.vectors
        @printf(io, "%15.5f %15.5f %15.5f\n", cartesian(row)...)
    end
    if !isnothing(grid.conventional)
        println(io, "CONVVEC")
        for (axis, len) in enumerate(grid.conventional)
            row = ntuple(i -> i == axis ? len : 0.0, 3)
            @printf(io, "%15.5f %15.5f %15.5f \n", row...)
        end
    end
    println(io, "PRIMCOORD")
    println(io, length(grid.cells) * grid.basis, " 1")
    for point in grid.cells, a in 0:grid.basis-1
        coord = cartesian(point .+ basis_offset(grid, a))
        @printf(io, "H %15.5f %15.5f %15.5f\n", coord...)
    end
end

function write_gnuplot(io, grid, offset)
    w, l = grid.vectors
    xy(v) = ntuple(i -> v[1] * w[i] + v[2] * l[i], 2)
    u, v = xy(grid.box.vectors[1]), xy(grid.box.vectors[2])
    corners = ((0.0, 0.0), u, u .+ v, v, (0.0, 0.0))
    lo, hi = extrema(Iterators.flatten(corners))
    println(io, "#set terminal pdf color enhanced \\")
    println(io, "#dashed dl 1.0 size 20.0cm, 20.0cm ")
    println(io, "#set output \"lattice.pdf\"")
    for axis in ("x", "y")
        @printf(io, "set %srange [%f: %f]\n", axis, lo - 2, hi + 2)
    end
    println(io, "set size square\nunset key\nunset tics\nunset border")
    for (style, color) in enumerate((1, 5, 0))
        println(io, "set style line ", style, " lc ", color, " lt 1")
    end
    for i in 1:4
        @printf(io, "set arrow from %f, %f to %f, %f nohead front ls 3\n",
                corners[i]..., corners[i+1]...)
    end

    function label(point, a)
        index = offset + grid_index(grid, point) * grid.basis + a
        pos = xy(point .+ basis_offset(grid, a))
        @printf(io, "set label \"%d\" at %f, %f center front\n", index, pos...)
        return pos
    end
    for cell in grid.cells, bond in grid.bonds
        point = bond_origin(grid, cell)
        # Ladder diagonals (2 and 2') both use the nearest-bond style.
        style = grid.kind == :ladder ? (bond.suffix == "1'" ? 2 : 1) : length(bond.suffix)
        for reverse in (true, false)
            a, b = reverse ? (bond.target, bond.source) : (bond.source, bond.target)
            other = reverse ? point .- bond.shift : point .+ bond.shift
            from = label(point, a)
            to = label(other, b)
            if style < 3
                @printf(io, "set arrow from %f, %f to %f, %f nohead ls %d\n", from..., to..., style)
            end
        end
    end
    println(io, "plot '-' w d lc 7\n0.0 0.0\nend\npause -1")
end
