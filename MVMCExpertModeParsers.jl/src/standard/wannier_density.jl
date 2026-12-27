# Double-counting corrections from RESPACK's spin-summed density matrix.
# Density blocks are used as supplied. They do not have the hopping
# cutoffs or inversion reduction of the interaction matrices.
function wannier_correction!(options, grid)
    mode = lowercase(option!(options, "doublecounting", "none"))
    alpha = option!(options, "alpha", 0.5)
    0 <= alpha <= 1 || throw(ArgumentError("Expected 0 ≤ alpha ≤ 1"))
    mode == "none" && return nothing
    mode in ("hartree", "hartree_u", "full") ||
        throw(ArgumentError("Unknown Wannier90 doublecounting mode $mode"))
    file = joinpath(grid.wannier.dir, "zvo_dr.dat")
    isfile(file) || throw(ArgumentError("Missing Wannier90 density matrix $file"))
    blocks = Dict(wannier_matrix(file, grid.basis))
    return (; mode, alpha, blocks)
end

function wannier_density(correction, shift, source, target)
    block = get(correction.blocks, shift, nothing)
    return isnothing(block) ? 0.0 + 0.0im : block[source+1, target+1]
end

orbital_density(correction, i) = wannier_density(correction, (0,0,0), i, i)

function correct_interaction!(terms, p, origin, t, i, j; hund)
    correction = p.couplings.correction
    # Each end sees the diagonal density on the opposite orbital.
    scale = hund ? -(1 - correction.alpha) * real(t.value) : real(t.value)
    left = scale * orbital_density(correction, t.target)
    right = scale * orbital_density(correction, t.source)
    for s in 0:1
        push!(terms.hops, (i,s,i,s) => left, (j,s,j,s) => right)
    end
    if correction.mode == "full"
        d = wannier_density(correction, t.shift, t.source, t.target)
        phase = hopping_phase(p.grid, origin .+ t.shift)
        value = 0.5 * phase * real(t.value) * (hund ? d + 2 * real(d) : -d)
        add_hopping!(terms, i, j, value)
    end
end

function write_wannier_initial(io, p)
    c = p.couplings
    grid = p.grid
    # Interactions may wrap to the same pair. The last assignment wins.
    # Keep only requested entries and sort in StdFace's (i,j) order.
    initial = Dict{Tuple{Int,Int},ComplexF64}()
    for (cell, origin) in enumerate(grid.cells)
        offset = (cell - 1) * grid.basis
        for a in 0:grid.basis-1
            initial[(offset+a, offset+a)] = orbital_density(c.correction, a)
        end
        for collection in (c.coulomb, c.hund), t in collection
            i = offset + t.source
            j = grid_index(grid, origin .+ t.shift) * grid.basis + t.target
            d = wannier_density(c.correction, t.shift, t.source, t.target)
            initial[(i,j)] = d
            initial[(j,i)] = conj(d)
        end
    end
    filter!(pair -> abs(last(pair)) > 1e-6, initial)
    header(io, "NInitialGuess", 2 * length(initial), "========i_j_s_tijs======"; width=24)
    for (i,j) in sort!(collect(keys(initial)))
        value = initial[(i,j)] / 2
        for spin in 0:1
            @printf(io, "%5d %5d %5d %5d %25.15f %25.15f\n", j, spin, i, spin, real(value), imag(value))
        end
    end
end
