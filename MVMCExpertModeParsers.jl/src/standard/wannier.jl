# Keep the input order of R blocks and the StdFace row-major order of
# orbital pairs within a block. Orbital indices are zero-based from here on.
struct WannierTerm
    shift::Cell
    source::Int
    target::Int
    value::ComplexF64
end

onsite(t::WannierTerm) = t.shift == (0,0,0) && t.source == t.target

include("wannier_density.jl")

function wannier_cutoff!(options, grid, key)
    threshold = option!(options, "cutoff_$key", 1.0e-8)
    distance = option!(options, "cutoff_length_$key", key == "t" ? -1.0 : 0.3)
    # StdFace initializes cutoff vectors even for a rectangular box. They
    # take precedence over the legacy integer W, L, H bounds.
    for axis in ("w", "l", "h")
        option!(options, "cutoff_$key$axis", 0)
    end
    vectors = ntuple(3) do i
        ntuple(3) do j
            axis = ("w", "l", "h")[j]
            option!(options, "cutoff_$(key)_a$(i-1)$axis", grid.box.vectors[i][j]/2)
        end
    end
    rows = cofactor_rows(vectors...)
    volume = sum(first(vectors) .* first(rows))
    isfinite(volume) && !iszero(volume) || throw(ArgumentError("Invalid cutoff vectors for $key"))
    dual = map(row -> row ./ volume, rows)
    return (; threshold, distance, dual)
end

function wannier_distance(grid, shift, i, j)
    centres = grid.wannier.centres
    delta = centres[j] .- centres[i] .+ shift
    a, b, c = grid.vectors
    displacement = delta[1] .* a .+ delta[2] .* b .+ delta[3] .* c
    return sqrt(sum(abs2, displacement))
end

function wannier_terms!(options, grid, key, scale)
    cutoff = wannier_cutoff!(options, grid, key)
    file = joinpath(grid.wannier.dir, "zvo_$(key == "t" ? "h" : key)r.dat")
    terms = WannierTerm[]
    isfile(file) || return terms
    blocks = wannier_matrix(file, grid.basis)
    # A half-box translation on an even axis receives half weight when
    # the original matrix extends beyond that face. This correction is
    # specific to boxes given by W, L and Height.
    half = ntuple(3) do k
        size = grid.box.vectors[k][k]
        extent = maximum(abs(shift[k]) for (shift, _) in blocks)
        grid.rectangular && iseven(size) && extent > size ÷ 2 ? size ÷ 2 : 0
    end
    seen = Set{Cell}()
    for (shift, matrix) in blocks
        # Retain just the first member of an inversion pair. At R = 0
        # retain the upper triangle, including diagonal orbital energies.
        (.-shift) in seen && continue
        push!(seen, shift)
        all(row -> abs(sum(shift .* row)) <= 1, cutoff.dual) || continue
        weight = 1.0
        for k in 1:3
            if half[k] != 0 && abs(shift[k]) == half[k]
                weight *= 0.5
            end
        end
        for i in 1:grid.basis, j in 1:grid.basis
            shift == (0,0,0) && j < i && continue
            value = scale * matrix[i,j] * weight
            abs(value) > cutoff.threshold || continue
            if cutoff.distance > 0 && wannier_distance(grid, shift, i, j) > cutoff.distance
                continue
            end
            push!(terms, WannierTerm(shift, i-1, j-1, value))
        end
    end
    return terms
end

function wannier_parameters!(options, model, grid)
    model == :kondo && throw(ArgumentError("Wannier90 supports Hubbard and spin models"))
    mu = model == :spin ? 0.0 : option!(options, "mu", 0.0)
    scale = option!(options, "lambda", 1.0)
    scale_u = option!(options, "lambda_u", scale)
    scale_j = option!(options, "lambda_j", scale)
    min(scale_u, scale_j) >= 0 || throw(ArgumentError("Negative Wannier90 interaction scale"))
    correction = wannier_correction!(options, grid)
    hopping = wannier_terms!(options, grid, "t", 1.0)
    coulomb = wannier_terms!(options, grid, "u", scale_u)
    hund = wannier_terms!(options, grid, "j", scale_j)
    u = zeros(grid.basis)
    for t in coulomb
        onsite(t) && (u[t.source+1] = real(t.value))
    end
    return (; mu, hopping, coulomb, hund, u, correction)
end

function wannier_cell!(terms, p, origin, offset)
    c = p.couplings
    destination(t) = grid_index(p.grid, origin .+ t.shift) * p.grid.basis + t.target
    for t in c.hopping
        i = offset + t.source
        if onsite(t)
            if p.model == :hubbard
                for s in 0:1
                    push!(terms.hops, (i,s,i,s) => -t.value)
                end
            end
        elseif p.model == :spin
            ui, uj = c.u[t.source+1], c.u[t.target+1]
            if iszero(ui) || iszero(uj)
                throw(ArgumentError("Wannier90 superexchange requires nonzero on-site U at both orbitals"))
            end
            j = 2 * abs2(t.value) * (inv(ui) + inv(uj))
            add_spin!(terms, i, destination(t), spin_tensor(j, j, j))
        else
            value = -hopping_phase(p.grid, origin .+ t.shift) * t.value
            add_hopping!(terms, i, destination(t), value)
        end
    end
    for t in c.coulomb
        i = offset + t.source
        if onsite(t)
            push!(terms.intra, i => real(t.value))
            if !isnothing(c.correction)
                d = orbital_density(c.correction, t.source)
                for s in 0:1
                    push!(terms.hops, (i,s,i,s) => c.correction.alpha * real(t.value) * d)
                end
            end
        else
            j = destination(t)
            push!(terms.density, (i, j) => real(t.value))
            if !isnothing(c.correction)
                correct_interaction!(terms, p, origin, t, i, j; hund=false)
            end
        end
    end
    for t in c.hund
        onsite(t) && continue
        i, j = offset + t.source, destination(t)
        pair = (i, j) => real(t.value)
        push!(terms.hund, pair)
        push!(terms.exchange, pair)
        if p.model == :hubbard
            push!(terms.pairhop, pair)
            if !isnothing(c.correction) && c.correction.mode != "hartree_u"
                correct_interaction!(terms, p, origin, t, i, j; hund=true)
            end
        end
    end
end

function write_wannier_sites(io, p)
    rule = "="^24
    println(io, rule)
    @printf(io, "Total site number %7d\n", p.nsite)
    println(io, rule, "\n========site nx ny nz norb======\n", rule)
    for (cell, point) in enumerate(p.grid.cells), orbital in 0:p.grid.basis-1
        site = (cell-1) * p.grid.basis + orbital
        @printf(io, "%5d%5d%5d%5d%5d\n", site, point..., orbital)
    end
end
