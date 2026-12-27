# StdFace sums repeated couplings in order of first occurrence, then
# drops small coefficients. On short rings different distances can give
# the same bond. Density interactions also identify the reversed pair.
function merge_terms(terms::Vector{Pair{K,V}}; symmetric=false) where {K,V}
    order = K[]
    sums = Dict{K,V}()
    for (key, value) in terms
        if symmetric && haskey(sums, reverse(key))
            key = reverse(key)
        end
        if haskey(sums, key)
            sums[key] += value
        else
            push!(order, key)
            sums[key] = value
        end
        isfinite(sums[key]) || throw(ArgumentError("Nonfinite coefficient at $key"))
    end
    return [key => sums[key] for key in order if abs(sums[key]) > 1e-6]
end

function add_spin!(terms, i, j, coupling)
    # StdFace_GeneralJ uses Hund and CoulombInter for the longitudinal
    # part. The transverse terms use Exchange or InterAll.
    push!(terms.density, (i, j) => -coupling.z / 4)
    push!(terms.hund, (i, j) => -coupling.z / 2)
    add_transverse!(terms.exchange, terms.products, i, j, coupling)
end

function add_hopping!(terms, to, from, value)
    abs(value) < 1e-12 && return
    for spin in 0:1
        push!(terms.hops, (to, spin, from, spin) => value, (from, spin, to, spin) => conj(value))
    end
end

function lattice_terms(p; check_hamiltonian=true)
    c = p.couplings
    hops = Pair{NTuple{4,Int},ComplexF64}[]
    products = Pair{SpinProduct,ComplexF64}[]
    intra = Pair{Int,Float64}[]
    density = Pair{NTuple{2,Int},Float64}[]
    terms = (; hops, products, intra, density, hund=similar(density), exchange=similar(density),
             pairhop=similar(density))
    wannier = p.grid.kind == :wannier90
    if !wannier && p.model != :spin && abs(c.u) > 1e-6
        append!(intra, (site => c.u for site in p.nlocal:p.nsite-1))
    end
    function add_field(i, mu)
        for spin in 0:1
            value = mu + (spin == 0 ? c.field : -c.field) / 2
            abs(value) >= 1e-12 && push!(hops, (i, spin, i, spin) => value)
        end
        if i < p.nlocal
            # StdFace_MagField combines both axes before calling StdFace_trans.
            if abs(c.transverse) >= 1e-12
                push!(hops, (i,1,i,0) => c.transverse, (i,0,i,1) => conj(c.transverse))
            end
        else
            # StdFace_HubbardLocal emits the two axes separately. Each must
            # pass the transfer cutoff before the duplicate rows are summed.
            x, y = reim(c.transverse)
            if abs(x) >= 1e-12
                push!(hops, (i,1,i,0) => x, (i,0,i,1) => x)
            end
            if abs(y) >= 1e-12
                field_y = im * y
                push!(hops, (i,1,i,0) => field_y, (i,0,i,1) => -field_y)
            end
        end
    end
    basis = p.grid.basis
    for cell in 0:p.ncells-1, (group, indices) in p.grid.groups
        origin = grid_coordinates(p.grid, cell)
        offset = cell * basis
        sites = (offset + first(group)):(offset + last(group))
        if p.model == :spin
            for site in sites
                add_field(site, 0.0)
                # Include a zero D term so bonds wrapping onto the same
                # site merge into it in the same order as StdFace.
                wannier || add_spin!(terms, site, site, spin_tensor(0.0, 0.0, c.anisotropy))
            end
        else
            for site in sites
                add_field(site + p.nlocal, c.mu)
            end
            if p.model == :kondo
                for site in sites
                    add_spin!(terms, site + p.nlocal, site, c.j)
                    add_field(site, 0.0)
                end
            end
        end
        if wannier
            wannier_cell!(terms, p, origin, offset)
            continue
        end
        source = bond_origin(p.grid, origin)
        source_offset = source == origin ? offset : p.grid.index[source] * basis
        for d in indices
            bond = p.grid.bonds[d]
            position = source .+ bond.shift
            i = source_offset + bond.source
            j = grid_index(p.grid, position) * basis + bond.target
            if p.model == :spin
                add_spin!(terms, i, j, c.j[d])
                continue
            end
            i += p.nlocal
            j += p.nlocal
            push!(density, (i, j) => c.v[d])
            # StdFace_trans skips zero hoppings before merging. Coulomb
            # terms, even when zero, establish the ordering of later bonds.
            iszero(c.t[d]) && continue
            value = hopping_phase(p.grid, position) * c.t[d]
            add_hopping!(terms, j, i, value)
        end
    end
    symmetric(terms) = merge_terms(terms; symmetric=true)
    transfer = merge_terms(hops)
    interall = merge_spin_products(products)
    # Every InterAll product generated here changes spin in at least one
    # bilinear. At fixed Sz C checks each bilinear separately, even if their
    # product conserves Sz. The spin-conserving XXZ case uses Exchange.
    if check_hamiltonian && !isempty(interall) && p.parameters.var"2Sz" ∉ (nothing, -1)
        throw(ArgumentError("Spin-changing InterAll requires a GC model or 2Sz=-1"))
    end
    if check_hamiltonian && p.complex_type == 0 &&
       (any(t -> !isreal(t.second), transfer) || any(t -> !isreal(t.second), interall))
        throw(ArgumentError("Complex interactions require ComplexType=1"))
    end
    return (; transfer, intra=merge_terms(intra), density=symmetric(density),
            hund=symmetric(terms.hund), exchange=symmetric(terms.exchange),
            pairhop=symmetric(terms.pairhop), interall)
end

function write_pairs(emit, name, description, pairs)
    isempty(pairs) && return
    # C uses PairHop in the namelist and PairHopp in the file and header.
    label = name == "PairHop" ? "PairHopp" : name
    emit(name, lowercase(label) * ".def") do io
        header(io, "N" * label, length(pairs), description)
        for ((i, j), value) in pairs
            @printf(io, "%5d %5d %25.15f\n", i, j, value)
        end
    end
end

function write_hamiltonian(emit, p; check_hamiltonian=true)
    emit("LocSpin", "locspn.def") do io
        header(io, "NlocalSpin", p.nlocal, "========i_1LocSpn_0IteElc ======"; width=32)
        for i in 0:p.nsite-1
            @printf(io, "%5d  %5d\n", i, Int(i < p.nlocal))
        end
    end
    terms = lattice_terms(p; check_hamiltonian)
    emit("Trans", "trans.def") do io
        header(io, "NTransfer", length(terms.transfer), "========i_j_s_tijs======"; width=24)
        for (indices, value) in terms.transfer
            @printf(io, "%5d %5d %5d %5d %25.15f %25.15f\n", indices..., real(value), imag(value))
        end
    end
    if !isempty(terms.intra)
        emit("CoulombIntra", "coulombintra.def") do io
            header(io, "NCoulombIntra", length(terms.intra), "================== CoulombIntra ================")
            for (i, value) in terms.intra
                @printf(io, "%5d %25.15f\n", i, value)
            end
        end
    end
    write_pairs(emit, "CoulombInter", "================== CoulombInter ================", terms.density)
    write_pairs(emit, "Hund", "=============== Hund coupling ===============", terms.hund)
    write_pairs(emit, "Exchange", "====== ExchangeCoupling coupling ============", terms.exchange)
    write_pairs(emit, "PairHop", "====== Pair-Hopping term ============", terms.pairhop)
    write_spin_products(emit, terms.interall)
end

function write_full_correlations(emit, p)
    # Distinct localized spins cannot form a hopping operator. Mixed
    # localized/itinerant pairs still occur in both orders for Kondo.
    pairs = NTuple{4,Int}[]
    for i in 0:p.nsite-1, s in 0:1
        if i < p.nlocal
            push!(pairs, (i,s,i,0), (i,s,i,1))
        end
        first_site = i < p.nlocal ? p.nlocal : 0
        for j in first_site:p.nsite-1, t in 0:1
            push!(pairs, (i,s,j,t))
        end
    end
    emit("OneBodyG", "greenone.def") do io
        header(io, "NCisAjs", length(pairs), "======== Green functions ======"; width=31)
        for row in pairs
            @printf(io, "%5d %5d %5d %5d\n", row...)
        end
    end
    # Stream the Cartesian product instead of allocating a second table.
    emit("TwoBodyG", "greentwo.def") do io
        header(io, "NCisAjsCktAltDC", length(pairs)^2, "======== Green functions for Sq AND Nq ======")
        for a in pairs, b in pairs
            @printf(io, "%5d %5d %5d %5d %5d %5d %5d %5d\n", a..., b...)
        end
    end
end

function write_correlations(emit, p)
    p.correlations == :full && return write_full_correlations(emit, p)
    # Measure from the first unit cell of each layer. Omit hopping between distinct
    # localized spins. Kondo still requests both mixed-layer blocks.
    basis = p.grid.basis
    origins = [layer * p.n + a for layer in 0:p.layers-1 for a in 0:basis-1]
    emit("OneBodyG", "greenone.def") do io
        count = 2 * basis * (p.layers * p.nsite - max(0, p.nlocal - 1))
        header(io, "NCisAjs", count, "======== Green functions ======"; width=31)
        for i in origins, s in 0:1, j in 0:p.nsite-1
            i != j && max(i, j) < p.nlocal && continue
            @printf(io, "%5d %5d %5d %5d\n", i, s, j, s)
        end
    end
    emit("TwoBodyG", "greentwo.def") do io
        count = 6 * length(origins) * p.nsite
        header(io, "NCisAjsCktAltDC", count, "======== Green functions for Sq AND Nq ======")
        for i in origins, s in 0:1, t in 0:1, j in 0:p.nsite-1, u in 0:1
            if s == t
                row = (i, s, i, s, j, u, j, u)
            else
                u == t || continue
                row = (i, s, j, s, j, t, i, t)
            end
            @printf(io, "%5d %5d %5d %5d %5d %5d %5d %5d\n", row...)
        end
    end
end

# Translate both cells to the first occurrence of the source sublattice.
# With projection the density factors use the full translation symmetry.
function orbital(p, i, j, projected=false)
    grid = p.grid
    basis = grid.basis
    cell_i, a = divrem(i, basis)
    cell_j, b = divrem(j, basis)
    rank, anchor = projected ? (0, (0,0,0)) : grid.origins[cell_i+1]
    delta = grid_coordinates(grid, cell_j) .- grid_coordinates(grid, cell_i)
    pair = rank * p.ncells + grid_index(grid, delta .+ anchor)
    return (pair * basis + a) * basis + b
end

function write_density_factors(emit, p)
    # With momentum projection the density factors have full translation symmetry.
    basis = p.grid.basis
    projected = abs(p.parameters.NMPTrans) > 1
    # Index 0 is fixed for every factor involving a localized spin.
    fixed = Int(p.nlocal > 0)
    count = p.model == :spin ? 1 : fixed + (projected ? 1 : p.sub) * basis
    emit("Gutzwiller", "gutzwilleridx.def") do io
        header(io, "NGutzwillerIdx", count, ""; complex_type=0)
        for i in 0:p.nsite-1
            id = if i < p.nlocal
                0
            else
                cell, a = divrem(i - p.nlocal, basis)
                rank = projected ? 0 : first(p.grid.origins[cell+1])
                fixed + rank * basis + a
            end
            @printf(io, "%5d  %5d\n", i, id)
        end
        write_flags(io, count, fixed)
    end
    emit("Jastrow", "jastrowidx.def") do io
        # Without projection, number pairs at their first occurrence in the
        # lower triangle. With projection StdFace walks displacements from
        # the origin, identifying R with -R. This affects restart indices.
        key(i, j) = min(orbital(p, i, j, projected), orbital(p, j, i, projected))
        ids = Dict{Int,Int}()
        if projected && p.model != :spin
            zero_cell = grid_index(p.grid, (0,0,0))
            for cell in 0:p.ncells-1
                inverse = grid_index(p.grid, .-grid_coordinates(p.grid, cell))
                inverse < cell && continue
                # When R = -R, the two basis sites are interchangeable.
                for a in 0:basis-1, b in 0:basis-1
                    inverse == cell && b > a && continue
                    cell == zero_cell && a == b && continue
                    get!(ids, key(zero_cell * basis + a, cell * basis + b), fixed + length(ids))
                end
            end
        else
            for i in 1:p.nsite-p.nlocal-1, j in 0:i-1
                get!(ids, key(i, j), fixed + length(ids))
            end
        end
        header(io, "NJastrowIdx", fixed + length(ids), ""; complex_type=0)
        for i in 0:p.nsite-1, j in 0:p.nsite-1
            i == j && continue
            id = min(i, j) < p.nlocal ? 0 : ids[key(i - p.nlocal, j - p.nlocal)]
            @printf(io, "%5d  %5d  %5d\n", i, j, id)
        end
        write_flags(io, fixed + length(ids), fixed)
    end
end

function orbital_index(p, i, j)
    li, x = divrem(i, p.n)
    lj, y = divrem(j, p.n)
    # Kondo stores (local,local), (itinerant,local),
    # (local,itinerant), (itinerant,itinerant) for each cell pair.
    id = orbital(p, x, y) * p.layers^2 + lj * p.layers + li
    coords(site) = grid_coordinates(p.grid, site ÷ p.grid.basis)
    displacement = coords(y) .- coords(x)
    sign = boundary_sign(p.grid, displacement)
    return id, sign
end

function write_variational(emit, p)
    write_density_factors(emit, p)
    n, sub = p.n, p.sub
    basis = p.grid.basis
    count = n * sub * basis * p.layers^2
    emit("Orbital", "orbitalidx.def") do io
        header(io, "NOrbitalIdx", count, ""; complex_type=p.complex_type)
        for i in 0:p.nsite-1, j in 0:p.nsite-1
            id, sign = orbital_index(p, i, j)
            @printf(io, "%5d  %5d  %5d", i, j, id)
            any(p.grid.anti) && @printf(io, "  %5d", sign)
            println(io)
        end
        write_flags(io, count)
    end
    p.parallel && write_parallel_orbitals(emit, p, count)
    emit("TransSym", "qptransidx.def") do io
        header(io, "NQPTrans", sub, "======== TrIdx_TrWeight_and_TrIdx_i_xi ======")
        for k in 0:sub-1
            println(io, k, "    1.00000")
        end
        for k in 0:sub-1, i in 0:p.nsite-1
            layer, x = divrem(i, n)
            cell, a = divrem(x, basis)
            position = grid_coordinates(p.grid, cell) .+ p.grid.translations[k+1]
            sign = boundary_sign(p.grid, position)
            target = layer * n + grid_index(p.grid, position) * basis + a
            @printf(io, "%5d  %5d  %5d  %5d\n", k, i, target, sign)
        end
    end
end

function write_flags(io, count, fixed=0)
    for i in 0:count-1
        @printf(io, "%5d  %5d\n", i, Int(i >= fixed))
    end
end
