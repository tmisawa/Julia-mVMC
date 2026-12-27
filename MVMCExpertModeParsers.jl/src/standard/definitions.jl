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
        haskey(sums, key) || push!(order, key)
        sums[key] = get(sums, key, zero(V)) + value
        isfinite(sums[key]) || throw(ArgumentError("Nonfinite coefficient at $key"))
    end
    return [key => sums[key] for key in order if abs(sums[key]) > 1e-6]
end

function lattice_terms(p)
    c = p.couplings
    hops = Pair{NTuple{4,Int},ComplexF64}[]
    products = Pair{SpinProduct,ComplexF64}[]
    density = Pair{NTuple{2,Int},Float64}[]
    hund, exchange = similar(density, 0), similar(density, 0)
    function add_spin(i, j, coupling)
        # StdFace_GeneralJ uses Hund and CoulombInter for the longitudinal
        # part. The transverse terms use Exchange or InterAll.
        push!(density, (i, j) => -coupling.z / 4)
        push!(hund, (i, j) => -coupling.z / 2)
        add_transverse!(exchange, products, i, j, coupling)
    end
    function add_field(i, mu)
        for spin in 0:1
            value = mu + (spin == 0 ? c.field : -c.field) / 2
            abs(value) >= 1e-12 && push!(hops, (i, spin, i, spin) => value)
        end
        if abs(c.transverse) >= 1e-12
            push!(hops, (i,1,i,0) => c.transverse, (i,0,i,1) => conj(c.transverse))
        end
    end
    basis = p.grid.basis
    for cell in 0:p.ncells-1
        origin = grid_coordinates(p.grid.dims, cell)
        offset = cell * basis
        if p.model == :spin
            for site in offset:offset+basis-1
                add_field(site, 0.0)
                # Include a zero D term so bonds wrapping onto the same
                # site merge into it in the same order as StdFace.
                add_spin(site, site, spin_tensor(0.0, 0.0, c.anisotropy))
            end
        else
            for site in offset:offset+basis-1
                add_field(site + p.nlocal, c.mu)
            end
            if p.model == :kondo
                for site in offset:offset+basis-1
                    add_spin(site + p.nlocal, site, c.j)
                    add_field(site, 0.0)
                end
            end
        end
        for (d, bond) in enumerate(p.grid.bonds)
            position = origin .+ bond.shift
            i = offset + bond.source
            j = grid_index(p.grid.dims, position) * basis + bond.target
            if p.model == :spin
                add_spin(i, j, c.j[d])
                continue
            end
            i += p.nlocal
            j += p.nlocal
            push!(density, (i, j) => c.v[d])
            # StdFace_trans skips zero hoppings before merging. Coulomb
            # terms, even when zero, establish the ordering of later bonds.
            abs(c.t[d]) < 1e-12 && continue
            value = boundary_sign(p.grid, position) * c.t[d]
            for spin in 0:1
                push!(hops, (j, spin, i, spin) => value, (i, spin, j, spin) => value)
            end
        end
    end
    symmetric(terms) = merge_terms(terms; symmetric=true)
    transfer = merge_terms(hops)
    interall = merge_spin_products(products)
    # Every InterAll product generated here changes spin in at least one
    # bilinear. At fixed Sz C checks each bilinear separately, even if their
    # product conserves Sz. The spin-conserving XXZ case uses Exchange.
    if !isempty(interall) && p.parameters.var"2Sz" ∉ (nothing, -1)
        throw(ArgumentError("Spin-changing InterAll requires a GC model or 2Sz=-1"))
    end
    if p.complex_type == 0 &&
       (any(t -> !isreal(t.second), transfer) || any(t -> !isreal(t.second), interall))
        throw(ArgumentError("Complex interactions require ComplexType=1"))
    end
    return transfer, symmetric(density), symmetric(hund), symmetric(exchange), interall
end

function write_pairs(emit, name, description, pairs)
    isempty(pairs) && return
    emit(name, lowercase(name) * ".def") do io
        header(io, "N" * name, length(pairs), description)
        for ((i, j), value) in pairs
            @printf(io, "%5d %5d %25.15f\n", i, j, value)
        end
    end
end

function write_hamiltonian(emit, p)
    emit("LocSpin", "locspn.def") do io
        header(io, "NlocalSpin", p.nlocal, "========i_1LocSpn_0IteElc ======"; width=32)
        for i in 0:p.nsite-1
            @printf(io, "%5d  %5d\n", i, Int(i < p.nlocal))
        end
    end
    hops, density, hund, exchange, interall = lattice_terms(p)
    emit("Trans", "trans.def") do io
        header(io, "NTransfer", length(hops), "========i_j_s_tijs======"; width=24)
        for (indices, value) in hops
            @printf(io, "%5d %5d %5d %5d %25.15f %25.15f\n", indices..., real(value), imag(value))
        end
    end
    if p.model != :spin && abs(p.couplings.u) > 1e-6
        emit("CoulombIntra", "coulombintra.def") do io
            header(io, "NCoulombIntra", p.n, "================== CoulombIntra ================")
            for i in p.nlocal:p.nsite-1
                @printf(io, "%5d %25.15f\n", i, p.couplings.u)
            end
        end
    end
    write_pairs(emit, "CoulombInter", "================== CoulombInter ================", density)
    write_pairs(emit, "Hund", "=============== Hund coupling ===============", hund)
    write_pairs(emit, "Exchange", "====== ExchangeCoupling coupling ============", exchange)
    write_spin_products(emit, interall)
end

function write_correlations(emit, p)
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

# Fold the first cell into the reference sublattice, translating the second
# by exactly the same vector. StdFace numbers each new first cell in turn.
function orbital(p, i, j, subdims)
    dims = p.grid.dims
    basis = p.grid.basis
    cell_i, a = divrem(i, basis)
    cell_j, b = divrem(j, basis)
    origin = grid_coordinates(dims, cell_i)
    target = grid_coordinates(dims, cell_j)
    reduced = mod.(origin, subdims)
    pair = grid_index(subdims, reduced) * p.ncells + grid_index(dims, target .- origin .+ reduced)
    return (pair * basis + a) * basis + b
end

function write_density_factors(emit, p)
    # With momentum projection the density factors have full translation symmetry.
    basis = p.grid.basis
    projected = abs(p.parameters.NMPTrans) > 1
    subdims = projected ? (1, 1, 1) : p.grid.subdims
    # Index 0 is fixed for every factor involving a localized spin.
    fixed = Int(p.nlocal > 0)
    count = p.model == :spin ? 1 : fixed + prod(subdims) * basis
    emit("Gutzwiller", "gutzwilleridx.def") do io
        header(io, "NGutzwillerIdx", count, ""; complex_type=0)
        for i in 0:p.nsite-1
            id = if i < p.nlocal
                0
            else
                cell, a = divrem(i - p.nlocal, basis)
                fixed + grid_index(subdims, grid_coordinates(p.grid.dims, cell)) * basis + a
            end
            @printf(io, "%5d  %5d\n", i, id)
        end
        write_flags(io, count, fixed)
    end
    emit("Jastrow", "jastrowidx.def") do io
        # Without projection, number pairs at their first occurrence in the
        # lower triangle. With projection StdFace walks displacements from
        # the origin, identifying R with -R. This affects restart indices.
        key(i, j) = min(orbital(p, i, j, subdims), orbital(p, j, i, subdims))
        ids = Dict{Int,Int}()
        if projected && p.model != :spin
            for cell in 0:p.ncells-1
                inverse = grid_index(p.grid.dims, .-grid_coordinates(p.grid.dims, cell))
                inverse < cell && continue
                # When R = -R, the two basis sites are interchangeable.
                for a in 0:basis-1, b in 0:basis-1
                    inverse == cell && b > a && continue
                    cell == 0 && a == b && continue
                    get!(ids, key(a, cell * basis + b), fixed + length(ids))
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
    id = orbital(p, x, y, p.grid.subdims) * p.layers^2 + lj * p.layers + li
    coords(site) = grid_coordinates(p.grid.dims, site ÷ p.grid.basis)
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
            position = grid_coordinates(p.grid.dims, cell) .+ grid_coordinates(p.grid.subdims, k)
            sign = boundary_sign(p.grid, position)
            target = layer * n + grid_index(p.grid.dims, position) * basis + a
            @printf(io, "%5d  %5d  %5d  %5d\n", k, i, target, sign)
        end
    end
end

function write_flags(io, count, fixed=0)
    for i in 0:count-1
        @printf(io, "%5d  %5d\n", i, Int(i >= fixed))
    end
end
