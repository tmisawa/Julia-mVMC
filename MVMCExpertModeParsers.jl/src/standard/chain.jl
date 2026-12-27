# StdFace sums repeated couplings in order of first occurrence, then
# drops small coefficients. On short rings different distances can give
# the same bond. Density interactions also identify the reversed pair.
function merge_terms(terms::Vector{Pair{K,Float64}}; symmetric=false) where {K}
    order = K[]
    sums = Dict{K,Float64}()
    for (key, value) in terms
        if symmetric && haskey(sums, reverse(key))
            key = reverse(key)
        end
        haskey(sums, key) || push!(order, key)
        sums[key] = get(sums, key, 0.0) + value
        isfinite(sums[key]) || throw(ArgumentError("Nonfinite coefficient at $key"))
    end
    return [key => sums[key] for key in order if abs(sums[key]) > 1e-6]
end

function chain_terms(p)
    c = p.couplings
    hops = Pair{NTuple{4,Int},Float64}[]
    density = Pair{NTuple{2,Int},Float64}[]
    hund, exchange = similar(density, 0), similar(density, 0)
    function add_spin(i, j, coupling)
        # StdFace_GeneralJ uses Hund and CoulombInter for the longitudinal
        # part and Exchange for the transverse part of spin-1/2 exchange.
        push!(density, (i, j) => -coupling.z / 4)
        push!(hund, (i, j) => -coupling.z / 2)
        push!(exchange, (i, j) => -coupling.xy / 2)
    end
    function add_field(i, mu)
        for spin in 0:1
            value = mu + (spin == 0 ? c.field : -c.field) / 2
            abs(value) >= 1e-12 && push!(hops, (i, spin, i, spin) => value)
        end
    end
    for cell in 0:p.n-1
        if p.model == :spin
            add_field(cell, 0.0)
            # The single-ion term comes first, even if D = 0. A bond
            # wrapping onto the same site then merges into this entry.
            add_spin(cell, cell, (xy=0.0, z=c.anisotropy))
            for d in 1:3
                add_spin(cell, mod(cell + d, p.n), c.j[d])
            end
            continue
        end
        i = cell + p.nlocal
        add_field(i, c.mu)
        if p.model == :kondo
            add_spin(i, cell, c.j)
            add_field(cell, 0.0)
        end
        for d in 1:3
            wraps, to = divrem(cell + d, p.n)
            j = to + p.nlocal
            push!(density, (i, j) => c.v[d])
            # StdFace_trans skips zero hoppings before merging. Coulomb
            # terms, even when zero, establish the ordering of later bonds.
            abs(c.t[d]) < 1e-12 && continue
            value = p.phase == 180 && isodd(wraps) ? -c.t[d] : c.t[d]
            for spin in 0:1
                push!(hops, (j, spin, i, spin) => value, (i, spin, j, spin) => value)
            end
        end
    end
    symmetric(terms) = merge_terms(terms; symmetric=true)
    return merge_terms(hops), symmetric(density), symmetric(hund), symmetric(exchange)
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
    hops, density, hund, exchange = chain_terms(p)
    emit("Trans", "trans.def") do io
        header(io, "NTransfer", length(hops), "========i_j_s_tijs======"; width=24)
        for (indices, value) in hops
            @printf(io, "%5d %5d %5d %5d %25.15f %25.15f\n", indices..., value, 0.0)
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
end

function write_correlations(emit, p)
    # Measure from the origin of each layer. Omit hopping between distinct
    # localized spins. Kondo still requests both mixed-layer blocks.
    origins = 0:p.n:p.nsite-1
    emit("OneBodyG", "greenone.def") do io
        count = 2 * (p.layers * p.nsite - max(0, p.nlocal - 1))
        header(io, "NCisAjs", count, "======== Green functions ======"; width=31)
        for i in origins, s in 0:1, j in 0:p.nsite-1
            i != j && max(i, j) < p.nlocal && continue
            @printf(io, "%5d %5d %5d %5d\n", i, s, j, s)
        end
    end
    emit("TwoBodyG", "greentwo.def") do io
        count = 6 * p.layers * p.nsite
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

# Translating both sites by a multiple of Lsub leaves an orbital unchanged.
function orbital(i, j, n, sub)
    origin = mod(i, sub)
    return origin * n + mod(j - i + origin, n)
end

function write_density_factors(emit, p)
    # With momentum projection the density factors have full translation symmetry.
    sub = abs(p.parameters.NMPTrans) == 1 ? p.sub : 1
    # Index 0 is fixed for every factor involving a localized spin.
    fixed = Int(p.nlocal > 0)
    count = p.model == :spin ? 1 : fixed + sub
    emit("Gutzwiller", "gutzwilleridx.def") do io
        header(io, "NGutzwillerIdx", count, ""; complex_type=0)
        for i in 0:p.nsite-1
            id = i < p.nlocal ? 0 : fixed + mod(i - p.nlocal, sub)
            @printf(io, "%5d  %5d\n", i, id)
        end
        write_flags(io, count, fixed)
    end
    emit("Jastrow", "jastrowidx.def") do io
        # StdFace symmetrizes the orbital indices and numbers distinct
        # unordered pairs in order of first appearance in the lower triangle.
        key(i, j) = min(orbital(i, j, p.n, sub), orbital(j, i, p.n, sub))
        ids = Dict{Int,Int}()
        for i in p.nlocal:p.nsite-1, j in p.nlocal:i-1
            get!(ids, key(i, j), fixed + length(ids))
        end
        header(io, "NJastrowIdx", fixed + length(ids), ""; complex_type=0)
        for i in 0:p.nsite-1, j in 0:p.nsite-1
            i == j && continue
            id = min(i, j) < p.nlocal ? 0 : ids[key(i, j)]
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
    id = orbital(x, y, p.n, p.sub) * p.layers^2 + lj * p.layers + li
    sign = p.phase == 180 && y < x ? -1 : 1
    return id, sign
end

function write_variational(emit, p)
    write_density_factors(emit, p)
    n, sub = p.n, p.sub
    count = n * sub * p.layers^2
    emit("Orbital", "orbitalidx.def") do io
        header(io, "NOrbitalIdx", count, ""; complex_type=p.complex_type)
        for i in 0:p.nsite-1, j in 0:p.nsite-1
            id, sign = orbital_index(p, i, j)
            @printf(io, "%5d  %5d  %5d", i, j, id)
            p.phase == 180 && @printf(io, "  %5d", sign)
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
            sign = p.phase == 180 && x + k >= n ? -1 : 1
            @printf(io, "%5d  %5d  %5d  %5d\n", k, i, layer * n + mod(x + k, n), sign)
        end
    end
end

function write_flags(io, count, fixed=0)
    for i in 0:count-1
        @printf(io, "%5d  %5d\n", i, Int(i >= fixed))
    end
end
