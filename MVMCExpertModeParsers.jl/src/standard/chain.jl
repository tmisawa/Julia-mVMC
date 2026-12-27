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
    hops = Pair{NTuple{4,Int},Float64}[]
    density = Pair{NTuple{2,Int},Float64}[]
    for i in 0:p.n-1
        if abs(p.mu) >= 1e-12
            for spin in 0:1
                push!(hops, (i, spin, i, spin) => p.mu)
            end
        end
        for d in 1:3
            wraps, j = divrem(i + d, p.n)
            push!(density, (i, j) => p.v[d])
            # StdFace_trans skips zero hoppings before merging. Coulomb
            # terms, even when zero, establish the ordering of later bonds.
            abs(p.t[d]) < 1e-12 && continue
            value = p.phase == 180 && isodd(wraps) ? -p.t[d] : p.t[d]
            for spin in 0:1
                push!(hops, (j, spin, i, spin) => value, (i, spin, j, spin) => value)
            end
        end
    end
    return merge_terms(hops), merge_terms(density; symmetric=true)
end

function write_hamiltonian(emit, p)
    n = p.n
    emit("LocSpin", "locspn.def") do io
        header(io, "NlocalSpin", 0, "========i_1LocSpn_0IteElc ======"; width=32)
        for i in 0:n-1
            @printf(io, "%5d  %5d\n", i, 0)
        end
    end
    hops, density = chain_terms(p)
    emit("Trans", "trans.def") do io
        header(io, "NTransfer", length(hops), "========i_j_s_tijs======"; width=24)
        for (indices, value) in hops
            @printf(io, "%5d %5d %5d %5d %25.15f %25.15f\n", indices..., value, 0.0)
        end
    end
    if abs(p.u) > 1e-6
        emit("CoulombIntra", "coulombintra.def") do io
            header(io, "NCoulombIntra", n, "================== CoulombIntra ================")
            for i in 0:n-1
                @printf(io, "%5d %25.15f\n", i, p.u)
            end
        end
    end
    if !isempty(density)
        emit("CoulombInter", "coulombinter.def") do io
            header(io, "NCoulombInter", length(density), "================== CoulombInter ================")
            for ((i, j), value) in density
                @printf(io, "%5d %5d %25.15f\n", i, j, value)
            end
        end
    end
end

function write_correlations(emit, p)
    emit("OneBodyG", "greenone.def") do io
        header(io, "NCisAjs", 2p.n, "======== Green functions ======"; width=31)
        for s in 0:1, j in 0:p.n-1
            @printf(io, "%5d %5d %5d %5d\n", 0, s, j, s)
        end
    end
    emit("TwoBodyG", "greentwo.def") do io
        header(io, "NCisAjsCktAltDC", 6p.n, "======== Green functions for Sq AND Nq ======")
        for s in 0:1, t in 0:1, j in 0:p.n-1, u in 0:1
            if s == t
                row = (0, s, 0, s, j, u, j, u)
            else
                u == t || continue
                row = (0, s, j, s, j, t, 0, t)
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

function write_variational(emit, p)
    n, sub = p.n, p.sub
    # With momentum projection the density factors have full translation symmetry.
    density_sub = abs(p.parameters.NMPTrans) == 1 ? sub : 1
    emit("Gutzwiller", "gutzwilleridx.def") do io
        header(io, "NGutzwillerIdx", density_sub, ""; complex_type=0)
        for i in 0:n-1
            @printf(io, "%5d  %5d\n", i, mod(i, density_sub))
        end
        write_flags(io, density_sub)
    end
    emit("Jastrow", "jastrowidx.def") do io
        # StdFace symmetrizes the orbital indices and numbers distinct
        # unordered pairs in order of first appearance in the lower triangle.
        key(i, j) = min(orbital(i, j, n, density_sub), orbital(j, i, n, density_sub))
        ids = Dict{Int,Int}()
        for i in 1:n-1, j in 0:i-1
            get!(ids, key(i, j), length(ids))
        end
        header(io, "NJastrowIdx", length(ids), ""; complex_type=0)
        for i in 0:n-1, j in 0:n-1
            i == j && continue
            @printf(io, "%5d  %5d  %5d\n", i, j, ids[key(i, j)])
        end
        write_flags(io, length(ids))
    end
    emit("Orbital", "orbitalidx.def") do io
        header(io, "NOrbitalIdx", n * sub, ""; complex_type=p.complex_type)
        for i in 0:n-1, j in 0:n-1
            @printf(io, "%5d  %5d  %5d", i, j, orbital(i, j, n, sub))
            p.phase == 180 && @printf(io, "  %5d", j < i ? -1 : 1)
            println(io)
        end
        write_flags(io, n * sub)
    end
    emit("TransSym", "qptransidx.def") do io
        header(io, "NQPTrans", sub, "======== TrIdx_TrWeight_and_TrIdx_i_xi ======")
        for k in 0:sub-1
            println(io, k, "    1.00000")
        end
        for k in 0:sub-1, i in 0:n-1
            sign = p.phase == 180 && i + k >= n ? -1 : 1
            @printf(io, "%5d  %5d  %5d  %5d\n", k, i, mod(i + k, n), sign)
        end
    end
end

function write_flags(io, count)
    for i in 0:count-1
        @printf(io, "%5d  %5d\n", i, 1)
    end
end
