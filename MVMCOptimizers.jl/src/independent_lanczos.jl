# Basis (ψ, H′ψ) and its image (Hψ, HH′ψ). Keep the written CACA
# order, including contractions when two factors share an orbital.
struct IndependentPower{K}
    base::FixedPowerCache{K}
    physical::Vector{Tuple{NTuple{4,Int},Float64}}
    basis::Vector{Tuple{NTuple{4,Int},Float64}}
    counts::Dict{K,Int}
end

function independent_cache(data, complex_mode)
    p=data.modpara
    !complex_mode &&
    p.nex_update_path==0 &&
    p.lanczos_step==1 &&
    isempty(data.green_one_terms) &&
    isempty(data.green_two_terms) &&
    isempty(data.green_two_ex_terms) &&
    isempty(data.coulomb_intra_terms) &&
    isempty(data.coulomb_inter_terms) &&
    isempty(data.hund_terms) &&
    isempty(data.exchange_terms) &&
    isempty(data.pair_hop_terms) &&
    isempty(data.nbody_g) &&
    isempty(data.nbody_inter_all) &&
    !has_rbm_terms(data) ||
        throw(ArgumentError("Independent Lanczos requires real Trans and InterAll only"))
    n=p.nsite
    physical=Tuple{NTuple{4,Int},Float64}[]
    basis=similar(physical, 0)
    function add!(table, a, b, value)
        isreal(value) && a[2]+b[2]==a[4]+b[4] ||
            throw(ArgumentError("Independent Lanczos terms must be real and conserve Sz"))
        # C skips zero terms before applying the operator or counting a row.
        iszero(value) && return
        ops=(gc_pair(n, a...)..., gc_pair(n, b...)...)
        push!(table, (ops, real(value)))
    end
    # Two zero slots are the identity in a one-body row.
    identity=(-1, 0, -1, 0)
    for t in data.transfer_terms
        add!(physical, (t.site1, t.spin1, t.site2, t.spin2), identity, -t.value)
    end
    for t in data.inter_all_terms
        add!(
            physical,
            (t.site0, t.spin0, t.site1, t.spin1),
            (t.site2, t.spin2, t.site3, t.spin3),
            t.value,
        )
    end
    for t in data.ls_terms
        onebody=length(t.factors)==1
        add!(
            basis,
            t.factors[1],
            onebody ? identity : t.factors[2],
            onebody ? -t.value : t.value,
        )
    end
    base=fixed_power_cache(data)
    return IndependentPower(base, physical, basis, Dict{keytype(base.tables[1]),Int}())
end

function independent_value!(cache, x, k, data, state)::KrylovAmplitude
    k==0 && return fixed_scaled_power!(cache.base, x, 0, data, state, false)
    table=cache.base.tables[k+1]
    haskey(table, x) && return table[x]
    row=cache.base.rows[k]
    empty!(row.moves)
    for (ops, t) in (k==1 ? cache.basis : cache.physical)
        y, sgn=fock_apply(x, ops)
        iszero(sgn) && continue
        push!(row.moves, (y, sgn*t))
    end
    # Count the raw physical transitions for both images before merging.
    k==3 && (cache.counts[x]=2 * length(row.moves))
    result=power_apply!(row) do y
        independent_value!(cache, y, max(0, k-2), data, state)
    end
    return table[x]=result
end
