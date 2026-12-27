include("gc_input_dump.jl")

# Variable-particle-number VMC. Use canonical Fock order for amplitudes and
# operator signs. Keep C's mutable electron labels separately for proposal draws.
# With one quadrature point C uses beta=0 and unit weight for every
# sector. Keep the supplied NSPStot in the input but ignore it in sampling.
gc_projected_spin(p) = p.nsp_gauss_leg > 1 ? p.nsp_stot : 0

const GCReal = Rational{BigInt}
const GCExact = Complex{GCReal}

# Vacuum and full filling are translation invariant. Test the original
# binary weights before spin quadrature can introduce a rounding residue.
function gc_zero_translation_sum(weights)
    isempty(weights) && return false
    all(isfinite, weights) || error("Nonfinite GC translation weight")
    length(weights) == 1 && return iszero(first(weights))
    return iszero(sum(GCExact, weights))
end

function validate_grand_canonical(data)
    p = data.modpara
    get_all_complex_flag(data) &&
    p.nlocspin == 0 &&
    p.nex_update_path == 0 &&
    p.nsrcg == 0 &&
    (p.lanczos_mode == 0 || (p.stabilized_lanczos && p.lanczos_mode==1)) &&
    p.nsp_gauss_leg >= 1 &&
    !has_rbm_terms(data) &&
    isempty(data.opt_trans) &&
    data.update_weights === nothing ||
        throw(ArgumentError("Unsupported grand canonical combination. Use run_mvmc_150"))
    if p.nsp_gauss_leg > 1
        data.i_flg_orbital_general == 0 && 0<=p.nsp_stot<=p.nsite÷2 || throw(
            ArgumentError(
                "Grand canonical spin projection requires antiparallel pairing and 0 ≤ S ≤ Nsite/2",
            ),
        )
    end
    p.two_sz == (data.i_flg_orbital_general == 0 ? 0 : -1) ||
        throw(ArgumentError("Invalid 2Sz for grand canonical pairing"))
    if data.i_flg_orbital_general == 0
        for t in data.transfer_terms
            iszero(t.value) ||
                t.spin1 == t.spin2 ||
                throw(ArgumentError("Grand canonical antiparallel Trans must conserve Sz"))
        end
        for t in data.inter_all_terms
            iszero(t.value) ||
                t.spin0 + t.spin2 == t.spin1 + t.spin3 ||
                throw(
                    ArgumentError("Grand canonical antiparallel InterAll must conserve Sz"),
                )
        end
        for t in data.nbody_inter_all
            iszero(t.value) ||
                sum(pair -> pair[2] - pair[4], t.factors) == 0 ||
                throw(
                    ArgumentError(
                        "Grand canonical antiparallel NBodyInterAll must conserve Sz",
                    ),
                )
        end
        for t in data.anomalous_terms
            iszero(t.value) ||
                t.indices[2] != t.indices[4] ||
                throw(
                    ArgumentError(
                        "Grand canonical antiparallel AnomalousTerm must conserve Sz",
                    ),
                )
        end
    end
    return nothing
end

include("skew_columns.jl")
include("gc_audit.jl")
include("gc_move_stats.jl")
include("gc_updates.jl")
include("gc_green_updates.jl")

struct GrandCanonicalCache{K,B}
    data::ExpertModeData
    slater::Vector{ComplexF64}
    anti::Bool
    triplet::Bool
    boundary_zero::Bool
    amplitudes::Dict{K,Tuple{ComplexF64,Float64}}
    envelopes::Dict{K,Float64}
    config::LanczosElectronConfig
    counter::Vector{Int}
    matrix::Matrix{ComplexF64}
    pivots::Vector{Int}
    backflow::B
    green::Union{Nothing,GCGreen{K}}
    stats::GCComponentStats
    zero_components::Dict{K,BitVector}
end

function GrandCanonicalCache(::Type{K}, data, state; bf_path = :canonical,
                             timer = CTIMER_DISABLED, kfull = 32, bf_checks = nothing,
                             stats = GCComponentStats(), complex_pair = false,
                             green_anchor = nothing) where {K}
    n = 2data.modpara.nsite
    counts = zeros(Int, MVMCExpertModeParsers.projection_layout(data).n_proj)
    cfg = LanczosElectronConfig(zeros(Int, n), Int[], zeros(Int, n), counts)
    triplet = false
    if data.modpara.nsp_gauss_leg > 1
        idx, sgn, v = build_orbital_idx_sgn_matrices(data)
        F = sgn .* v[idx .+ 1]
        triplet = F == -transpose(F)
        data.modpara.nsp_stot > 0 &&
            F == transpose(F) &&
            error("A singlet pairing matrix has no finite-spin component")
    end
    nt = min(abs(data.modpara.nmp_trans), length(data.para_qp_trans))
    boundary_zero = data.modpara.grand_canonical &&
                    gc_zero_translation_sum(view(data.para_qp_trans, 1:nt))
    check = bf_check_workspace(data, bf_checks)
    trial = bf_path === :legacy ?
        BFPairTrial(complex_pair || get_all_complex_flag(data) ? ComplexF64 : Float64,
                    data.modpara.nelec) : nothing
    updates = bf_path in (:fsz, :legacy) ?
        BFUpdates(K, 2data.modpara.nelec, length(data.qp_weights.qp_full_weight),
                  data.modpara.nsite, kfull, check, bf_checks; pair = trial) : nothing
    if bf_path === :fsz && timer.profile !== nothing
        timer.profile.kfull = kfull
    end
    return GrandCanonicalCache(
        data,
        state.slater_matrix.slater_elm,
        data.i_flg_orbital_general == 0,
        triplet,
        boundary_zero,
        Dict{K,Tuple{ComplexF64,Float64}}(),
        Dict{K,Float64}(),
        cfg,
        state.electron_config.counter,
        zeros(ComplexF64, n, n),
        zeros(Int, n),
        isempty(data.bf_params) ? nothing :
            BackflowBasis(data; update_rows = bf_path in (:legacy, :fsz), timer, updates,
                          nbody = bf_nbody_options(data), complex_pair),
        data.modpara.grand_canonical && data.modpara.lanczos_mode == 0 && n > GC_CACHE_BITS ?
            GCGreen(K, data, counts, green_anchor) : nothing,
        stats,
        Dict{K,BitVector}(),
    )
end

# Zero-based spin orbital. Systems above 64 sites use BigInt masks.
# Inspect one bit without allocating a shifted copy of the entire state.
@inline fock_occupied(mask::Integer, i) = isodd(mask >> i)
@inline fock_occupied(mask::BigInt, i) = Base.GMP.MPZ.tstbit(mask, i)

function gc_config!(cache, mask)
    cfg = cache.config
    n = 0
    for i in eachindex(cfg.ele_num)
        occupied = fock_occupied(mask, i-1)
        cfg.ele_num[i] = occupied
        if occupied
            n += 1
            cfg.ele_idx[n] = i-1
        end
    end
    return cfg
end

function gc_projected_zero(cache, mask, n)
    p = cache.data.modpara
    sites = p.nsite
    cache.boundary_zero && n in (0, 2sites) && return true
    cache.anti && 2count_ones(mask >> sites) != n && return true
    spin = gc_projected_spin(p)
    doubles = count_ones(mask & (mask >> sites))
    path = p.nex_update_path
    return (path in (4, 5) && doubles != 0) || (path == 6 && 2doubles != n) ||
           n-2doubles < 2spin || (cache.triplet && isodd(n÷2-spin))
end

const GC_CACHE_BITS = 16
const GC_AMPLITUDE_LIMIT = 1 << GC_CACHE_BITS

# ExpertModeData allows deferred weight initialization. Narrow it once
# before entering the per-component loops.
gc_weights(cache) = cache.data.qp_weights.qp_full_weight::Vector{ComplexF64}

function gc_amplitude!(cache, mask)::Tuple{ComplexF64,Float64}
    cached = get(cache.amplitudes, mask, nothing)
    cached === nothing || return cached
    n = count_ones(mask)
    gc_projected_zero(cache, mask, n) && return (zero(ComplexF64), 0.0)
    data = cache.data
    sites = data.modpara.nsite
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, data)
    projection = log_proj_val(cfg.ele_proj_cnt, data)
    cache.backflow === nothing || bf_slater!(cache, cfg, n, sites)
    matrix = view(cache.matrix, 1:n, 1:n)
    weights = gc_weights(cache)
    amplitude = zero(ComplexF64)
    data.modpara.grand_canonical && (cache.stats.direct_value += length(weights))
    record = data.modpara.grand_canonical && 2sites <= GC_CACHE_BITS && length(weights) > 1
    nodes = nothing
    envelope = 0.0
    pair = cache.backflow === nothing ? nothing : cache.backflow.pair
    for q in eachindex(weights)
        if pair !== nothing && n == 2size(pair.f, 1)
            pf, regular = bf_pair_factor!(pair, cache.slater, cfg.ele_idx, sites, q)
            if length(weights) > 1 && !regular
                nodes === nothing && (nodes = falses(length(weights)))
                nodes[q] = true
            end
            amplitude += weights[q]*pf
            continue
        end
        offset = (q-1)*(2sites)^2
        for j = 1:n, i = 1:n
            matrix[i, j] = cache.slater[offset+cfg.ele_idx[i]*2sites+cfg.ele_idx[j]+1]
        end
        if n == 0
            amplitude += weights[q]
            continue
        end
        usable = _full_skew_usable(_ordinary_zsktf2_c_order!(matrix, cache.pivots), matrix)
        pf = usable ? utu2pfa(n, matrix, n, cache.pivots) : zero(ComplexF64)
        if record && iszero(pf)
            nodes === nothing && (nodes = falses(length(weights)))
            nodes[q] = true
        end
        usable || continue
        term = weights[q]*pf
        amplitude += term
        data.modpara.lanczos_guide_eps > 0 && (envelope += abs(term))
    end
    isfinite(amplitude) && isfinite(projection) ||
        error("Nonfinite grand canonical amplitude")
    if length(cache.amplitudes) >= GC_AMPLITUDE_LIMIT
        empty!(cache.amplitudes)
        empty!(cache.envelopes)
        empty!(cache.zero_components)
    end
    nodes === nothing || (cache.zero_components[mask] = nodes)
    data.modpara.lanczos_guide_eps > 0 && (cache.envelopes[mask] = envelope)
    return cache.amplitudes[mask] = (amplitude, projection)
end

# Rejection sampling gives every residue equal probability. General pairing
# uses the original modulo draws to retain the upstream sequence.
function gc_draw(rng, bound, anti)
    bound > 0 || error("Empty GC proposal domain")
    anti || return rng_mod(rng, bound)
    threshold = (UInt64(1)<<32) % bound
    x = rng_rand32(rng)
    while x < threshold
        x = rng_rand32(rng)
    end
    return Int(x % UInt32(bound))
end

@inline function gc_pick(mask, first, n, full, k)
    # Keep the ascending orbital order used by C. Drop the first k matches,
    # then check the selected bit belongs to the requested spin sector.
    0 <= k < n || error("Invalid grand canonical proposal")
    bits = (full ? mask : ~mask) >> first
    for _ in 1:k
        bits &= bits - one(bits)
    end
    iszero(bits) && error("Invalid grand canonical proposal")
    offset = trailing_zeros(bits)
    offset < n || error("Invalid grand canonical proposal")
    return first + offset
end

function gc_pick(mask::BigInt, first, n, full, k)
    0 <= k < n || error("Invalid grand canonical proposal")
    # The GMP scans include zero bits beyond the highest occupied orbital.
    # Check the sector bound and the no-match sentinel before advancing.
    i = first
    for _ in 0:k
        bit = full ? Base.GMP.MPZ.scan1(mask, i) : Base.GMP.MPZ.scan0(mask, i)
        i <= bit < first+n || error("Invalid grand canonical proposal")
        i = bit+1
    end
    return i-1
end

function gc_initial_count(cache, restart = nothing)
    p = cache.data.modpara
    n = 2*((p.gc_init_nelec < 0 ? p.nsite : p.gc_init_nelec) ÷ 2)
    gc_projected_spin(p) > 0 && return n
    if restart !== nothing
        # A changed pair function can make the previous SR state forbidden.
        !(cache.triplet && isodd(restart÷2)) && return restart
        (p.gc_init_nelec < 0 || isodd(n÷2)) && (n = 0)
        n == 0 && cache.boundary_zero && (n = 4)
        n <= 2p.nsite || error("No GC spin sector available for restart")
    end
    cache.triplet && isodd(n÷2) &&
        error("NGCInitNelec=$n is forbidden by S=0 projection of an antisymmetric pair function")
    return n
end

function gc_start(cache::GrandCanonicalCache{K}, rng, labels, restart, updates) where {K}
    p = cache.data.modpara
    sites = p.nsite
    n = gc_initial_count(cache, restart)
    fill!(labels, -1)
    if gc_projected_spin(p) > 0
        return gc_spin_start(cache, rng, n, restart, labels, updates)
    end
    for attempt = 1:100
        mask = zero(K)
        for j = 0:(n-1)
            first = cache.anti && j >= n÷2 ? sites : 0
            span = cache.anti ? sites : 2sites
            remaining = span - (cache.anti ? j % (n÷2) : j)
            i = gc_pick(mask, first, span, false, gc_draw(rng, remaining, cache.anti))
            labels[j+1] = i
            mask |= one(K)<<i
        end
        psi, proj = gc_current!(updates, cache, labels, mask)
        !iszero(psi) && return mask, log(abs(psi))+proj
        cache.stats.composite_zero += 1
        n in (0, 2sites) && break
    end
    error("Could not initialize a nonzero grand canonical configuration")
end

function gc_spin_sectors(cache, initial, restart = nothing)
    p = cache.data.modpara
    sites, s = p.nsite, p.nsp_stot
    sectors = collect(s:(sites-s))
    cache.triplet && filter!(m->iseven(m-s), sectors)
    if restart === nothing
        p.gc_init_nelec >= 0 && filter!(m->2m==initial, sectors)
        return sort!(sectors; by = m->abs(2m-initial))
    end
    # Prefer the restored count, then an explicit initial count, then
    # progressively more distant sectors (smaller N first for ties).
    return sort!(sectors; by = m->2m == restart ? -2 :
                                  p.gc_init_nelec >= 0 && 2m == initial ? -1 :
                                  abs(2m-restart))
end

function gc_spin_start(cache::GrandCanonicalCache{K}, rng, initial, restart, labels, updates) where {K}
    p = cache.data.modpara
    sites, s = p.nsite, p.nsp_stot
    sectors = gc_spin_sectors(cache, initial, restart)
    for m in sectors, _ = 1:100
        low = max(0, 2m-sites)
        doubles = low + gc_draw(rng, m-s-low+1, true)
        mask = zero(K)
        for k = 0:(2m-doubles-1)
            used = mask | (mask >> sites)
            i = gc_pick(used, 0, sites, false, gc_draw(rng, sites-k, true))
            k<m && (mask |= one(K)<<i)
            (k<doubles || k>=m) && (mask |= one(K)<<(i+sites))
        end
        gc_sorted_labels!(labels, mask)
        psi, proj = gc_current!(updates, cache, labels, mask)
        !iszero(psi) && return mask, log(abs(psi))+proj
        cache.stats.composite_zero += 1
    end
    error("No supported initial sector for S=$s and NGCInitNelec=$(p.gc_init_nelec)")
end

# Single-pair updates cannot cross a forbidden particle sector. Mix in
# global balanced redraws, two-pair moves and (for S>0) spin exchanges.
function gc_bridge(cache, mask, logold, rng, u, sites, m, labels, updates, moves)
    gc_move_select!(moves, u < 1 ? 6 : u < 9 ? 4 : u < 17 ? 5 : 7)
    proposed = mask
    ratio = 1.0
    if u<1
        left = sites
        proposed = zero(mask)
        for i = 0:(2sites-1)
            take = gc_draw(rng, 2sites-i, true)<left
            left -= take
            take == (i<sites) && (proposed |= one(mask)<<i)
        end
    elseif u<17
        remove = u>=9
        choices = remove ? m : sites-m
        choices >= 2 || return mask, logold
        reverse = sites-choices+2
        ratio = ((choices/reverse)*((choices-1)/(reverse-1)))^2
        for offset in (0, sites)
            a = gc_draw(rng, choices, true)
            b = gc_draw(rng, choices-1, true)
            i = gc_pick(mask, offset, sites, remove, a)
            j = gc_pick(mask, offset, sites, remove, b+(b>=a))
            proposed = xor(proposed, (one(mask)<<i)|(one(mask)<<j))
        end
    else
        up = mask & ((one(mask)<<sites)-one(mask))
        down = mask >> sites
        singles = xor(up, down)
        choices = count_ones(singles)÷2
        choices > 0 || return mask, logold
        i = gc_pick(up & singles, 0, sites, true, gc_draw(rng, choices, true))
        j = gc_pick(down & singles, 0, sites, true, gc_draw(rng, choices, true))
        flip = (one(mask)<<i)|(one(mask)<<j)
        proposed = xor(mask, flip|(flip<<sites))
    end
    gc_move_propose!(moves)
    draw = rng_real2(rng)
    if updates !== nothing
        gc_sorted_labels!(updates.trial, proposed)
        return gc_try_update!(updates, cache, labels, mask, proposed, logold,
                              :bridge, 0, 0, ratio, draw, moves)
    end
    psi, proj = gc_amplitude!(cache, proposed)
    iszero(psi) && return gc_reject_zero!(cache, mask, logold)
    lognew = log(abs(psi))+proj
    if log(draw)<2*(lognew-logold)+log(ratio)
        gc_move_accept!(moves)
        labels === nothing || gc_sorted_labels!(labels, proposed)
        return proposed, lognew
    end
    return mask, logold
end

function gc_sorted_labels!(labels, mask)
    fill!(labels, -1)
    k = 0
    for i in eachindex(labels)
        fock_occupied(mask, i-1) || continue
        k += 1
        labels[k] = i-1
    end
end

function gc_edit_labels!(labels, n, hop, add, a, b, i, j)
    if hop
        labels[a] = j
    elseif add
        labels[n+1], labels[n+2] = i, j
    else
        # C dumps the inactive suffix as well as the occupied labels.
        labels[b], labels[n] = labels[n], labels[b]
        labels[a], labels[n-1] = labels[n-1], labels[a]
    end
end

function gc_step!(
    cache::GrandCanonicalCache{K},
    mask::K,
    logold,
    labels,
    rng,
    updates,
    ::Val{trace},
    moves = nothing,
)::Tuple{K,Float64} where {K,trace}
    n = count_ones(mask)
    sites = cache.data.modpara.nsite
    full = 2sites
    anti = cache.anti
    if cache.data.modpara.nsp_gauss_leg > 1
        bridge = 64rng_real2(rng)
        if bridge < (gc_projected_spin(cache.data.modpara) > 0 ? 25 : 17)
            active = trace || updates !== nothing ? labels : nothing
            return gc_bridge(cache, mask, logold, rng, bridge, sites, n÷2, active, updates, moves)
        end
    end
    u = rng_real2(rng)
    hop = 0<n<full && u<0.5
    add = n==0 || (n<full && u<0.75)
    gc_move_select!(moves, hop ? 1 : add ? 2 : 3)
    ratio = 1.0
    a = b = 0
    if hop
        if anti
            offset = sites*gc_draw(rng, 2, true)
            i = gc_pick(mask, offset, sites, true, gc_draw(rng, n÷2, true))
            j = gc_pick(mask, offset, sites, false, gc_draw(rng, sites-n÷2, true))
        else
            a = rng_mod(rng, n)+1
            i = labels[a]
            j = gc_pick(mask, 0, full, false, rng_mod(rng, full-n))
        end
    else
        forward = add ? full-n : n
        reverse = full-forward+2
        ratio = (reverse == full ? 1.0 : 0.25)/(forward == full ? 1.0 : 0.25)
        if anti
            i = gc_pick(mask, 0, sites, !add, gc_draw(rng, forward÷2, true))
            j = gc_pick(mask, sites, sites, !add, gc_draw(rng, forward÷2, true))
            ratio *= (forward/reverse)^2
        else
            a = rng_mod(rng, forward)+1
            b = rng_mod(rng, forward-1)+1
            b >= a && (b+=1)
            a, b = minmax(a, b)
            i = add ? gc_pick(mask, 0, full, false, a-1) : labels[a]
            j = add ? gc_pick(mask, 0, full, false, b-1) : labels[b]
            ratio *= (forward*(forward-1))/(reverse*(reverse-1))
        end
    end
    proposed = xor(mask, (one(mask)<<i) | (one(mask)<<j))
    gc_move_propose!(moves)
    draw = rng_real2(rng)
    if anti && (trace || updates !== nothing) && (hop || !add)
        active = @view labels[1:n]
        a = findfirst(==(i), active)::Int
        if !hop
            a, b = minmax(a, findfirst(==(j), active)::Int)
        end
    end
    if updates !== nothing
        copyto!(updates.trial, labels)
        gc_edit_labels!(updates.trial, n, hop, add, a, b, i, j)
        move = hop ? :hop : add ? :add : :remove
        return gc_try_update!(updates, cache, labels, mask, proposed, logold,
                              move, a, b, ratio, draw, moves)
    end
    psi, proj = gc_amplitude!(cache, proposed)
    iszero(psi) && return gc_reject_zero!(cache, mask, logold)
    lognew = log(abs(psi))+proj
    if log(draw) < 2*(lognew-logold)+log(ratio)
        gc_move_accept!(moves)
        gc_count_nodes!(cache, mask, proposed)
        (!anti || trace) && gc_edit_labels!(labels, n, hop, add, a, b, i, j)
        return proposed, lognew
    end
    return mask, logold
end

# Signed one-based orbital indices encode creation (+) and annihilation (-).
# Apply operators to the ket from right to left, including anomalous products.
function fock_apply(mask, ops)
    next = mask
    parity = false
    for op in Iterators.reverse(ops)
        op==0 && continue # identity padding for one-body rows
        bit = one(next) << (abs(op)-1)
        iszero(next & bit) == (op>0) || return mask, 0.0
        parity = xor(parity, isodd(count_ones(next & (bit-one(next)))))
        next = xor(next, bit)
    end
    return next, parity ? -1.0 : 1.0
end

function gc_green(cache, mask, amplitude, ops, kind=:none, index=-1)
    next, sign=fock_apply(mask, ops)
    next == mask && return complex(sign)
    updates = cache.backflow === nothing ? nothing : cache.backflow.updates
    # The FSZ two-body kernel also receives N-body products that reduce
    # to two moves. A contraction leaving only one hop uses the C1 kernel.
    if updates !== nothing && !cache.anti && updates.check !== nothing &&
       updates.check.options.c2_zero && count_ones(xor(mask, next)) == 4
        return zero(ComplexF64)
    end
    check = kind === :none || cache.backflow === nothing ? nothing : cache.backflow.green_check
    if check !== nothing
        # Contractions of a two-body term can leave a single hop.
        order = count_ones(xor(mask, next))÷2
        bf_green_failure(check, kind, order, index, length(ops)÷2)
    end
    psi, proj = if check !== nothing && check.zero_first
        bf_zero_first!(cache, next)
    elseif updates !== nothing
        bf_trial!(updates, cache, mask, next)
    elseif cache.green !== nothing
        gc_green_candidate!(cache.green, cache, mask, next, amplitude[1])
    else
        gc_amplitude!(cache, next)
    end
    iszero(psi) && return zero(ComplexF64)
    return sign*conj(exp(proj-amplitude[2])*psi/amplitude[1])
end

gc_pair(n, i, s, j, t) = (i+s*n+1, -(j+t*n+1))
gc_anomalous(n, term) = begin
    a, b = gc_pair(n, term.indices...)
    term.create ? (a, -b) : (-a, b)
end

function gc_nbody(cache, mask, amplitude, term, index = -1, kind = :NBodyG)
    n = cache.data.modpara.nsite
    ops = Int[]
    for pair in term.factors
        append!(ops, gc_pair(n, pair...))
    end
    if cache.backflow !== nothing && cache.backflow.nbody !== nothing
        return bf_checked_nbody!(cache, mask, amplitude, ops, index, kind)
    end
    return gc_green(cache, mask, amplitude, ops)
end

function gc_local_energy(cache, mask, amplitude)
    green(ops, k) = gc_green(cache, mask, amplitude, ops, :energy, k)
    nbody(t, k) = gc_nbody(cache, mask, amplitude, t, k, :NBodyInterAll)
    return gc_hamiltonian(cache, mask, green, nbody)
end

# Keep the Hamiltonian term order the same for sorted Fock amplitudes
# and for measurements with explicitly labelled particles.
function gc_hamiltonian(cache, mask, green, nbody)
    d = cache.data
    n = d.modpara.nsite
    profile = bf_c2_profile(cache)
    if profile !== nothing
        ctimer_start!(cache.backflow.timer, 41)
        bf_c2_begin!(profile, 2)
    end
    start = profile === nothing ? UInt64(0) : time_ns()
    energy = _lanczos_hamiltonian0(d, gc_config!(cache, mask))
    start = bf_c2_end_term!(profile, 1, start)
    for (k, t) in enumerate(d.transfer_terms)
        energy -= t.value*green(gc_pair(n, t.site1, t.spin1, t.site2, t.spin2), k-1)
    end
    start = bf_c2_end_term!(profile, 2, start)
    index = 0
    for t in d.pair_hop_terms
        i, j = t.site1+1, t.site2+1
        energy += t.value*bf_two_body_green(green, profile, 2, cache, mask, (i, -j, i+n, -j-n), index)
        index += 1
    end
    start = bf_c2_end_term!(profile, 3, start)
    for t in d.exchange_terms
        i, j = t.site1+1, t.site2+1
        energy +=
            t.value*(
                bf_two_body_green(green, profile, 3, cache, mask, (i, -j, j+n, -i-n), index) +
                bf_two_body_green(green, profile, 3, cache, mask, (i+n, -j-n, j, -i), index)
            )
        index += 1
    end
    start = bf_c2_end_term!(profile, 4, start)
    for t in d.inter_all_terms
        ops = (
            gc_pair(n, t.site0, t.spin0, t.site1, t.spin1)...,
            gc_pair(n, t.site2, t.spin2, t.site3, t.spin3)...,
        )
        energy += t.value*bf_two_body_green(green, profile, 4, cache, mask, ops, index)
        index += 1
    end
    bf_c2_end_term!(profile, 5, start)
    for (k, t) in enumerate(d.nbody_inter_all)
        energy += t.value*nbody(t, k-1)
    end
    for t in d.anomalous_terms
        energy += t.value*green(gc_anomalous(n, t), -1)
    end
    profile === nothing || ctimer_stop!(cache.backflow.timer, 41)
    return energy
end

# Every worker reads the same measured configuration. Candidate matrices,
# electron configurations and amplitude dictionaries are private to a slot.
function gc_green_workers(cache::GrandCanonicalCache{K}, state) where {K}
    nt = gc_capacity(cache.stats.team)
    nt == 1 && return nothing
    d = cache.data
    all(isempty, (state.phys_quantities.cis_ajs_idx, d.green_two_terms, d.nbody_g,
                  d.anomalous_g)) && return nothing
    workers = [cache]
    for slot in 2:nt
        push!(workers, GrandCanonicalCache(K, d, state; green_anchor=cache.green))
    end
    return workers
end

function gc_observable_slice!(cache, mask, amplitude, w, phys, anomalous, team, slot)
    d = cache.data
    n = d.modpara.nsite
    nt = gc_capacity(team)
    one_body = split_range(length(phys.cis_ajs_idx), slot-1, nt)
    two_body = split_range(length(d.green_two_terms), slot-1, nt)
    pairs = split_range(length(d.anomalous_g), slot-1, nt)
    for k in one_body
        pair = phys.cis_ajs_idx[k]
        g = gc_green(cache, mask, amplitude, gc_pair(n, pair...), :observable, k-1)
        phys.local_cis_ajs[k] = g
        phys.phys_cis_ajs[k] += w*g
    end
    profile = bf_c2_profile(cache)
    profile === nothing || bf_c2_begin!(profile, 1)
    green(ops, index) = gc_green(cache, mask, amplitude, ops, :observable, index)
    for k in two_body
        t = d.green_two_terms[k]
        ops = (
            gc_pair(n, t.site1, t.spin1==:down, t.site2, t.spin2==:down)...,
            gc_pair(n, t.site3, t.spin3==:down, t.site4, t.spin4==:down)...,
        )
        phys.phys_cis_ajs_ckt_alt_dc[k] += w*bf_two_body_green(green, profile, 1, cache, mask, ops, k-1)
    end
    for k in split_range(length(d.nbody_g), slot-1, nt)
        phys.phys_nbody[k] += w*gc_nbody(cache, mask, amplitude, d.nbody_g[k], k-1)
    end
    for k in pairs
        anomalous[k] += w*gc_green(cache, mask, amplitude, gc_anomalous(n, d.anomalous_g[k]))
    end
    # GCComponentRecordOmpWork in C excludes NBodyG and factored products.
    if team !== nothing && team.audit
        team.counts[1, slot] += length(one_body) + length(two_body) + length(pairs)
    end
end

function gc_measure!(cache, mask, w, state, number, anomalous, index=0, workers=nothing)
    d = cache.data
    n = d.modpara.nsite
    amplitude = gc_measure_amplitude!(cache, mask, index)
    energy = gc_local_energy(cache, mask, amplitude)
    gc_accumulate_energy!(state, mask, n, w, number, energy, !d.modpara.grand_canonical)
    phys = state.phys_quantities
    team = cache.stats.team
    if workers === nothing
        gc_observable_slice!(cache, mask, amplitude, w, phys, anomalous, team, 1)
    else
        gc_share_anchor!(workers, mask)
        Threads.@threads :static for slot in eachindex(workers)
            gc_observable_slice!(workers[slot], mask, amplitude, w, phys, anomalous, team, slot)
        end
    end
    # Factored observables can depend on one-body entries from any slot.
    accumulate_factored_green!(phys, w)
    accumulate_twist!(phys.phys_twist, d.twist, mask, w)
    return energy
end

function output_gc_number(number, bin, dir)
    open(_output_path("zvo_gc.dat", dir), bin == 0 ? "w" : "a") do io
        @printf(io, "% .18e % .18e % .18e\n", number[1], number[2], number[2]-number[1]^2)
    end
end

function output_anomalous_g(data, anomalous, bin, dir)
    isempty(anomalous) && return
    p = data.modpara
    head = isempty(p.c_data_file_head) ? "zvo" : p.c_data_file_head
    file = @sprintf("%s_anomalousg_%03d.dat", head, physcal_output_file_index(data, bin))
    open(_output_path(file, dir), "w") do io
        for (t, g) in zip(data.anomalous_g, anomalous)
            print(io, Int(t.create), " ", join(t.indices, " "))
            @printf(io, " % .18e % .18e\n", real(g), imag(g))
        end
    end
end

function grand_canonical_phys!(data, state, rng, ctx, dir, callback, summary_dir=dir)
    n = data.modpara.nsite
    K = n<=32 ? UInt64 : n<=64 ? UInt128 : BigInt
    return gc_measure_bins!(
        GrandCanonicalCache(K, data, state; stats=gc_job_stats(data.modpara, ctx)),
        state,
        rng,
        ctx,
        dir,
        callback,
        summary_dir,
    )
end

# One chain per comm1. Stored SR splits the ordered sample sequence, while
# histogram measurements keep each distinct mask and its weight together.
function local_visits(visits::Dict{K,Float64}, ctx) where {K}
    ctx.size1 == 1 && return visits
    return local_visits(collect(visits), ctx)
end

function local_visits(visits::Vector{T}, ctx) where {T}
    ctx.size1 == 1 && return visits
    pairs = MPI.bcast(visits, 0, ctx.comm1)::Vector{T}
    lo, hi = split_loop(length(pairs), ctx.rank1, ctx.size1)
    return @view pairs[lo+1:hi]
end

gc_stage(f, ctx) = collective_stage(f, ctx, "Grand canonical calculation")

function gc_sample_chain!(visits, cache::GrandCanonicalCache{K}, rng, ctx, labels, stored) where {K}
    return gc_stage(ctx) do
        dump = gc_state_dump(ctx, cache, labels, stored)
        ctx.rank1 == 0 || return zero(K), dump
        if ctx.size1 > 1 && length(gc_weights(cache)) > 1
            resize!(cache.stats.partials, ctx.size1)
        end
        updates = gc_sampler(cache)
        if stored !== nothing
            psi, proj = gc_current!(updates, cache, labels, stored)
        end
        if stored === nothing || iszero(psi)
            restart = stored === nothing ? nothing : count_ones(stored)
            mask, logold = gc_start(cache, rng, labels, restart, updates)
            # vmcmake_gc.c clears BurnFlag after replacing a zero SR state.
            warmup = cache.data.modpara.nvmc_warmup
        else
            mask, logold = stored, log(abs(psi))+proj
            warmup = 1
        end
        moves = get(ENV, "MVMC_GC_B0_STATS", "") == "1" ? GCMoveStats() : nothing
        mask, _ = gc_sample_bin!(visits, cache, mask, logold, labels, rng, warmup, dump, updates, moves)
        moves === nothing || gc_write_moves!(moves, cache, ctx)
        empty!(cache.stats.partials)
        return mask, dump
    end
end

function gc_measure_bins!(
    cache::GrandCanonicalCache{K},
    state,
    rng,
    ctx,
    dir,
    callback,
    summary_dir = dir,
) where {K}
    d = cache.data
    p = d.modpara
    labels = zeros(Int, 2p.nsite)
    mask = nothing
    workers = gc_green_workers(cache, state)
    visits = cache.stats.ordered ? Pair{K,Float64}[] : Dict{K,Float64}()
    for bin = 0:(p.n_data_qty_smp-1)
        reset_phys_quantities!(state)
        clear_phys_quantity!(state; clear_sr = false)
        mask, dump = gc_sample_chain!(visits, cache, rng, ctx, labels, mask)
        assigned = local_visits(visits, ctx)
        number = zeros(2)
        anomalous = zeros(ComplexF64, length(d.anomalous_g))
        gc_stage(ctx) do
            dump === nothing || finish_gc_dump!(dump, ctx)
            for (i, (config, weight)) in enumerate(assigned)
                gc_measure!(cache, config, weight, state, number, anomalous, i, workers)
            end
        end
        weight_average_we!(ctx, state)
        weight_average_green_func!(ctx, state)
        reduce_sum_to_root!(ctx, number)
        reduce_sum_to_root!(ctx, anomalous)
        gc_stage(ctx) do
            is_output_rank(ctx) || return
            number ./= real(state.energy.wc)
            anomalous ./= real(state.energy.wc)
            output_data_phys!(d, state, bin; output_dir = dir)
            output_gc_number(number, bin, summary_dir)
            output_anomalous_g(d, anomalous, bin, dir)
        end
        callback === nothing || callback(bin, d, state.energy.etot, 0)
    end
    gc_report_components!(stdout, ctx, cache.stats, workers)
    return 0
end

function gc_accumulate_energy!(state, mask, n, w, number, energy, canonical = false)
    particles = count_ones(mask)
    # Fixed-number FSZ reports N_up - N_down. GC reports its half.
    sz = (particles - 2count_ones(mask >> n)) * (canonical ? 1.0 : 0.5)
    en = state.energy
    en.wc += w
    en.etot += w*energy
    en.etot2 += w * conj(energy) * energy
    en.sztot += w*sz
    en.sztot2 += w*sz*sz
    number[1] += w*particles
    number[2] += w*particles^2
end

# The sampler tracks log(abs(psi)) + log(projection). Use the same full
# amplitude as the measurement, including when the cache had to evict it.
function gc_reweight(amplitude, log_sampled)
    psi, projection = amplitude
    isfinite(psi) && !iszero(psi) || error("Invalid grand canonical measurement amplitude")
    weight = exp(2 * (log(abs(psi)) + projection) - 2 * log_sampled)
    isfinite(weight) || error("Nonfinite grand canonical sample weight")
    return weight
end

# The trace records mutable particle order, including unused entries.
# Convert from canonical order only when using memoized amplitudes.
function gc_state_dump(ctx, cache, labels, mask)
    base = get(ENV, "MVMC_GC_STATE_DUMP", "")
    mode = isempty(base) ? 0 : get(ENV, "MVMC_GC_STATE_AMPLITUDE", "") == "1" ? 2 : 1
    # The leader tracks labels for the whole chain if any split rank requests
    # a trace. All ranks must agree to enter the broadcast at the end of the bin.
    shared = ctx.size1 > 1 ? MPI.Allreduce(mode, max, ctx.comm1) : mode
    shared == 0 && return nothing
    rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    dump = (; path="$base.rank$rank", io=IOBuffer(), amplitude=shared == 2, mode)
    if mask !== nothing && ctx.rank1 == 0
        gc_dump_record!(dump, cache, labels, mask, "RESTORE", -1)
    end
    return dump
end

function gc_dump_record!(dump, cache, labels, mask, tag, sample, updates=nothing)
    io = dump.io
    n = count_ones(mask)
    cfg = gc_config!(cache, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    positions = fill(-1, length(labels))
    for k = 1:n
        positions[labels[k]+1] = k-1
    end
    print(io, tag, ' ', sample, ' ', n)
    for entries in (labels, positions, cfg.ele_num, cfg.ele_proj_cnt)
        entries === labels || print(io, " |")
        for x in entries
            print(io, ' ', x)
        end
    end
    if sample >= 0 && dump.amplitude
        if updates === nothing
            odd = false
            for j = 2:n, i = 1:(j-1)
                odd ⊻= labels[i] > labels[j]
            end
            ip = first(gc_amplitude!(cache, mask))
            logip = log(odd ? -ip : ip)
        else
            logip = log(updates.ip)
        end
        @printf(io, " | LOGIP %a %a", real(logip), imag(logip))
    end
    println(io)
end

function finish_gc_dump!(dump, ctx)
    # Only the leader samples. Replicate its records for the other split ranks.
    bytes = take!(dump.io)
    ctx.size1 > 1 && (bytes = MPI.bcast(bytes, 0, ctx.comm1))
    dump.mode == 0 && return
    # C uses D_FileNameMax (256) + 64 bytes, including the terminator.
    ncodeunits(dump.path) < 320 || throw(ArgumentError("MVMC_GC_STATE_DUMP path is too long"))
    content = dump.amplitude && dump.mode == 1 ?
              replace(String(bytes), r" \| LOGIP [^\n]+" => "") : bytes
    open(io -> write(io, content), dump.path, "a")
    return nothing
end

function gc_sample_bin!(visits, cache, mask, logold, labels, rng, warmup, dump, updates, moves)
    p=cache.data.modpara
    empty!(visits)
    for sweep = 1:(warmup+p.nvmc_sample)
        moves === nothing || (moves.phase = sweep <= warmup ? 1 : 2)
        for _ = 1:(p.nvmc_interval*p.nsite)
            mask, logold = gc_step!(cache, mask, logold, labels, rng, updates, Val(dump !== nothing), moves)
        end
        sweep <= warmup && continue
        dump === nothing || gc_dump_record!(dump, cache, labels, mask, "SAMPLE", sweep-warmup-1, updates)
        w = 1.0
        if p.reweight == 1
            ip = gc_label_value!(cache, labels, count_ones(mask))
            w = gc_reweight((ip, log_proj_val(updates.counts, cache.data)), logold)
        end
        if visits isa AbstractVector
            push!(visits, mask => w)
        else
            visits[mask] = get(visits, mask, 0.0) + w
        end
    end
    dump === nothing || gc_dump_record!(dump, cache, labels, mask, "STORE", -1)
    return mask, logold
end
