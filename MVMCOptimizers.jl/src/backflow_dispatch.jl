# Run the N-body dispatch diagnostics on the first measurement of each
# bin or SR step. The production Green kernel and the direct label-based
# calculation have separate scratch and never sample from the caller's RNG.
struct BFDispatchDump{C,D}
    path::String
    cache::C
    other::D
end

function bf_measurement_dumps(cache::GrandCanonicalCache, ctx)
    cache.backflow !== nothing && is_output_rank(ctx) || return nothing
    other = cache.anti ? bf_antiparallel_dumps(cache, ctx) : bf_fsz_measurement_dump(cache)
    name = cache.anti ? "MVMC_BF_NBODY_DISPATCH_DUMP" : "MVMC_BF_FSZ_NBODY_DISPATCH_DUMP"
    path = get(ENV, name, "")
    return isempty(path) ? other : BFDispatchDump(path, cache, other)
end

function bf_dump_visit!(dump::BFDispatchDump, mask, idx, spin, sample)
    dump.other === nothing || bf_dump_visit!(dump.other, mask, idx, spin, sample)
    sample == 0 || return
    labels = idx .+ spin .* dump.cache.data.modpara.nsite
    ok = open(dump.path, "w") do io
        bf_dispatch_dump!(io, dump.cache, mask, labels)
    end
    ok || error("BackFlow N-body dispatch check failed. See $(dump.path)")
    return nothing
end

Base.@kwdef mutable struct BFDispatchStats
    scalar::Int = 0
    blocked::Int = 0
    singles::Vector{Int} = zeros(Int, 2)
    doubles::Vector{Int} = zeros(Int, 3)
    triples::Int = 0
    quadruples::Int = 0
    contraction::Int = 0
    alias::Int = 0
    failures::Int = 0
    setup::Int = 0
    mixed::Int = 0
    checks::Int = 0
    changed::Int = 0
    stale::Int = 0
    direct::Float64 = 0
    rebuild::Float64 = 0
    imag::Float64 = 0
    magnitude::Float64 = 0
end

function bf_dispatch_workspace(cache::GrandCanonicalCache{K}, mask, labels) where {K}
    d = cache.data
    path = !cache.anti ? :fsz : cache.backflow.updates === nothing ? :canonical : :legacy
    probe = bf_dump_cache(K, d; bf_path=path)
    reference = bf_green_reference!(probe, (; mask))
    direct = BFUpdateCheck(d, BFCheckOptions())
    trial = similar(labels)
    base = BFUpdateCheck(d, BFCheckOptions())
    cfg = gc_config!(base, mask)
    copyto!(cfg.ele_idx, 1, labels, 1, length(labels))
    bf_slater!(base, cfg, length(labels), d.modpara.nsite)
    bf_check_factor!(base)
    ip = sum(q -> gc_weights(base)[q]*base.pf[q], eachindex(base.pf))
    isfinite(ip) && !iszero(ip) || error("Invalid BackFlow N-body dispatch base")
    # Use the same full rebuild and stale-base comparison for the entire
    # diagnostic, including the deliberately invalid calls.
    opts = probe.backflow.nbody
    state = if opts !== nothing && opts.check !== nothing
        fields = (base.slater, base.pf, base.inverse)
        (; fields, saved=map(copy, fields))
    end
    return (; probe, direct, reference, state, base, ip, mask, labels, trial,
             sites=d.modpara.nsite, stats=BFDispatchStats())
end

function bf_dispatch_ip!(work, mask, labels)
    L = work.data.modpara.nsite
    cfg = gc_config!(work, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, work.data)
    bf_slater!(work, cfg, length(labels), L)
    status, detail = bf_component_pf!(work.pf, work.slater, labels, 2L, work.matrix, work.pivots)
    iszero(status) || error("BackFlow dispatch Pfaffian failed at component $detail")
    return sum(q -> gc_weights(work)[q]*work.pf[q], eachindex(work.pf))
end

# Each nonzero pair moves a single electron label. This keeps the sign of
# a permutation, including permutations introduced by contractions, inside
# the Pfaffian. It is independent of fock_apply and the proposal updates.
function bf_dispatch_direct!(w, target, source, labels)
    trial = copyto!(w.trial, labels)
    mask = w.mask
    for k in reverse(eachindex(source))
        i = findfirst(==(source[k]), trial)
        i === nothing && return 0, zero(ComplexF64)
        mask = xor(mask, one(mask) << source[k])
        fock_occupied(mask, target[k]) && return 0, zero(ComplexF64)
        trial[i] = target[k]
        mask |= one(mask) << target[k]
    end
    order = count(x -> !fock_occupied(w.mask, x), trial)
    ip = bf_dispatch_ip!(w.direct, mask, trial)
    ratio = proj_ratio(w.direct.config.ele_proj_cnt, w.reference.counts, w.direct.data)
    base = sum(q -> gc_weights(w.base)[q]*w.base.pf[q], eachindex(w.base.pf))
    return order, conj(ratio*ip/base)
end

function bf_dispatch_value!(w, target, source, labels, ip)
    isempty(source) && return :order, 0, 0im, 0im
    isfinite(ip) || return :nonfinite, 0, 0im, 0im
    iszero(ip) && return :zero, 0, 0im, 0im
    Base.mightalias(w.trial, labels) && return :alias, 0, 0im, 0im
    labels == w.labels || return :labels, 0, 0im, 0im
    L = w.sites
    if w.probe.anti && count(>=(L), target) != count(>=(L), source)
        return :spin, 0, 0im, 0im
    end
    order, expected = bf_dispatch_direct!(w, target, source, labels)
    ops = ntuple(i -> isodd(i) ? target[(i+1)÷2]+1 : -source[i÷2]-1, 2length(source))
    amplitude = w.reference.amplitude
    value = w.probe.backflow.nbody === nothing ? gc_green(w.probe, w.mask, amplitude, ops) :
        bf_checked_nbody!(w.probe, w.mask, amplitude, ops, -1, :NBodyG)
    return :ok, order, value, expected
end

function bf_dispatch_probe!(w, target, source; labels=w.labels, ip=w.ip)
    state = w.state
    if state !== nothing && !isequal(state.fields, state.saved)
        return :stale, 0, 0im, 0im
    end
    result = bf_dispatch_value!(w, target, source, labels, ip)
    if state !== nothing
        w.stats.checks += 1
        if !isequal(state.fields, state.saved) ||
           !bf_green_unchanged(w.probe, w.mask, w.reference)
            w.stats.changed += 1
        end
    end
    return result
end

function bf_dispatch_compare!(w, target, source, order; mixed=false)
    status, reduced, value, expected = bf_dispatch_probe!(w, target, source)
    stats = w.stats
    diff = abs(value-expected)
    if status !== :ok || reduced != order || !(diff <= 1e-11)
        mixed ? (stats.mixed += 1) : (stats.failures += 1)
    end
    if order <= (w.probe.anti ? 1 : 2)
        stats.direct = max(stats.direct, diff)
    else
        stats.rebuild = max(stats.rebuild, diff)
    end
    if !w.probe.anti || order == 4
        stats.imag = max(stats.imag, abs(imag(value)))
        stats.magnitude = max(stats.magnitude, abs(value))
    end
    return value
end

function bf_dispatch_contract!(w, target, source)
    t, s = (target[1],), (source[1],)
    stats = w.stats
    # A borrowed candidate buffer must never alias the caller's labels.
    copyto!(w.trial, w.labels)
    status = first(bf_dispatch_probe!(w, t, s; labels=w.trial))
    if status === :alias && w.trial == w.labels
        stats.alias += 1
    else
        stats.failures += 1
    end
    if w.probe.anti
        bad = copy(w.labels)
        bad[findfirst(==(source[1]), bad)] = -1
        for (actual, expected) in ((bf_dispatch_probe!(w, (), ()), :order),
                                   (bf_dispatch_probe!(w, t, s; ip=0im), :zero),
                                   (bf_dispatch_probe!(w, t, s; ip=NaN), :nonfinite),
                                   (bf_dispatch_probe!(w, (target[3],), s), :spin),
                                   (bf_dispatch_probe!(w, t, s; labels=bad), :labels))
            stats.failures += first(actual) !== expected
        end
    end
    if w.state !== nothing
        for field in w.state.fields
            saved = first(field)
            try
                field[1] += 1+0.5im
                if first(bf_dispatch_probe!(w, t, s)) === :stale
                    stats.stale += 1
                else
                    stats.failures += 1
                end
            finally
                field[1] = saved
            end
        end
    end
    return nothing
end

function bf_dispatch_common!(w, target, source)
    t, s = target[1], source[1]
    stats = w.stats
    stats.scalar += bf_dispatch_compare!(w, (s,), (s,), 0) == 1
    stats.blocked += bf_dispatch_compare!(w, (t,), (t,), 0) == 0
    # The density factor and shared source reduce a string of three
    # operators to a single hop. Retain the sign of the intermediate move.
    bf_dispatch_compare!(w, (source[3], t, source[2]), (s, source[3], source[2]), 1)
    stats.contraction += 1
end

function bf_dispatch_anti!(w, t, s)
    stats = w.stats
    bf_dispatch_common!(w, t, s)
    bf_dispatch_compare!(w, (t[1],), (s[1],), 1)
    stats.singles[1] += 1
    bf_dispatch_compare!(w, (t[1],t[2]), (s[1],s[2]), 2)
    bf_dispatch_compare!(w, (t[1],t[3],t[2]), (t[3],s[1],s[2]), 2)
    stats.doubles[1] += 2
    bf_dispatch_compare!(w, (t[1],t[2],t[3]), (s[1],s[2],s[3]), 3)
    stats.triples += 1
    for i in 1:2, j in 3:4
        bf_dispatch_compare!(w, (t[i],t[3-i],t[j],t[7-j]), s, 4)
        stats.quadruples += 1
    end
    bf_dispatch_compare!(w, (t[1],), (s[1],), 1; mixed=true)
    stats.singles[1] += 1
    bf_dispatch_contract!(w, t, s)
end

function bf_dispatch_general!(w, t, s)
    stats = w.stats
    bf_dispatch_common!(w, t, s)
    flip(a,b) = (a < w.sites) != (b < w.sites)
    for a in s, b in t
        bf_dispatch_compare!(w, (b,), (a,), 1)
        stats.singles[1+flip(a,b)] += 1
    end
    for i in eachindex(s), j in i+1:length(s), a in t, b in t
        a == b && continue
        bf_dispatch_compare!(w, (a,b), (s[i],s[j]), 2)
        stats.doubles[1+flip(a,s[i])+flip(b,s[j])] += 1
    end
    bf_dispatch_contract!(w, t, s)
    for a in t, b in t, c in t
        (a == b || a == c || b == c) && continue
        bf_dispatch_compare!(w, (a,b,c), (s[1],s[2],s[3]), 3)
        stats.triples += 1
    end
    for i in 1:4, j in 1:4, k in 1:4
        (i == j || i == k || j == k) && continue
        l = 10-i-j-k
        bf_dispatch_compare!(w, (t[i],t[j],t[k],t[l]), (s[1],s[2],s[3],s[4]), 4)
        stats.quadruples += 1
    end
end

function bf_dispatch_dump!(io, cache, mask, labels)
    w = bf_dispatch_workspace(cache, mask, copy(labels))
    stats, L = w.stats, w.sites
    source = sort(labels)
    target = [i for i in 0:2L-1 if !fock_occupied(mask, i)]
    np = length(w.reference.counts)
    if cache.anti
        if min(length(source), length(target)) == 4
            # Both spin sectors have Ne occupied and L-Ne empty sites.
            firsttwo(x) = (x[1], x[2], x[length(x)÷2+1], x[length(x)÷2+2])
            bf_dispatch_anti!(w, firsttwo(target), firsttwo(source))
        else
            stats.setup += 1
        end
    elseif min(length(source), length(target)) >= 4
        bf_dispatch_general!(w, target, source)
    else
        stats.setup += 1
    end
    caller_changed = w.labels != labels
    global_changed = !bf_green_unchanged(w.probe, mask, w.reference) ||
        (w.state !== nothing && !isequal(w.state.fields, w.state.saved))
    println(io, "implemented 1")
    println(io, "scalar ", stats.scalar)
    if cache.anti
        println(io, "zero ", stats.blocked)
        println(io, "dispatch1 ", sum(stats.singles)+stats.contraction)
        println(io, "rebuild2 ", sum(stats.doubles))
        println(io, "full_rebuild ", stats.triples+stats.quadruples)
    else
        println(io, "physical_zero ", stats.blocked)
        println(io, "contraction1 ", stats.contraction)
        println(io, "direct1_spin_conserving ", stats.singles[1])
        println(io, "direct1_spin_changing ", stats.singles[2])
        println(io, "direct2_spin_conserving ", stats.doubles[1])
        println(io, "direct2_mixed ", stats.doubles[2])
        println(io, "direct2_spin_changing ", stats.doubles[3])
        println(io, "rebuild3 ", stats.triples)
        println(io, "rebuild4 ", stats.quadruples)
    end
    println(io, "alias_rejections ", stats.alias)
    println(io, "contract_failures ", stats.failures)
    println(io, "setup_failures ", stats.setup)
    if cache.anti
        println(io, "mixed_order_failures ", stats.mixed)
        println(io, "normal_projection_count ", np)
    end
    println(io, "caller_state_changed ", Int(caller_changed))
    println(io, "global_state_changed ", Int(global_changed))
    println(io, "state_checks ", stats.checks)
    println(io, "state_check_failures ", stats.changed)
    println(io, "stale_base_rejections ", stats.stale)
    bf_dump_line(io, "max_direct_diff", stats.direct)
    if cache.anti
        bf_dump_line(io, "max_full_rebuild_diff", stats.rebuild)
        bf_dump_line(io, "max_n4_imag", stats.imag)
        bf_dump_line(io, "max_n4_abs", stats.magnitude)
    else
        bf_dump_line(io, "max_rebuild_diff", stats.rebuild)
        bf_dump_line(io, "max_imag", stats.imag)
    end
    stats.setup == stats.failures == stats.mixed == stats.changed == 0 &&
        !caller_changed && !global_changed && stats.alias == 1 &&
        stats.scalar == stats.blocked == stats.contraction == 1 &&
        stats.triples > 0 && stats.quadruples > 0 &&
        (w.state === nothing || stats.stale == 3) &&
        max(stats.direct, stats.rebuild) <= 1e-11 || return false
    if cache.anti
        return np > 0 && stats.magnitude > 1e-12
    end
    return all(>(0), stats.singles) && all(>(0), stats.doubles) && stats.imag > 1e-12
end
