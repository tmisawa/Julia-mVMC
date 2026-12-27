# Compare the actual Green kernel (in a private sampler) with moving
# particle labels explicitly and rebuilding the entire occupied matrix.
Base.@kwdef mutable struct BFGreenStats
    compared::Int = 0
    nonzero::Int = 0
    skipped::Int = 0
    failed::Int = 0
    invalid::Int = 0
    checked::Int = 0
    changed::Int = 0
    largest::Float64 = 0.0
    error::Float64 = 0.0
    at::NTuple{3,Int} = (-1, -1, -1)
    fast::ComplexF64 = 0
    brute::ComplexF64 = 0
end

# Candidate evaluations are free to use scratch rows. The accepted
# occupations, inverse, Pfaffians and amplitude must survive every probe.
function bf_green_reference!(cache, base)
    mask = base.mask
    amplitude = gc_amplitude!(cache, mask)
    u = cache.backflow.updates
    if u !== nothing
        bf_anchor!(u, cache, mask, cache.data.modpara.nsite)
    end
    anchor = u === nothing ? nothing :
        (reference = copy(u.reference), labels = copy(u.labels), pf = copy(u.pf),
         inverse = copy(u.inverse), regular = u.regular, accepted = u.accepted,
         pair = u.pair === nothing ? nothing : copy(u.pair.reference))
    cfg = gc_config!(cache, mask)
    counts = similar(cfg.ele_proj_cnt)
    make_proj_cnt!(counts, cfg.ele_num, cache.data)
    return (; amplitude, anchor, counts)
end

function bf_green_unchanged(cache, mask, ref)
    gc_amplitude!(cache, mask) == ref.amplitude || return false
    u = cache.backflow.updates
    u === nothing && return true
    a = ref.anchor
    return u.anchor == mask && u.regular == a.regular && u.accepted == a.accepted &&
           u.reference == a.reference && u.labels == a.labels &&
           isequal(u.pf, a.pf) && isequal(u.inverse, a.inverse) &&
           (u.pair === nothing || isequal(u.pair.reference, a.pair))
end

function bf_green_compare!(stats, audit, labels, base, ref, ops, at)
    if base.info != 0 || !isfinite(base.ip) || iszero(base.ip)
        stats.failed += 1
        return
    end
    probe = audit.probe
    fast = gc_green(probe, base.mask, ref.amplitude, ops, :diagnostic, at[1])
    stats.checked += 1
    stats.changed += !bf_green_unchanged(probe, base.mask, ref)
    mask = base.mask
    trial = copy(labels)
    for k in length(ops)-1:-2:1
        src, dst = -ops[k+1]-1, ops[k]-1
        j = findfirst(==(src), trial)
        if j === nothing || fock_occupied(mask, dst)
            stats.skipped += 1
            return
        end
        trial[j] = dst
        mask = xor(mask, (one(mask) << src) | (one(mask) << dst))
    end
    direct = audit.dressed
    moved = bf_dump_base!(direct, mask, trial, false)
    if moved.info != 0
        stats.failed += 1
        return
    end
    cfg = direct.config
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, direct.data)
    ratio = proj_ratio(cfg.ele_proj_cnt, ref.counts, direct.data)
    brute = conj(ratio*moved.ip/base.ip)
    error = abs(fast-brute)
    if !isfinite(error) || !isfinite(abs(brute))
        stats.invalid += 1
        return
    end
    stats.compared += 1
    stats.nonzero += abs(brute) > 1e-12
    stats.largest = max(stats.largest, abs(brute))
    if error > stats.error
        stats.error, stats.at = error, at
        stats.fast, stats.brute = fast, brute
    end
end

function bf_green_report(io, sample, data, stats, order)
    println(io, "sample ", sample)
    println(io, "all_complex_flag ", Int(get_all_complex_flag(data)))
    order == 2 && println(io, "n_twobodyg ", length(data.green_two_terms))
    println(io, "compared_count ", stats.compared)
    println(io, "nonzero_bruteforce_count ", stats.nonzero)
    println(io, "skipped_count ", stats.skipped)
    println(io, "info_fail_count ", stats.failed)
    println(io, "nan_count ", stats.invalid)
    println(io, "state_check_count ", stats.checked)
    println(io, "state_change_count ", stats.changed)
    bf_dump_line(io, "max_abs_bruteforce", stats.largest)
    bf_dump_line(io, "max_abs_green$(order)_diff", stats.error)
    if order == 1
        println(io, "max_ri ", stats.at[1])
        println(io, "max_rj ", stats.at[2])
        println(io, "max_spin ", stats.at[3])
    else
        println(io, "max_idx ", stats.at[1])
    end
    bf_dump_line(io, "fast_at_max", stats.fast)
    bf_dump_line(io, "bruteforce_at_max", stats.brute)
    println(io)
end

function bf_green_dumps!(audit, sample, labels, base)
    data = audit.probe.data
    L = data.modpara.nsite
    ref = bf_green_reference!(audit.probe, base)
    if !isempty(audit.green1)
        stats = BFGreenStats()
        for s in 0:1, j in 0:(L-1), i in 0:(L-1)
            if i == j || fock_occupied(base.mask, i+s*L) || !fock_occupied(base.mask, j+s*L)
                stats.skipped += 1
                continue
            end
            ops = gc_pair(L, i, s, j, s)
            bf_green_compare!(stats, audit, labels, base, ref, ops, (i, j, s))
        end
        bf_write_dump(audit.green1, sample) do io
            bf_green_report(io, sample, data, stats, 1)
        end
    end
    if !isempty(audit.green2)
        stats = BFGreenStats()
        for (index, t) in enumerate(data.green_two_terms)
            i, j, k, l = t.site1, t.site2, t.site3, t.site4
            s, r = t.spin1 == :down, t.spin3 == :down
            # The two-body check only exercises the general two-hop case.
            # A forbidden occupation is still probed for state preservation.
            if i == j || k == l || (s == r && (i == k || i == l || j == k || j == l))
                stats.skipped += 1
                continue
            end
            ops = (gc_pair(L, i, s, j, s)..., gc_pair(L, k, r, l, r)...)
            bf_green_compare!(stats, audit, labels, base, ref, ops, (index-1, -1, -1))
        end
        bf_write_dump(audit.green2, sample) do io
            bf_green_report(io, sample, data, stats, 2)
        end
    end
end
