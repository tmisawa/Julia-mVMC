# Optional BackFlow work counters for the mVMC 1.5.0 timing report.
# The Julia cache can skip matrix builds, so count actual work separately
# from sampler proposals (which also include cache hits).
mutable struct BFMoveStats
    changed::Vector{Int64}
    affected::Vector{Int64}
    ratios::Vector{Int64}
    changed_sum::Int64
    affected_sum::Int64
    changed_max::Int
    affected_max::Int
end

BFMoveStats() = BFMoveStats(zeros(Int64, 22), zeros(Int64, 22), zeros(Int64, 8), 0, 0, 0, 0)

include("backflow_inverse_profile.jl")
include("backflow_two_body_profile.jl")

mutable struct BackflowProfile
    enabled::Bool
    inverse::Union{Nothing,BFInverseProfile}
    c2::Union{Nothing,BFC2Profile}
    counters::Vector{Int64}
    sample::BFMoveStats
    green::BFMoveStats
    sampling::Bool
    paths::Vector{Int64}
    materialized::Vector{Int64}
    kfull::Int
end

BackflowProfile(enabled=true, inverse=nothing, c2=nothing) =
    BackflowProfile(enabled, inverse, c2, zeros(Int64, 989), BFMoveStats(), BFMoveStats(),
                    false, zeros(Int64, 9), zeros(Int64, 7), 32)

@inline bf_profile_enabled(profile) = profile !== nothing && profile.enabled

function profile_bf_timer(timer, data, ctx)
    timed = timer.enabled === Val(true)
    c2 = timed && bf_debug_switch("MVMC_BF_FSZ_C2_DETAIL_PROFILE")
    switches = Int[timed && !isempty(data.bf_params) && bf_debug_switch("MVMC_BF_PROFILE"),
                   bf_debug_switch("MVMC_BF_FSZ_INV_GEMM_CHECK"),
                   timed && bf_debug_switch("MVMC_BF_FSZ_INV_DETAIL_PROFILE"),
                   c2, c2 && bf_debug_switch("MVMC_BF_FSZ_C2_REUSE_CENSUS")]
    bcast!(ctx, switches)
    all(iszero, switches) && return timer
    enabled, gemm, detail, two_body, reuse = Bool.(switches)
    inv = enabled || gemm || detail ? BFInverseProfile(; gemm, detail, counters=enabled) : nothing
    profile = BackflowProfile(enabled, inv, two_body ? BFC2Profile(reuse) : nothing)
    return CTimer(timer.enabled, timer.elapsed_ns, timer.start_ns, profile)
end

function reduce_bf_profile!(p, ctx)
    p === nothing && return
    bf_reduce_inverse!(p.inverse, ctx)
    p.enabled || return
    allreduce_sum!(ctx, p.counters)
    allreduce_sum!(ctx, p.paths)
    allreduce_sum!(ctx, p.materialized)
    for s in (p.sample, p.green)
        allreduce_sum!(ctx, s.changed)
        allreduce_sum!(ctx, s.affected)
        allreduce_sum!(ctx, s.ratios)
        s.changed_sum = allreduce_sum_scalar(ctx, s.changed_sum)
        s.affected_sum = allreduce_sum_scalar(ctx, s.affected_sum)
        s.changed_max = allreduce_max_scalar(ctx, s.changed_max)
        s.affected_max = allreduce_max_scalar(ctx, s.affected_max)
    end
    return nothing
end

bf_hist_bin(n) = n <= 16 ? n+1 : n <= 32 ? 18 : n <= 64 ? 19 : n <= 128 ? 20 : n <= 256 ? 21 : 22

function bf_ratio_bin(n, total)
    n == 0 && return 1
    16n <= total && return 2
    8n <= total && return 3
    4n <= total && return 4
    2n <= total && return 5
    4n <= 3total && return 6
    return n < total ? 7 : 8
end

function bf_record_sizes!(s, changed, affected, total)
    s.changed[bf_hist_bin(changed)] += 1
    s.affected[bf_hist_bin(affected)] += 1
    s.ratios[bf_ratio_bin(affected, total)] += 1
    s.changed_sum += changed
    s.affected_sum += affected
    s.changed_max = max(s.changed_max, changed)
    s.affected_max = max(s.affected_max, affected)
end

@inline bf_occupied(mask::Integer, i) = fock_occupied(mask, i-1)
@inline bf_occupied(num::AbstractVector, i) = !iszero(num[i])

# Nonlocal theta state for one directed BFRange bond. A center lacking
# the selected spin has no nonlocal component. The self term is constant.
function bf_profile_theta(config, i, k, s, L)
    bf_occupied(config, i+s*L) && !bf_occupied(config, k+s*L) || return 0
    a = bf_occupied(config, i+(1-s)*L)
    b = bf_occupied(config, k+(1-s)*L)
    return a == b ? 3 : a ? 1 : 2
end

function bf_endpoint_changed(basis, old, new, i, s, L)
    for (k0, _, _) in basis.neighbors[i]
        k = k0 + 1
        k == i && continue
        bf_profile_theta(old, i, k, s, L) != bf_profile_theta(new, i, k, s, L) &&
            return true
    end
    return false
end

# Compare each FSZ proposal to its chain state even when the proposed
# amplitude is already known. Always include newly occupied endpoints.
function bf_profile_fsz!(stats, basis, old, new, L)
    changed = affected = total = 0
    for s in 0:1, i in 1:L
        differs = bf_endpoint_changed(basis, old, new, i, s, L)
        changed += differs
        if bf_occupied(new, i+s*L)
            total += 1
            affected += differs || !bf_occupied(old, i+s*L)
        end
    end
    bf_record_sizes!(stats, changed, affected, total)
    return affected
end

function bf_profile_move!(basis, hop, valid, accepted)
    p = basis.timer.profile
    bf_profile_enabled(p) || return
    c = p.counters
    id = hop ? 940 : 945
    c[id] += 1
    c[id + (valid ? 2 : 1)] += 1
    valid || return
    c[id + (accepted ? 3 : 4)] += 1
    if basis.update_rows
        c[987] += 1
        c[988] += accepted
    end
end

function bf_profile_matrix!(p, basis, num, L, nq, anti, columns)
    c = p.counters
    old = basis.previous
    initial = old[1] == -1
    nr = length(first(basis.neighbors))
    c[930] += 1
    c[931] += 16L * nr
    c[936] += 4L
    # Groups 2 and 3 are the reverse directed bonds of groups 0 and 1.
    # Count the constant self term even at unoccupied sites.
    current = previous = common = (L, L)
    for s in 0:1
        nnew = nold = nsame = L
        for i in 1:L, (k0, _, _) in basis.neighbors[i]
            k = k0 + 1
            i == k && continue
            a = bf_profile_theta(num, i, k, s, L)
            b = initial ? 0 : bf_profile_theta(old, i, k, s, L)
            nnew += a != 0
            nold += b != 0
            nsame += a != 0 && a == b
            a == 0 || (c[936+a] += 2)
        end
        c[932+s] += nnew
        c[934+s] += nnew
        current = Base.setindex(current, nnew, s+1)
        previous = Base.setindex(previous, nold, s+1)
        common = Base.setindex(common, nsame, s+1)
    end
    if !anti
        return
    elseif !basis.update_rows
        c[985] += 1
        return
    end

    # Count occupied rows, distinct up/down pairs and sparse channel
    # products. Reused pairs have neither endpoint in the affected set.
    offset = p.sampling ? 0 : 10
    p.sampling || (c[989] += 1)
    used = kept = terms = reused = (0, 0)
    for s in 0:1
        rows = cached = additions = saved = 0
        for i in 1:L
            row = basis.rows[i+s*L]
            isempty(row) && continue
            rows += 1
            additions += length(row)
            # A trial may change just one spin column at a site. Pending
            # rows in the materialized Slater table are irrelevant then.
            cached_row = columns === nothing ? !basis.affected[i] : iszero(columns[i+s*L])
            if cached_row
                cached += 1
                saved += length(row)
            end
        end
        used = Base.setindex(used, rows, s+1)
        kept = Base.setindex(kept, cached, s+1)
        terms = Base.setindex(terms, additions, s+1)
        reused = Base.setindex(reused, saved, s+1)
    end
    pairs = prod(used) - prod(kept)
    sparse = prod(terms) - prod(reused) - pairs
    c[910+offset] += nq * sum(used)
    c[911+offset] += nq * (sum(used)-sum(kept))
    c[912+offset] += nq * sum(kept)
    c[913+offset] += nq * prod(used)
    c[914+offset] += nq * pairs
    c[950+offset] += nq * pairs * 15nr^2
    c[951+offset] += nq * pairs * ((1+3*(nr-1))^2-1)
    c[952+offset] += nq * sparse
    c[953+offset] += nq * sparse
    if !initial
        c[970+offset] += 16L * nr
        c[971+offset] += 2 * (sum(current) + sum(previous) - 2sum(common))
        added = prod(current) - prod(common)
        removed = prod(previous) - prod(common)
        c[972+offset] += nq * added
        c[973+offset] += nq * removed
        c[974+offset] += nq * (added + removed)
    end
end

const BF_PROFILE_LABELS = let
    labels = Pair{Int,String}[]
    function block!(first, prefix, names)
        for (i, name) in enumerate(names)
            push!(labels, first+i-1 => prefix * name)
        end
    end
    for (off, source) in ((0, "sample "), (10, "green "))
        block!(910+off, source, ("row requests", "row recompute", "row reuse",
                                "pair requests", "pair recompute"))
        block!(950+off, source * "term ", ("dense candidates", "geometry valid",
                                          "sparse pairs", "actual adds"))
    end
    for (off, source) in ((0, "sample "), (10, "green "))
        block!(970+off, source * "delta ", ("cnt total", "cnt changed", "pair new",
                                            "pair old", "pair total"))
    end
    block!(930, "cnt ", ("snapshots", "total entries"))
    block!(932, "cnt ", ("$kind$i nnz" for kind in ("group", "state") for i in 0:3))
    for (off, move) in ((0, "hop "), (5, "exchange "))
        block!(940+off, move, ("try", "candidate reject", "valid", "accept", "metropolis reject"))
    end
    block!(985, "", ("canonical full rebuild", "multi-QP legacy incremental",
                     "legacy non-FSZ proposal", "legacy non-FSZ accept prep",
                     "legacy non-FSZ Green rows"))
    labels
end

function write_bf_stats(io, name, s)
    calls = sum(s.changed)
    calls == 0 && return
    prefix = "    BF-FSZ $name "
    @printf(io, "%schanged stats         calls=%d mean=%.6f max=%d\n",
            prefix, calls, s.changed_sum/calls, s.changed_max)
    @printf(io, "%saffected stats        calls=%d mean=%.6f max=%d\n",
            prefix, calls, s.affected_sum/calls, s.affected_max)
    function hist(label, bins, counts)
        print(io, prefix, label)
        for (bin, n) in zip(bins, counts)
            print(io, " ", bin, ":", n)
        end
        println(io)
    end
    bins = ((0:16)..., "17-32", "33-64", "65-128", "129-256", "257+")
    hist("changed hist          ", bins, s.changed)
    hist("affected hist         ", bins, s.affected)
    hist("affected ratio hist  ", ("0", "<=1/16", "<=1/8", "<=1/4", "<=1/2", "<=3/4", "<1", "=1"), s.ratios)
end

function write_bf_profile(io, p, seconds=0.0, hamiltonian=0.0)
    p === nothing && return
    if p.enabled && (any(!iszero, p.counters) || any(!iszero, p.paths))
        write_bf_counters(io, p)
    end
    bf_write_inverse(io, p.inverse, seconds)
    bf_write_c2(io, p.c2, p.kfull, hamiltonian)
    return nothing
end

# Slots 1:3 are Green direct, fallback and oracle. Slots 4:7 are
# sampler direct, Pfaffian fallback, inverse fallback and oracle.
@inline function bf_materialize!(p, reason)
    bf_profile_enabled(p) && (p.materialized[reason] += 1)
    return nothing
end

function write_bf_counters(io, p)
    println(io, "  BF profile counters (MVMC_BF_PROFILE=1)")
    for (id, name) in BF_PROFILE_LABELS
        @printf(io, "    BF %-29s[%d] %12d\n", name, id, p.counters[id])
    end
    for (label, stats, start) in (("sample", p.sample, 1), ("green", p.green, 4))
        write_bf_stats(io, label, stats)
        sum(stats.changed) == 0 && continue
        @printf(io, "    BF-FSZ %s Pfaffian paths        optimized:%d direct-full:%d fallback:%d kFull:%d\n",
                label, p.paths[start], p.paths[start+1], p.paths[start+2], p.kfull)
    end
    @printf(io, "    BF-FSZ accepted inverse paths   optimized:%d direct-full:%d fallback:%d kFull:%d\n",
            p.paths[7], p.paths[8], p.paths[9], p.kfull)
    m = p.materialized
    @printf(io, "    BF-FSZ green full materialize   direct-full:%d fallback:%d oracle:%d\n",
            m[1], m[2], m[3])
    @printf(io, "    BF-FSZ sample full materialize  direct-full:%d pf-fallback:%d inv-fallback:%d oracle:%d\n",
            m[4], m[5], m[6], m[7])
    # Slater and inverse changes are committed together in Julia.
    @printf(io, "    BF-FSZ sample Slater commits    optimized:%d direct-full:%d fallback:%d\n",
            p.paths[7], p.paths[8], p.paths[9])
    checks = p.inverse === nothing ? zeros(3) : p.inverse.checks
    @printf(io, "    BF-FSZ inverse checks           seconds_max_rank:%.9f antisymmetry_max:%.17e affected_residual_max:%.17e\n",
            checks[1], checks[2], checks[3])
end
