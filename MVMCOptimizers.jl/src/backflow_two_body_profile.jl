# C2 is the general-orbital Green function for an ordered pair of hops.
# Its detail section describes rank zero only. The ordinary BackFlow
# counters in the same report are reduced over all ranks.
const BF_C2_SOURCES = ("measurement", "pair_hop", "exchange", "inter_all")
const BF_C2_OUTCOMES = ("occupancy_zero", "sector_zero", "evaluated")
const BF_C2_PATHS = ("legacy_full", "optimized_row", "direct_full", "fallback", "debug_oracle")
const BF_C2_COMPONENTS = ("dispatch", "state_projection", "bf_count", "candidate_build",
                          "pfaffian", "restore", "affected_collect")
const BF_C2_TERMS = ("number", "transfer", "pair_hop", "exchange", "inter_all")

Base.@kwdef mutable struct BFC2Source
    classes::Vector{Int} = zeros(Int, 15)
    outcomes::Vector{Int} = zeros(Int, length(BF_C2_OUTCOMES))
    paths::Vector{Int} = zeros(Int, length(BF_C2_PATHS))
    seconds::Vector{Float64} = zeros(length(BF_C2_COMPONENTS))
    sizes::BFMoveStats = BFMoveStats()
    at_threshold::Int = 0
end

Base.@kwdef mutable struct BFC2Reuse
    seen::Set{NTuple{4,Int}} = Set{NTuple{4,Int}}()
    invocations::Int = 0
    calls::Int = 0
    distinct::Int = 0
end

struct BFC2Profile
    sources::NTuple{4,BFC2Source}
    terms::Vector{Float64}
    census::Union{Nothing,NTuple{2,BFC2Reuse}}
end
BFC2Profile(reuse) = BFC2Profile(ntuple(_ -> BFC2Source(), 4), zeros(length(BF_C2_TERMS)),
                                 reuse ? (BFC2Reuse(), BFC2Reuse()) : nothing)

@inline function bf_c2_profile(cache)
    b = cache.backflow
    (b === nothing || cache.anti || b.updates === nothing) && return nothing
    p = b.timer.profile
    return p === nothing ? nothing : p.c2
end

# Equality pattern of i,j,k,l in c†i cj c†k cl. Only class 15 can
# produce a two-particle move. The signed operator indices are one-based.
function bf_c2_class(ops)
    i, j, k, l = ops
    j, l = -j, -l
    if i == j
        j == k && return k == l ? 1 : 2
        j == l && return 3
        return k == l ? 4 : 5
    elseif i == k
        j == l && return 6
        return k == l ? 7 : 8
    elseif i == l
        return j == k ? 9 : 10
    elseif j == k
        return k == l ? 11 : 12
    end
    j == l && return 13
    return k == l ? 14 : 15
end

function bf_c2_begin!(p, scope)
    if p.census !== nothing
        reuse = p.census[scope]
        empty!(reuse.seen)
        reuse.invocations += 1
    end
    return nothing
end

function bf_c2_record!(p, source, ops)
    p.census === nothing && return
    reuse = p.census[source == 1 ? 1 : 2]
    reuse.calls += 1
    if !(ops in reuse.seen)
        push!(reuse.seen, ops)
        reuse.distinct += 1
    end
    return nothing
end

@inline function bf_c2_end_term!(p, index, start)
    p === nothing && return UInt64(0)
    stop = time_ns()
    p.terms[index] += (stop-start)*1e-9
    return stop
end

@inline function bf_two_body_green(green, p, source, cache, mask, ops, index)
    p === nothing && return green(ops, index)
    return bf_c2_green!(green, p, source, cache, mask, ops, index)
end

function bf_c2_green!(green, p, source, cache, mask, ops, index)
    start = time_ns()
    s = p.sources[source]
    class = bf_c2_class(ops)
    s.classes[class] += 1
    dispatch = time_ns()
    s.seconds[1] += (dispatch-start)*1e-9
    class == 15 || return green(ops, index)

    b = cache.backflow
    u = b.updates
    next, _ = fock_apply(mask, ops)
    outcome = if mask == next
        1
    elseif (u.check !== nothing && u.check.options.c2_zero) ||
           gc_projected_zero(cache, next, count_ones(next))
        2
    else
        3
    end
    s.outcomes[outcome] += 1
    projection = time_ns()
    s.seconds[2] += (projection-dispatch)*1e-9
    outcome == 3 || return green(ops, index)

    affected = bf_profile_fsz!(s.sizes, b, mask, next, cache.data.modpara.nsite)
    s.at_threshold += affected >= u.kfull
    bf_c2_record!(p, source, ops)
    s.seconds[7] += (time_ns()-projection)*1e-9

    # The row collector and builder already have nested timers 91 and
    # 92. Charge their differences once, including full evaluations.
    timer = b.timer
    collect_before = ctimer_seconds(timer, 91)
    build_before = ctimer_seconds(timer, 92)
    t = time_ns()
    value = green(ops, index)
    elapsed = (time_ns()-t)*1e-9
    collect_time = ctimer_seconds(timer, 91)-collect_before
    build_time = ctimer_seconds(timer, 92)-build_before
    s.seconds[3] += collect_time
    s.seconds[4] += build_time
    s.seconds[5] += max(0.0, elapsed-collect_time-build_time)
    s.paths[u.path === :optimized ? 2 : u.path === :direct ? 3 : 4] += 1
    return value
end

function bf_write_c2(io, p, kfull, total)
    p === nothing && return
    println(io, "BF_FSZ_C2_DETAIL_PROFILE_BEGIN version=1 rank=0 env=MVMC_BF_FSZ_C2_DETAIL_PROFILE")
    evaluated = gate = 0
    for (name, s) in zip(BF_C2_SOURCES, p.sources)
        for (i, n) in enumerate(s.classes)
            println(io, "source=$name class=$i calls=$n")
        end
        for (label, n) in zip(BF_C2_OUTCOMES, s.outcomes)
            println(io, "source=$name outcome=$label calls=$n")
        end
        for (label, n) in zip(BF_C2_PATHS, s.paths)
            println(io, "source=$name path=$label calls=$n")
        end
        stats = s.sizes
        calls = s.outcomes[3]
        println(io, "source=$name changed calls=$calls sum=$(stats.changed_sum) max=$(stats.changed_max)")
        println(io, "source=$name affected calls=$calls sum=$(stats.affected_sum) max=$(stats.affected_max) at_or_above_k_full=$(s.at_threshold)")
        println(io, "source=$name ordered_descriptors=$(s.classes[15])")
        for i in eachindex(stats.changed)
            println(io, "source=$name changed_hist bin=$(i-1) calls=$(stats.changed[i])")
            println(io, "source=$name affected_hist bin=$(i-1) calls=$(stats.affected[i])")
        end
        for (label, x) in zip(BF_C2_COMPONENTS, s.seconds)
            @printf(io, "source=%s component=%s seconds_rank0=%.9f\n", name, label, x)
        end
        evaluated += calls
        gate += s.at_threshold
    end
    for (label, x) in zip(BF_C2_TERMS, p.terms)
        @printf(io, "hamiltonian_term=%s seconds_rank0=%.9f\n", label, x)
    end
    # The diagonal terms include the spin contribution in Julia.
    terms = sum(p.terms)
    println(io, "sz_seconds_rank0=0.000000000")
    @printf(io, "timer41_seconds_rank0=%.9f hamiltonian_term_seconds_rank0=%.9f sz_seconds_rank0=0.000000000 wrapper_overhead_seconds_rank0=%.9f\n",
            total, terms, total-terms)
    println(io, "affected_gate k_full=$kfull evaluated_calls=$evaluated at_or_above_k_full=$gate pass=$(Int(iszero(gate)))")
    if p.census !== nothing
        for (scope, r) in zip(("measurement", "hamiltonian"), p.census)
            ratio = iszero(r.distinct) ? 0.0 : r.calls/r.distinct
            @printf(io, "reuse_census scope=%s invocations=%d true_calls=%d unique_exact_ordered_moves=%d duplicate_true_calls=%d overflow_calls=0 reuse_ratio=%.9f\n",
                    scope, r.invocations, r.calls, r.distinct, r.calls-r.distinct, ratio)
        end
    end
    println(io, "BF_FSZ_C2_DETAIL_PROFILE_END")
end
