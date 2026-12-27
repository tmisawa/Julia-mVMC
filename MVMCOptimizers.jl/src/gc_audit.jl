# The C reader accepts leading whitespace and an optional sign, but requires
# strtol to consume the entire remaining string. Invalid values disable it.
function gc_debug_interval(value=get(ENV, "MVMC_GC_DEBUG_REBUILD_INTERVAL", ""))
    occursin(r"\A[ \t\r\n\v\f]*\+?[0-9]+\z", value) || return 0
    interval = tryparse(Int, value)
    return interval !== nothing && 1 <= interval <= 1_000_000_000 ? interval : 0
end

# One per job, shared across optimization steps and measurement bins.
# Counters reflect work done on this rank, including Green function probes.
Base.@kwdef mutable struct GCComponentStats
    interval::Int = 0
    moves_generation::Int = 0
    accepted::Int = 0
    rebuild::Int = 0
    to_pfonly::Int = 0
    recover::Int = 0
    probe_rebuild::Int = 0
    debug_near_singular::Int = 0
    direct_value::Int = 0
    cofactor_gradient::Int = 0
    composite_zero::Int = 0
    snapshot::Vector{ComplexF64} = ComplexF64[]
    partials::Vector{ComplexF64} = ComplexF64[]
end

function gc_report_components!(io, ctx, stats)
    counters = [stats.rebuild, stats.to_pfonly, stats.recover, stats.probe_rebuild,
                stats.debug_near_singular, stats.direct_value, stats.cofactor_gradient,
                stats.composite_zero]
    reduce_sum_to_root!(ctx, counters)
    is_output_rank(ctx) || return
    # The Julia GC sampler and estimators share one workspace per rank.
    println(io, "GC component stats: thread_capacity=1 rebuild=$(counters[1]) ",
        "to_pfonly=$(counters[2]) recover=$(counters[3]) probe_rebuild=$(counters[4]) ",
        "debug_near_singular=$(counters[5]) direct_value=$(counters[6]) ",
        "cofactor_gradient=$(counters[7]) composite_zero=$(counters[8])")
end

function gc_debug_due!(stats, move)
    # Spin bridges already rebuild the accepted endpoint and do not count
    # towards the interval in GCMakeOneStep.
    (iszero(stats.interval) || move === :bridge) && return false
    stats.accepted += 1
    return iszero(stats.accepted % stats.interval)
end

function gc_reject_zero!(cache, mask, logold)
    cache.stats.composite_zero += 1
    return mask, logold
end

# Compare one component at a time to limit temporary storage to one inverse.
# Continue from the rebuilt state, just as GCDebugCheckFastState does.
function gc_debug_rebuild!(u, cache, labels, n)
    stats = cache.stats
    saved = resize!(stats.snapshot, n*n)
    for q in eachindex(u.pf)
        pf = u.pf[q]
        regular = u.regular[q]
        inverse = view(u.inverse, 1:n, 1:n, q)
        regular && copyto!(saved, inverse)
        gc_rebuild_component!(u, cache, labels, n, q)
        if !regular && u.regular[q]
            error("GC debug state mismatch qp=$(q-1) fast=PFONLY rebuild=INVERSE")
        elseif regular && !u.regular[q]
            stats.debug_near_singular += 1
        end
        err = abs(pf-u.pf[q]) / max(1.0, abs(u.pf[q]))
        err <= 1e-8 || error("GC debug Pfaffian mismatch qp=$(q-1) error=$err")
        regular && u.regular[q] || continue
        for j in 1:n, i in 1:n
            v = inverse[i,j]
            err = abs(saved[i+(j-1)*n]-v) / max(1.0, abs(v))
            err <= 1e-8 || error(
                "GC debug inverse mismatch qp=$(q-1) row=$(i-1) column=$(j-1) error=$err",
            )
        end
    end
    return u.ip = gc_sum(cache, u.pf)
end

# The leader samples for the whole chain. Preserve the per-rank partial
# sums and combine four children per parent, as in a single-node MPICH
# short reduction. Other MPI reduction trees can round differently.
function gc_reduce_partials!(partials)
    n = length(partials)
    for parent in fld(n-2, 4):-1:0
        for child in 4parent+1:min(4parent+4, n-1)
            partials[parent+1] += partials[child+1]
        end
    end
    return first(partials)
end

function gc_component_sum(weights, values, partials)
    ranks = length(partials)
    if ranks <= 1
        ip = zero(ComplexF64)
        for q in eachindex(weights)
            ip += weights[q]*values[q]
        end
        return ip
    end
    for rank in 0:ranks-1
        ip = zero(ComplexF64)
        for q in split_range(length(weights), rank, ranks)
            ip += weights[q]*values[q]
        end
        partials[rank+1] = ip
    end
    return gc_reduce_partials!(partials)
end

# On small systems the entire Fock space fits in the amplitude cache.
# Record transitions into and out of component nodes using the Pfaffians
# already evaluated there, without factoring a repeated configuration.
function gc_count_nodes!(cache, mask, proposed)
    nodes = cache.zero_components
    (isempty(nodes) || iszero(proposed)) && return
    before = get(nodes, mask, nothing)
    after = get(nodes, proposed, nothing)
    if before === nothing
        after === nothing || (cache.stats.to_pfonly += count(after))
    elseif after === nothing
        cache.stats.recover += count(before)
    else
        for i in eachindex(before, after)
            cache.stats.to_pfonly += !before[i] && after[i]
            cache.stats.recover += before[i] && !after[i]
        end
    end
    return
end
