# The C reader accepts leading whitespace and an optional sign, but requires
# strtol to consume the entire remaining string. Invalid values disable it.
function gc_debug_interval(value=get(ENV, "MVMC_GC_DEBUG_REBUILD_INTERVAL", ""))
    occursin(r"\A[ \t\r\n\v\f]*\+?[0-9]+\z", value) || return 0
    interval = tryparse(Int, value)
    return interval !== nothing && 1 <= interval <= 1_000_000_000 ? interval : 0
end

struct GCMeasureFault
    kind::Symbol
    sample::Int
    world::Int
    rank::Int
    index::Int
end

function gc_measure_fault(raw, world, split_rank, first, stop)
    m = match(r"\A([a-z_]{1,31}):\s*([+-]?[0-9]+)(?::rank=\s*([+-]?[0-9]+))?", raw)
    if m !== nothing && m[1] in ("rebuild_nonfinite", "zero_ip")
        sample = tryparse(Int, m[2])
        rank = m[3] === nothing ? -1 : tryparse(Int, m[3])
        if sample !== nothing && first <= sample < stop && rank !== nothing &&
           (rank < 0 || rank == world)
            return GCMeasureFault(Symbol(m[1]), sample, world, split_rank, sample-first+1)
        end
    end
    return nothing
end

# Slots belong to a static team, independent of Julia's thread IDs (which
# can include the interactive pool). Allocate minor scratch only at a node.
struct GCThreadWork
    audit::Bool
    counts::Matrix{Int}
    minors::Vector{Tuple{Matrix{ComplexF64},Vector{Int}}}
end

gc_capacity(::Nothing) = 1
gc_capacity(team::GCThreadWork) = size(team.counts, 2)

function gc_thread_work()
    audit = !(get(ENV, "MVMC_GC_OMP_AUDIT", "") in ("", "0"))
    threaded = vmc_inner_threading_requested(true) && Threads.threadid() == 1 &&
               ccall(:jl_in_threaded_region, Cint, ()) == 0
    threaded || audit || return nothing
    nt = threaded ? Threads.nthreads() : 1
    return GCThreadWork(audit, zeros(Int, 2, nt), Tuple{Matrix{ComplexF64},Vector{Int}}[])
end

# Measure the selected visit even if identical masks normally share an
# estimator. All ranks of a split chain must agree on the storage format.
function gc_job_stats(p, ctx)
    world = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    lo, hi = split_loop(p.nvmc_sample, ctx.rank1, ctx.size1)
    fault = gc_measure_fault(get(ENV, "MVMC_GC_FAULT_MEASURE", ""), world, ctx.rank1, lo, hi)
    ordered = fault !== nothing
    if ctx.size1 > 1
        ordered = allreduce_max_scalar(ctx, Int(ordered); which=:comm1) != 0
    end
    return GCComponentStats(interval=gc_debug_interval(), fault=fault, ordered=ordered,
                            team=gc_thread_work())
end

function gc_measure_amplitude!(cache, mask, index)
    amplitude = gc_amplitude!(cache, mask)
    cache.data.modpara.grand_canonical || return amplitude
    f = cache.stats.fault
    ip = amplitude[1]
    if f !== nothing && f.index == index
        n = count_ones(mask)
        println(stderr, "GC fault injected: kind=$(f.kind) world_rank=$(f.world) sample=$(f.sample) ncur=$n")
        # Keep the shared Slater table and cached amplitude intact. At the
        # vacuum there is no matrix to rebuild, so test the scalar result.
        if f.kind === :rebuild_nonfinite && n >= 2
            error("Error: GC measurement rank:$(f.rank) sample:$(f.sample) failed the matrix rebuild.")
        end
        ip = f.kind === :zero_ip ? zero(ip) : ComplexF64(NaN)
    end
    if !isfinite(ip) || iszero(ip)
        location = f === nothing ? "visit $index" : "rank:$(f.rank) sample:$(f.sample)"
        error("Error: GC measurement $location has a zero or nonfinite amplitude.")
    end
    return amplitude
end

# One per job, shared across optimization steps and measurement bins.
# Counters reflect work done on this rank, including Green function probes.
Base.@kwdef mutable struct GCComponentStats
    interval::Int = 0
    moves_generation::Int = 0
    fault::Union{Nothing,GCMeasureFault} = nothing
    ordered::Bool = false
    team::Union{Nothing,GCThreadWork} = nothing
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

function gc_counters(s)
    return [s.rebuild, s.to_pfonly, s.recover, s.probe_rebuild,
            s.debug_near_singular, s.direct_value, s.cofactor_gradient,
            s.composite_zero]
end

function gc_report_components!(io, ctx, stats, workers=nothing)
    counters = gc_counters(stats)
    if workers !== nothing
        for slot in 2:length(workers)
            counters .+= gc_counters(workers[slot].stats)
        end
    end
    reduce_sum_to_root!(ctx, counters)
    team = stats.team
    nt = gc_capacity(team)
    if is_output_rank(ctx)
        println(io, "GC component stats: thread_capacity=$nt rebuild=$(counters[1]) ",
            "to_pfonly=$(counters[2]) recover=$(counters[3]) probe_rebuild=$(counters[4]) ",
            "debug_near_singular=$(counters[5]) direct_value=$(counters[6]) ",
            "cofactor_gradient=$(counters[7]) composite_zero=$(counters[8])")
    end
    if team !== nothing && team.audit
        rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
        for (i, path) in enumerate(("green", "cofactor"))
            counts = view(team.counts, i, :)
            total = sum(counts)
            width = iszero(total) ? 0 : nt
            active = count(!iszero, counts)
            println(io, "GC OMP audit: world_rank=$rank path=$path team_min=$width ",
                    "team_max=$width workers=$active work=$total")
        end
    end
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
