# Diagnostic output for the staged grand-canonical estimator. Each chain
# leader owns its stream. A new bin replaces the previous trace at sample 0.
const GC_LANCZOS_STAGES = (
    "coefficient-initial", "pilot-warm-up", "pilot-sample",
    "coefficient-warm-up", "coefficient-sample", "final-bootstrap",
    "final-warm-up", "final-sample",
)

mutable struct GCLanczosTrace
    chain::Int
    words::Int
    counts::Array{Int,3}
    seconds::Vector{Float64}
    stage::Int
    started::UInt64
    kind::Int
    generation::Int
    io::Union{Nothing,IOStream}
    failed::Bool
end

function gc_lanczos_trace(ctx, p)
    ctx.rank1 == 0 && get(ENV, "MVMC_GC_B0_LANCZOS_TRACE", "") == "1" || return nothing
    stages = length(GC_LANCZOS_STAGES)
    kinds = gc_projected_spin(p) > 0 ? 4 : 3
    return GCLanczosTrace(ctx.group1, cld(2p.nsite, 64), zeros(Int, 4, kinds, stages),
                          zeros(stages), 0, 0, 0, 0, nothing, false)
end

function gc_trace_stage!(t, stage)
    now = time_ns()
    t.stage == 0 || (t.seconds[t.stage] += 1e-9*(now-t.started))
    t.started = now
    t.stage = stage
end

function gc_trace_step!(t, old, proposed, accepted)
    different = old != proposed
    k = t.kind + 1
    s = t.stage
    t.counts[1,k,s] += 1
    t.counts[2,k,s] += different
    t.counts[3,k,s] += accepted
    t.counts[4,k,s] += different && accepted
    s >= 7 && accepted && (t.generation += 1)
end

function gc_trace_sample!(t, sample, mask)
    t.failed && return
    try
        if t.io === nothing
            t.io = open("gc-b0-lanczos.chain$(t.chain)", "w")
        end
        println(t.io, "S ", GC_LANCZOS_STAGES[t.stage], " ", sample, " ", count_ones(mask))
    catch e
        e isa SystemError || e isa Base.IOError || rethrow()
        t.failed = true
    end
end

# The integrity field compares snapshots within one run. Include every
# configuration word and all five scaled values emitted by Julia. C also
# includes private solver metadata, so its identifier can differ.
function gc_trace_mix(h, u)
    for i in 0:7
        h = (h ⊻ ((u >> (8i)) & 0xff)) * UInt64(1099511628211)
    end
    return h
end

gc_trace_word(mask, i) = (mask >> (64i)) % UInt64
gc_trace_class(v) = v.logabs != -Inf ? 0 : power_exact_zero(v) ? 1 : 2

function gc_trace_snapshot!(t, j, mask, energy, value, wave, refinement)
    size(t.counts, 2) == 4 && !t.failed || return
    point = get(refinement.points, mask, nothing)
    basis = point === nothing ? nothing : point.snapshot
    if basis === nothing
        basis = (value(mask, 0), value(mask, 1), value(mask, 2), wave(mask, 0), wave(mask, 1))
    end
    # Julia stores bra amplitudes. The trace reports the physical ket.
    h = gc_trace_mix(UInt64(1469598103934665603), UInt64(t.words))
    for i in 0:t.words-1
        h = gc_trace_mix(h, gc_trace_word(mask, i))
    end
    for v in basis
        h = gc_trace_mix(h, UInt64(gc_trace_class(v)))
        for x in (real(v.phase), -imag(v.phase), v.logabs, v.logerror)
            h = gc_trace_mix(h, reinterpret(UInt64, x))
        end
    end
    io = t.io
    try
        print(io, "F1 ", j, " ", t.generation, " ", max(one(h), h), " ", t.words)
        for i in 0:t.words-1
            @printf(io, " %016x", gc_trace_word(mask, i))
        end
        @printf(io, " %.17g %.17g", real(energy), -imag(energy))
        for v in basis
            @printf(io, " %d %.17g %.17g %.17g", gc_trace_class(v),
                    real(v.phase), -imag(v.phase), v.logabs)
        end
        println(io)
    catch e
        e isa SystemError || e isa Base.IOError || rethrow()
        t.failed = true
    end
end

function gc_trace_finish!(t, success)
    gc_trace_stage!(t, 0)
    io = t.io
    if io !== nothing
        try
            try
                for (s, name) in enumerate(GC_LANCZOS_STAGES)
                    @printf(io, "T %s %.9f\n", name, t.seconds[s])
                    for k in axes(t.counts, 2)
                        println(io, "C $name $(k-1) ", join(view(t.counts, :, k, s), " "))
                    end
                end
                t.failed || println(io, "END ", success ? 0 : 5)
            finally
                close(io)
                t.io = nothing
            end
        catch e
            e isa SystemError || e isa Base.IOError || rethrow()
            t.failed = true
        end
    end
    t.failed && println(stderr, "GC B0 trace I/O failure")
end
