# Optional sampling statistics from vmcmake_gc.c's testing build. One
# record per chain and generation, including warmup and impossible moves.
const GC_MOVE_NAMES = ("hop", "add2", "remove2", "add4", "remove4", "global", "swap")

Base.@kwdef mutable struct GCMoveStats
    counts::Array{Int,3} = zeros(Int, 3, length(GC_MOVE_NAMES), 2)
    phase::Int = 1
    move::Int = 1
end

@inline function gc_move_select!(s, move)
    s === nothing && return
    s.move = move
    s.counts[1, move, s.phase] += 1
    return nothing
end

@inline function gc_move_propose!(s)
    s === nothing || (s.counts[2, s.move, s.phase] += 1)
    return nothing
end

@inline function gc_move_accept!(s)
    s === nothing || (s.counts[3, s.move, s.phase] += 1)
    return nothing
end

function gc_write_moves!(s, cache, ctx)
    rank = ctx.is_mpi ? MPI.Comm_rank(MPI.COMM_WORLD) : 0
    p = cache.data.modpara
    generation = cache.stats.moves_generation
    # The six original rows have no dedicated slot for finite-spin swaps.
    nmoves = gc_projected_spin(p) > 0 ? 7 : 6
    nq = length(gc_weights(cache))
    open("gc-b0-stats.rank$rank", "a") do io
        since_refresh = 0
        for (phase, name) in enumerate(("warmup", "sample"))
            for move in 1:nmoves
                selected, proposed, accepted = view(s.counts, :, move, phase)
                since_refresh += accepted
                # Each bridge evaluates a full endpoint and rebuilds on
                # acceptance, including a redraw of the current occupation.
                endpoint = move > 3 ? proposed * nq : 0
                rebuild = move > 3 ? accepted : 0
                println(io, "GC B0: world_rank=$rank generation=$generation phase=$name ",
                    "move=$(GC_MOVE_NAMES[move]) selected=$selected proposed=$proposed ",
                    "self_loop=$(selected-proposed) accepted=$accepted rejected=$(proposed-accepted) ",
                    "endpoint_qp=$endpoint commit_rebuild=$rebuild")
            end
            # The refresh clock continues through the warmup boundary.
            periodic, since_refresh = divrem(since_refresh, p.nsite + 1)
            println(io, "GC B0 periodic: world_rank=$rank generation=$generation phase=$name rebuild=$periodic")
        end
    end
    cache.stats.moves_generation += 1
    return nothing
end
