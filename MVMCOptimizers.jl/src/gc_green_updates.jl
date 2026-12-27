# All Green functions at a measured configuration share the same sorted
# electron labels and component inverses. The scratch state is separate
# from the exact Fock amplitude cache. A probe is never committed.
mutable struct GCGreen{K}
    anchor::Union{Nothing,K}
    updates::GCUpdates
    labels::Vector{Int}
    positions::Vector{Int}
    permutation::Vector{Int}
    removed::Vector{Int}
    inserted::Vector{Int}
    small::Matrix{ComplexF64}
end

function GCGreen(::Type{K}, data, counts, anchor=nothing) where {K}
    m = 2data.modpara.nsite
    nq = length(data.qp_weights.qp_full_weight)
    # The largest operator rank bounds the number of simultaneous hops.
    k = 2
    for term in Iterators.flatten((data.nbody_g, data.nbody_inter_all))
        k = max(k, length(term.factors))
    end
    k = min(k, m÷2)
    shared = anchor === nothing ? nothing : anchor.updates
    labels = anchor === nothing ? zeros(Int, m) : anchor.labels
    return GCGreen{K}(nothing, GCUpdates(m, nq, counts; shared), labels, zeros(Int, m),
                      zeros(Int, m), sizehint!(Int[], k), sizehint!(Int[], k),
                      zeros(ComplexF64, 2k, 2k))
end

function gc_green_labels!(g, cfg, mask, n, next_n)
    removed = empty!(g.removed)
    inserted = empty!(g.inserted)
    trial = g.updates.trial
    copyto!(trial, 1, g.labels, 1, n)
    for i in 1:n
        iszero(cfg.ele_num[g.labels[i]+1]) && push!(removed, i)
    end
    for i in 1:next_n
        site = cfg.ele_idx[i]
        g.positions[site+1] = i
        fock_occupied(mask, site) || push!(inserted, site)
    end
    if length(removed) == length(inserted) > 0
        for (i, r) in enumerate(removed)
            trial[r] = inserted[i]
        end
        length(removed) == 1 && return :hop
        2length(removed) <= size(g.small,1) && return :multi
    elseif isempty(removed) && length(inserted) == 2
        gc_edit_labels!(trial, n, false, true, 0, 0, inserted[1], inserted[2])
        return :add
    elseif isempty(inserted) && length(removed) == 2
        gc_edit_labels!(trial, n, false, false, removed[1], removed[2], 0, 0)
        return :remove
    end
    return :direct
end

function gc_green_multi!(g, cache, n, q)
    u = g.updates
    k = length(g.removed)
    B = view(u.inverse, 1:n, 1:n, q)
    V = view(u.original, 1:n, 1:k)
    X = view(cache.matrix, 1:n, 1:k)
    M = view(g.small, 1:2k, 1:2k)
    for (j, r) in enumerate(g.removed), i in 1:n
        V[i,j] = gc_slater(cache, q, u.trial[r], u.trial[i])
    end
    # No inverse update follows a measurement. Factor M in place.
    ratio = skew_column_ratio!(B, V, X, M, M, cache.pivots, g.removed)
    # A zero ratio can indicate an unreliable pivot. Recompute this
    # component even when the other projections give a nonzero sum.
    iszero(ratio) && return first(gc_component!(cache, u.trial, n, q))
    return ratio * u.pf[q]
end

function gc_green_anchor!(g, cache, mask, n)
    g.anchor == mask && return
    u = g.updates
    gc_sorted_labels!(g.labels, mask)
    gc_rebuild!(u, cache, g.labels, n)
    for q in eachindex(u.pf)
        iszero(u.pf[q]) && (u.regular[q] = false)
    end
    g.anchor = mask
end

# The sampling phase may have overwritten the inverses since the last
# visit. Prepare the shared, read-only entries once before spawning tasks.
function gc_share_anchor!(workers, mask)
    cache = first(workers)
    g = cache.green
    g === nothing && return
    gc_green_anchor!(g, cache, mask, count_ones(mask))
    for slot in 2:length(workers)
        local_green = workers[slot].green
        local_green.updates.ip = g.updates.ip
        local_green.anchor = mask
    end
end

function gc_green_candidate!(g, cache, mask, next, amplitude)
    cached = get(cache.amplitudes, next, nothing)
    cached === nothing || return cached
    next_n = count_ones(next)
    gc_projected_zero(cache, next, next_n) && return zero(ComplexF64), 0.0
    u = g.updates
    n = count_ones(mask)
    gc_green_anchor!(g, cache, mask, n)
    abs(u.ip-amplitude) <= 1e-10*abs(amplitude) || return gc_amplitude!(cache, next)
    cfg = gc_config!(cache, next)
    move = gc_green_labels!(g, cfg, mask, n, next_n)
    move === :direct && return gc_amplitude!(cache, next)
    a = isempty(g.removed) ? 0 : g.removed[1]
    b = length(g.removed) < 2 ? 0 : g.removed[2]
    for i in 1:next_n
        g.permutation[i] = g.positions[u.trial[i]+1]
    end
    parity = fock_order_sign!(g.permutation, next_n)
    weights = gc_weights(cache)
    ip = zero(ComplexF64)
    envelope = 0.0
    for q in eachindex(weights)
        pf = if move === :multi && u.regular[q]
            gc_green_multi!(g, cache, n, q)
        else
            gc_candidate_component!(u, cache, n, next_n, move, a, b, q)
        end
        isfinite(pf) || return gc_amplitude!(cache, next)
        term = weights[q]*pf
        ip += term
        envelope += abs(term)
    end
    isfinite(ip) && abs(ip) > envelope/16 || return gc_amplitude!(cache, next)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, cache.data)
    proj = log_proj_val(cfg.ele_proj_cnt, cache.data)
    isfinite(proj) || error("Nonfinite grand canonical projection")
    return parity*ip, proj
end
