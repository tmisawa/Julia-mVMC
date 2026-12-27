# Antiparallel BackFlow needs an inverse for each accepted projection.
# A vanishing component alone says nothing about the Metropolis decision.
# Only an accepted proposal needs the full inverse recovery check.
function bf_singular_components(cache, mask)
    cache.anti && cache.backflow !== nothing && haskey(cache.zero_components, mask)
end

function bf_recovery_error(stage)
    error("Error: BackFlow checked recovery failed at $stage.")
end

function bf_candidate_labels!(out, labels, m, hop, a, i, j, s, b, t)
    copyto!(out, labels)
    out[a+s*m+1] = j
    hop || (out[b+t*m+1] = i)
    return out
end

function bf_full_inverse_ok!(cache, mask, sites)
    p = cache.data.modpara
    cfg = gc_config!(cache, mask)
    bf_slater!(cache, cfg, length(sites), p.nsite)
    labels = copy(sites)
    labels[p.nelec+1:end] .+= p.nsite
    inverse = zeros(ComplexF64, length(sites), length(sites))
    for q in eachindex(gc_weights(cache))
        _, ok = bf_pair_factor!(cache.backflow.pair, cache.slater, labels, p.nsite, q, inverse)
        ok || return false
    end
    return true
end

# A test transaction owns separate Slater and factorization storage. The
# accepted snapshot changes only after a second decision with the same draw.
mutable struct BFTransaction{C,T}
    ref::C
    pending::Set{String}
    first_rank::Int
    ranks::Int
    trace::Bool
    canonical::Bool
    candidate::Vector{Int}
    current::T
    proposals::Int
    accepts::Int
    periodic::Int
    since_refresh::Int
end

function bf_transaction_state!(ref, mask, sites; inverse=true, canonical=true)
    p = ref.data.modpara
    cfg = gc_config!(ref, mask)
    make_proj_cnt!(cfg.ele_proj_cnt, cfg.ele_num, ref.data)
    bf_complete_slater!(ref)
    labels = copy(sites)
    labels[p.nelec+1:end] .+= p.nsite
    weights = gc_weights(ref)
    pf = similar(weights)
    inv = zeros(ComplexF64, length(labels), length(labels), inverse ? length(pf) : 0)
    regular = true
    if canonical && !inverse
        # C uses the skew factorization for the canonical proposal and
        # Pfaffian-only recovery, then the pairing block for acceptance.
        status, _ = bf_component_pf!(pf, ref.slater, labels, 2p.nsite, ref.matrix, ref.pivots)
        iszero(status) || bf_recovery_error("proposal full Pfaffian")
    else
        for q in eachindex(pf)
            out = inverse ? view(inv, :, :, q) : nothing
            pf[q], ok = bf_pair_factor!(ref.backflow.pair, ref.slater, labels, p.nsite, q, out)
            regular &= ok
        end
    end
    ip = zero(ComplexF64)
    for q in eachindex(pf)
        ip += weights[q]*pf[q]
    end
    projection = log_proj_val(cfg.ele_proj_cnt, ref.data)
    logip = reference_log(reference_abs(ip))
    return (; pf, inv, regular, logip, projection, sites=copy(sites), slater=copy(ref.slater),
            counts=copy(cfg.ele_proj_cnt), bf_counts=bf_dump_counts(ref.backflow, cfg.ele_num))
end

function bf_transaction(cache::GrandCanonicalCache{K}, mask, idx, ranks, world) where {K}
    cache.backflow !== nothing && cache.anti || return nothing
    trace = haskey(ENV, "MVMC_BF_TEST_TRACE")
    raw = get(ENV, "MVMC_BF_TEST_FAILURE", "")
    !trace && isempty(raw) && return nothing
    failures = Set(String.(split(raw, ','; keepempty=false)))
    allowed = ("proposal", "proposal_negative", "proposal_nan", "accept_lu", "accept_inverse",
               "accept_pf", "accept_reject", "full_pf", "full_inverse", "periodic")
    all(in(allowed), failures) || error("Error: invalid MVMC_BF_TEST_FAILURE.")
    ref = bf_dump_cache(K, cache.data)
    current = bf_transaction_state!(ref, mask, idx)
    current.regular || bf_recovery_error("periodic full inverse")
    isfinite(current.logip) || bf_recovery_error("periodic log amplitude")
    tx = BFTransaction(ref, failures, world, ranks, trace, cache.backflow.updates === nothing,
                       copy(idx), current, 0, 0, 0, 0)
    bf_trace!(tx, -1, false, 0.0, current.logip, false, false)
    return tx
end

function bf_trace_values(io, entries)
    print(io, '[')
    for (i, x) in enumerate(entries)
        i > 1 && print(io, ',')
        isfinite(x) || error("Nonfinite BackFlow trace value")
        @printf(io, "[%.17e,%.17e]", real(x), imag(x))
    end
    print(io, ']')
end

function bf_trace!(tx, kind, accepted, draw, proposed_log, proposal_recovery, accept_recovery)
    tx.trace || return
    state = tx.current
    # One sampler per split group. Reproduce the rank-local QP slices,
    # including empty slices, without drawing or proposing on other ranks.
    for rank in 0:tx.ranks-1
        lo, hi = split_loop(length(state.pf), rank, tx.ranks)
        open("bf_transaction_trace.rank$(tx.first_rank+rank).jsonl", "a") do io
            @printf(io, "{\"kind\":%d,\"accept\":%d,\"u\":%.17e,", kind, accepted, draw)
            @printf(io, "\"log_committed\":\"%.17e\",\"log_candidate\":\"%.17e\",",
                    state.logip, proposed_log)
            @printf(io, "\"proposal_recovery\":%d,\"accept_recovery\":%d,\"qp_start\":%d,\"qp_end\":%d",
                    proposal_recovery, accept_recovery, lo, hi)
            for (key, values) in (("ele_idx", state.sites), ("candidate_ele_idx", tx.candidate),
                                  ("count", state.counts), ("bf_count", state.bf_counts))
                print(io, ",\"", key, "\":[")
                join(io, values, ',')
                print(io, ']')
            end
            print(io, ",\"pf\":")
            bf_trace_values(io, view(state.pf, lo+1:hi))
            print(io, ",\"inverse\":")
            bf_trace_values(io, view(state.inv, :, :, lo+1:hi))
            print(io, ",\"slater\":")
            bf_trace_values(io, state.slater)
            println(io, "}")
        end
    end
end

function bf_consume!(tx, stage)
    stage in tx.pending || return false
    delete!(tx.pending, stage)
    return true
end

function bf_recover_pf!(tx, mask, stage)
    bf_consume!(tx, "full_pf") && bf_recovery_error("$stage full Pfaffian")
    return bf_transaction_state!(tx.ref, mask, tx.candidate; inverse=false)
end

function bf_recover_inverse!(tx, mask, stage)
    bf_consume!(tx, "full_inverse") && bf_recovery_error("$stage full inverse")
    state = bf_transaction_state!(tx.ref, mask, tx.candidate)
    state.regular || bf_recovery_error("$stage full inverse")
    return state
end

function bf_transaction_decide!(tx, proposed, hop, draw, estimate, provisional)
    bf_consume!(tx, "proposal_negative") &&
        error("Error: BackFlow invalid numerical arguments at proposal.")
    old = tx.current
    retry = bf_consume!(tx, "proposal") | bf_consume!(tx, "proposal_nan")
    if retry
        tx.proposals += 1
        trial = bf_recover_pf!(tx, proposed, "proposal")
        estimate = trial.logip + trial.projection
    else
        trial = bf_transaction_state!(tx.ref, proposed, tx.candidate;
                                      inverse=false, canonical=tx.canonical)
    end
    decide(x) = log(draw) < 2*(x.logip + x.projection - (old.logip + old.projection))
    accept = retry ? decide(trial) : provisional
    # Model a bad finite proposal that would have caused an acceptance.
    # Recovery below must undo it without advancing the RNG.
    forced = !accept && isfinite(estimate) && bf_consume!(tx, "accept_reject")
    recovered = false
    if accept || forced
        if tx.trace
            for (q, pf) in enumerate(trial.pf)
                iszero(pf) && @printf(stderr, "BackFlow zero QP proposal: qp=%d projected_log=%.17e accept=1\n",
                                      q-1, trial.logip)
            end
        end
        prepared = bf_transaction_state!(tx.ref, proposed, tx.candidate)
        recovered = forced | !prepared.regular | bf_consume!(tx, "accept_lu") |
                    bf_consume!(tx, "accept_inverse") | bf_consume!(tx, "accept_pf")
        if recovered
            tx.accepts += 1
            trial = bf_recover_pf!(tx, proposed, "accept")
            accept = decide(trial)
            accept && (prepared = bf_recover_inverse!(tx, proposed, "accept"))
        end
        accept = accept && decide(prepared)
        if accept
            tx.current = prepared
            tx.since_refresh += 1
            estimate = prepared.logip + prepared.projection
        end
    end
    log_candidate = accept ? tx.current.logip : trial.logip
    bf_trace!(tx, hop ? 0 : 2, accept, draw, log_candidate, retry, recovered)
    if tx.since_refresh > tx.ref.data.modpara.nsite
        if bf_consume!(tx, "periodic")
            tx.periodic += 1
            tx.current = bf_recover_inverse!(tx, proposed, "periodic")
        end
        tx.since_refresh = 0
    end
    return estimate, accept
end

function bf_recovery_report(tx, zeros, recoveries)
    proposal, accept, periodic = tx === nothing ? (0,0,0) : (tx.proposals, tx.accepts, tx.periodic)
    println(stderr, "BackFlow recovery: proposal=$proposal accept=$(accept+recoveries) ",
            "periodic=$periodic zero=$zeros")
end
