# vmccal_fsz.c and backflow_vmc.c account for first-step failures before
# averaging either the Green functions or the Lanczos moments. The test
# budget belongs to a process for the whole calculation, across all bins.
mutable struct LanczosRejections
    remaining::Int
    sample::Int
    audit_projection::Bool
    rank::Int
    label::String
    warnings::Int
end

function lanczos_test_integer(name, message=nothing)
    value = get(ENV, name, "")
    isempty(value) && return -1
    # strtol accepts leading space and a sign, but the C reader requires
    # the end pointer to be exactly at the terminator.
    n = occursin(r"\A[ \t\r\n\v\f]*[+-]?[0-9]+\z", value) ?
        tryparse(Clong, value; base=10) : nothing
    if n === nothing || n < 0
        message === nothing && return -1
        throw(ArgumentError("$name $message"))
    end
    return Int(n)
end

function lanczos_rejections(cache, ctx)
    cache.data.modpara.lanczos_mode == 1 || return nothing
    cache.anti && cache.backflow === nothing && return nothing
    sample = lanczos_test_integer("MVMC_LANCZOS_TEST_NONFINITE_SAMPLE",
                                  "must be a non-negative integer")
    name = "MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK"
    message = "must identify a parent communicator rank"
    rank = lanczos_test_integer(name, message)
    rank < ctx.size0 || throw(ArgumentError("$name $message"))
    rank < 0 || rank == ctx.rank0 || (sample = -1)
    remaining = max(0, lanczos_test_integer("MVMC_LANCZOS_TEST_REBUILD_FAILURES"))
    flag = get(ENV, "MVMC_LANCZOS_TEST_PROJECTION_BRANCH_AUDIT", "")
    label = cache.anti ? "BackFlow" : cache.backflow === nothing ? "FSZ" : "BF-FSZ"
    return LanczosRejections(remaining, sample, !isempty(flag) && first(flag) != '0',
                             ctx.rank1, label, 0)
end

function lanczos_rebuild_failure!(control, cache, tables, mask)
    control.remaining > 0 || control.audit_projection || return false
    ip, proj = gc_amplitude!(cache, mask)
    d = cache.data
    # The canonical antiparallel path always rebuilds an allowed outer
    # hop. The other paths apply the cutoff to the *unprojected* ratio.
    canonical = cache.anti && cache.backflow !== nothing && cache.backflow.updates === nothing
    for t in d.transfer_terms
        ops = gc_pair(d.modpara.nsite, t.site1, t.spin1, t.site2, t.spin2)
        next, sign = fock_apply(mask, ops)
        next == mask && continue
        candidate, projection = gc_amplitude!(cache, next)
        bare = candidate/ip
        rebuild = canonical || abs(bare) > 1e-12
        if control.audit_projection && !rebuild
            # A large projection can enhance a tiny bare amplitude. Check
            # that the division-free evaluator kept that contribution.
            expected = sign*conj(bare)*exp(projection-proj)
            if abs(expected) > 1e-12
                actual = sign*fock_power!(cache, tables, next, 0)/fock_power!(cache, tables, mask, 0)
                isapprox(actual, expected; rtol=1e-10, atol=1e-14) ||
                    error("Lanczos projection branch changed the outer hop")
            end
        end
        if rebuild && control.remaining > 0
            control.remaining -= 1
            return true
        end
    end
    return false
end

# First-step FSZ and BackFlow admit only diagonal and transfer terms.
# Normalize each outer hop before multiplying by its transfer. Forming
# H²ψ first can overflow solely because of the wavefunction scale. Divide
# by the starting amplitude so nodes at intermediate masks remain valid.
function lanczos_local_h2!(local_values, cache, tables, mask, psi, h1)
    profile = bf_c2_profile(cache)
    if profile !== nothing && profile.census !== nothing
        return lanczos_h2_sum!(cache, tables, mask, psi, h1, profile)
    end
    return get!(local_values, mask) do
        lanczos_h2_sum!(cache, tables, mask, psi, h1, nothing)
    end
end

function lanczos_h2_sum!(cache, tables, mask, psi, h1, profile)
    d = cache.data
    value = _lanczos_hamiltonian0(d, gc_config!(cache, mask))*h1
    for t in d.transfer_terms
        ops = gc_pair(d.modpara.nsite, t.site1, t.spin1, t.site2, t.spin2)
        if profile !== nothing
            # The C census also covers each Hamiltonian invocation at a
            # rebuilt outer hop. Evaluate Hψ afresh on that branch while
            # retaining the division-free expression at intermediate nodes.
            next, _ = fock_apply(mask, ops)
            if next != mask && abs(first(gc_amplitude!(cache, next)) /
                                   first(gc_amplitude!(cache, mask))) > 1e-12
                delete!(tables[2], next)
                bf_c2_begin!(profile, 2)
            end
        end
        outer = power_transition(cache, tables, mask, 2, ops)/psi
        value -= t.value*outer
    end
    return value
end

function lanczos_reject!(control, drift, cache, mask, i, weight, h1, kind)
    if kind > 0 && control.warnings < 3
        cause = kind == 1 ? "numerical candidate rebuild" : "non-finite local vector"
        println(stderr, "warning: $(control.label) Lanczos rejected $cause rank:$(control.rank) sample:$(i-1).")
        control.warnings += 1
    end
    drift === nothing && return
    if kind == 0
        drift.events[11] += 1
        action = "skip-energy"
    else
        drift.lanczos_rejects[kind] += 1
        action = kind == 1 ? "skip-lanczos-rebuild" : "skip-lanczos-nonfinite"
    end
    ip, proj = gc_amplitude!(cache, mask)
    repair_event!(drift, "measure", -1, 0,
                  (log(abs(ip)), proj, drift.stored[i], weight, real(h1), i-1),
                  kind == 0 ? 2 : kind, action)
end

function check_backflow_rejections(checked, rejected, report, label="BackFlow")
    checked > 0 || error("$label Lanczos checked zero samples")
    100rejected <= checked ||
        error("$label Lanczos rejected $rejected/$checked samples (>1%)")
    if report && rejected > 0
        @warn "$label Lanczos rejected $rejected/$checked samples"
    end
end
