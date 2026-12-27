# The ordinary step-two estimator caches H^k ψ without ever dividing by an
# intermediate amplitude. For diagnostics, enumerate the paths explicitly
# and identify the transitions that require the C direct contraction.
Base.@kwdef mutable struct Lanczos2Audit
    guard::Bool
    exchange::Bool
    inject::Bool
    direct::Int = 0
    zero_component::Int = 0
    samples::Int = 0
    zero_overlap::Int = 0
    green2::Int = 0
    green4::Int = 0
    green6::Int = 0
end

function lanczos2_controls(data, ctx, nqp)
    p = data.modpara
    guard = lanczos_check_enabled("MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT")
    step2 = p.vmc_calc_mode == 1 && p.lanczos_mode == 1 && p.lanczos_step == 2
    if guard && !(ctx.size0 == 1 && step2 && nqp > 1)
        error("Lanczos2 calHCA guard audit requires single-rank step=2 physical calculation with NQPFull>1.")
    end
    step2 || return nothing
    exchange = p.nex_update_path == 2 && lanczos_check_enabled("MVMC_LANCZOS2_HEISENBERG_AUDIT")
    if exchange && !(ctx.size0 == 1 && nqp == 1 && !isempty(data.exchange_terms))
        error("Lanczos2 Heisenberg audit requires a single-rank pure-spin Exchange calculation with NQPFull=1.")
    end
    inject = ctx.rank0 == 0 && lanczos_check_enabled("MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE")
    guard || exchange || inject || return nothing
    return Lanczos2Audit(; guard, exchange, inject)
end

# checkGF1/checkGF2 test the unprojected Slater components and the magnitude
# of their weighted sum. A common reordering sign cancels in this test.
function lanczos2_overlap!(cache, mask, data, state, all_complex)
    cfg = _power_config!(cache, mask, data.modpara.nsite)
    z, pf = _power_overlap!(cfg, data, state, all_complex)
    return z, any(x -> abs(x) <= 1e-12, pf)
end

@inline function lanczos2_move(mask, move)
    src, dst, parity, coefficient = move
    mask & src == src && iszero(mask & dst) || return nothing
    next = iszero(dst) ? mask : xor(mask, src | dst)
    return next, isodd(count_ones(mask & parity)) ? -coefficient : coefficient
end

function lanczos2_guard!(audit, cache, mask, ip, data, state, all_complex)
    function probe(next, count)
        z, node = lanczos2_overlap!(cache, next, data, state, all_complex)
        abs(z/ip) > 1e-12 || return
        audit.direct += count
        node && (audit.zero_component += count)
    end
    for a in cache.moves
        first = lanczos2_move(mask, a)
        first === nothing && continue
        moved = first[1]
        # One outer calHCA each for H² and H³. A pair of transfers
        # reducing to one hop contributes one more in H³.
        moved == mask || probe(moved, 2)
        for b in cache.moves
            second = lanczos2_move(moved, b)
            second === nothing && continue
            count_ones(mask ⊻ second[1]) == 2 && probe(second[1], 1)
        end
    end
end

# Expand each possible placement of the diagonal Hamiltonian among
# exchange operators. An intermediate zero never terminates the path.
function lanczos2_exchange!(audit, cache, mask, ip, psi, powers, data, state, all_complex)
    diagonal(x) = _lanczos_hamiltonian0(data, _power_config!(cache, x, data.modpara.nsite))
    ratio(x) = _power!(cache, x, 0, data, state, all_complex)/psi
    v0 = diagonal(mask)
    f1, f2, f3 = v0, v0*v0, v0*v0*v0
    for a in cache.moves
        first = lanczos2_move(mask, a)
        first === nothing && continue
        ma, ja = first
        z, _ = lanczos2_overlap!(cache, ma, data, state, all_complex)
        abs(z/ip) <= 1e-12 && (audit.zero_overlap += 1)
        va = diagonal(ma)
        ga = ja * ratio(ma)
        f1 += ga
        f2 += (v0 + va)*ga
        f3 += (v0*v0 + v0*va + va*va)*ga
        audit.green2 += 1
        for b in cache.moves
            second = lanczos2_move(ma, b)
            second === nothing && continue
            mb, jb = second
            gb = jb * ja * ratio(mb)
            f2 += gb
            f3 += (v0 + va + diagonal(mb))*gb
            audit.green4 += 1
            for c in cache.moves
                third = lanczos2_move(mb, c)
                third === nothing && continue
                mc, jc = third
                f3 += jc * jb * ja * ratio(mc)
                audit.green6 += 1
            end
        end
    end
    for (k, direct) in enumerate((f1, f2, f3))
        v = powers[k]
        abs(v-direct) <= 2e-10 + 2e-9*max(1.0, abs(v), abs(direct)) ||
            error("Lanczos2 Heisenberg audit failed for power $k, cached=$v direct=$direct")
    end
    audit.samples += 1
end

function lanczos2_report(io, a, all_complex)
    mode = all_complex ? "complex" : "real"
    if a.guard
        a.direct > 0 && a.zero_component > 0 || error(
            "Lanczos2 calHCA guard audit did not exercise a direct multi-QP zero-component branch " *
            "(direct=$(a.direct), zero_component=$(a.zero_component)).")
        println(io, "Lanczos2 calHCA guard audit: $mode direct=$(a.direct) zero_component=$(a.zero_component)")
    end
    if a.exchange
        a.samples > 0 && a.zero_overlap > 0 || error(
            "Lanczos2 Heisenberg audit did not exercise all required paths " *
            "(samples=$(a.samples), zero_overlap=$(a.zero_overlap)).")
        println(io, "Lanczos2 Heisenberg audit: $mode samples=$(a.samples) zero_overlap=$(a.zero_overlap) ",
                "green2=$(a.green2) green4=$(a.green4) green6=$(a.green6)")
    end
end
