# General BackFlow diagnostics use the dimensions of the active update.
# With a short affected list the allocation can be much larger than the
# scratch space required by this move.
function bf_valid_columns(n, nq, affected, columns)
    k = length(affected)
    0 < k < n && nq > 0 || return false
    size(columns, 1) == n && size(columns, 2) >= k && size(columns, 3) == nq || return false
    for j in 1:k
        r = affected[j]
        1 <= r <= n || return false
        for i in 1:j-1
            r != affected[i] || return false
        end
    end
    return true
end

function bf_valid_pf_workspace(u, candidate, inverse, update, factor, pivots)
    n, k, nq = length(u.labels), length(u.affected), length(u.pf)
    return length(candidate) == nq && !Base.mightalias(candidate, u.pf) &&
        size(inverse) == (n, n, nq) && !Base.mightalias(inverse, update) &&
        size(update, 1) == n && size(update, 2) >= 2k && size(update, 3) == nq &&
        !Base.mightalias(update, u.columns) && size(factor, 1) >= 2k &&
        size(factor, 2) >= 2k && length(pivots) >= 2k &&
        size(u.small, 1) >= 2k && size(u.small, 2) >= 2k && size(u.small, 3) == nq &&
        !Base.mightalias(factor, u.small)
end

function bf_check_pf_arguments!(check, u)
    n, k, nq = length(u.labels), length(u.affected), length(u.pf)
    bf_valid_columns(n, nq, u.affected, u.columns) ||
        error("Invalid BackFlow FSZ affected labels or candidate columns")
    if check.options.pf_arguments
        bf_valid_pf_workspace(u, u.candidate, u.inverse, u.update, u.factor, u.pivots) ||
            error("Invalid BackFlow FSZ Pfaffian workspace")
    end
    check.probed_pf && return
    for invalid in (Int[], [0], [n+1], [1,1], collect(1:n))
        bf_valid_columns(n, nq, invalid, u.columns) &&
            error("BackFlow FSZ accepted invalid affected labels")
    end
    if check.options.column_arguments
        bf_valid_columns(n, nq, u.affected, view(u.columns, 1:n-1, :, :)) &&
            error("BackFlow FSZ accepted a short candidate column")
        bf_valid_columns(n, nq, u.affected, view(u.columns, :, 1:k-1, :)) &&
            error("BackFlow FSZ accepted too few candidate columns")
    end
    if check.options.pf_arguments
        valid(c=u.candidate, b=u.inverse, w=u.update, f=u.factor, p=u.pivots) =
            bf_valid_pf_workspace(u, c, b, w, f, p)
        (valid(u.pf) || valid(u.candidate, view(u.inverse, :, 1:n-1, :)) ||
         valid(u.candidate, u.inverse, view(u.update, :, 1:2k-1, :)) ||
         valid(u.candidate, u.inverse, u.update, view(u.factor, 1:2k-1, :)) ||
         valid(u.candidate, u.inverse, u.update, u.factor, view(u.pivots, 1:2k-1))) &&
            error("BackFlow FSZ accepted an aliased or short Pfaffian workspace")
    end
    check.probed_pf = true
    return nothing
end

function bf_valid_inv_workspace(u, inverse, candidate, work)
    n, k = length(u.labels), length(u.affected)
    return size(inverse) == (n, n, length(u.pf)) && size(candidate) == (n, n) &&
        size(work, 1) == n && size(work, 2) >= 2k &&
        !Base.mightalias(inverse, candidate) && !Base.mightalias(inverse, work) &&
        !Base.mightalias(candidate, work) && !Base.mightalias(work, u.columns)
end

function bf_check_inv_arguments!(check, u)
    n, k, nq = length(u.labels), length(u.affected), length(u.pf)
    bf_valid_columns(n, nq, u.affected, u.columns) &&
        bf_valid_inv_workspace(u, u.inverse, u.original, u.work) ||
        error("Invalid BackFlow FSZ inverse workspace")
    check.probed_inverse && return
    (bf_valid_inv_workspace(u, u.inverse, view(u.inverse, :, :, 1), u.work) ||
     bf_valid_inv_workspace(u, u.inverse, u.original, view(u.work, :, 1:2k-1)) ||
     bf_valid_inv_workspace(u, view(u.inverse, 1:n-1, :, :), u.original, u.work)) &&
        error("BackFlow FSZ accepted an aliased or short inverse workspace")
    check.probed_inverse = true
    return nothing
end

# Poison the ambient arrays during a replay from explicit inputs. Restore
# them even when a check fails. Only the ordinary call commits a result.
function bf_explicit_pf!(u, cache, parity)
    pf, inverse = copy(u.pf), copy(u.inverse)
    trial = try
        u.pf[1] = u.inverse[1] = complex(NaN, NaN)
        bf_try_pf!(u, cache, parity, pf, inverse)
    finally
        u.pf[1], u.inverse[1] = pf[1], inverse[1]
    end
    candidate = copy(u.candidate)
    value = bf_try_pf!(u, cache, parity)
    isequal(trial, value) && (value === nothing || isequal(candidate, u.candidate)) ||
        error("BackFlow FSZ explicit Pfaffian state mismatch")
    return value
end

function bf_explicit_inverse!(u, q, profile=nothing)
    m = 2length(u.affected)
    small = view(u.small, 1:m, 1:m, q)
    before = copy(small)
    B = view(u.inverse, :, :, q)
    trial = copy(B)
    saved = B[1]
    status = try
        B[1] = complex(NaN, NaN)
        bf_commit_component!(u, q, trial)
    finally
        B[1] = saved
        copyto!(small, before)
    end
    ok = bf_commit_component!(u, q, B, profile)
    status == ok && (!ok || isequal(trial, B)) ||
        error("BackFlow FSZ explicit inverse state mismatch at qp=$(q-1)")
    return ok
end

# Optimized two-body probes have a column buffer and must leave the full
# Slater workspace alone. Use a NaN sentinel so that an accidental rebuild
# of an identical matrix is caught as well.
function bf_check_column_buffer!(f, check, cache)
    old = check.old_slater
    slater = view(cache.slater, eachindex(old))
    copyto!(old, slater)
    poison = complex(NaN, NaN)
    fill!(slater, poison)
    try
        result = f()
        all(isequal(poison), slater) ||
            error("BackFlow FSZ two-body update overwrote the full Slater workspace")
        return result
    finally
        copyto!(slater, old)
    end
end

function bf_multi_coverage(affected, moved, n)
    return length(moved) == 2 && moved[1] != moved[2] &&
        all(r -> 1 <= r <= n, affected) && issorted(affected) && allunique(affected) &&
        all(r -> r in affected, moved)
end

# Check both insertion orders against the full occupied block. A trial
# can select every row, even when the ordinary low-rank buffers are small.
function bf_check_multi_move!(check, u, current, proposed, L)
    n, nq = length(u.labels), length(u.pf)
    moved = findall(r -> u.trial[r] != u.labels[r], eachindex(u.labels))
    bf_multi_coverage(u.affected, moved, n) || error("BackFlow FSZ incomplete multi-move coverage")
    cfg = gc_config!(check, proposed)
    bf_slater!(check, cfg, n, L)
    k = length(u.affected)
    scratch = (; backflow=BackflowBasis(check.data), config=cfg, anti=false)
    for order in (u.affected, reverse(u.affected))
        columns = zeros(ComplexF64, n, k, nq)
        probe = (; trial=u.trial, pf=u.pf, positions=zeros(Int, 2L), affected=order, columns)
        bf_trial_columns!(probe, scratch, L)
        for q in 1:nq, (j, r) in enumerate(order), i in 1:n
            full = gc_slater(check, q, u.trial[r], u.trial[i])
            columns[i,j,q] == full || error("BackFlow FSZ multi-move column mismatch")
        end
    end
    # Rebuild the base as well to catch omitted neighbors, independently
    # of the endpoint selector used to produce the candidate list.
    before = copy(check.slater)
    bf_slater!(check, gc_config!(check, current), n, L)
    stationary = setdiff(1:n, u.affected)
    for q in 1:nq, r in stationary, i in stationary
        a, b = u.trial[r], u.trial[i]
        gc_slater(check, q, a, b) == before[((q-1)*2L+a)*2L+b+1] ||
            error("BackFlow FSZ multi-move omitted a changed pair")
    end
    check.probed_multi = true
    return nothing
end
