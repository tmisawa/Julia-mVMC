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
