# Reconstruct the full-row comparisons made by UpdateSlaterElmBF. A row
# can be selected solely because its value at an empty endpoint changed.
# Retain both directions until all comparisons for this move are done.
struct BFRowSelection
    values::Matrix{ComplexF64}
    affected::BitVector
    selected::BitVector
end

BFRowSelection(L) = BFRowSelection(zeros(ComplexF64, L, 2L), falses(L), falses(2L))

@inline function bf_selection_value(b, L, r, j)
    return r <= L ? bf_pair(b, L, r-1, L+j-1, 1) :
        bf_pair(b, L, j-1, r-1, 1; down_first=true)
end

function bf_selection_start!(check, mask, rows=check.selection)
    L = check.data.modpara.nsite
    gc_config!(check, mask)
    bf_complete_rows!(check)
    for r in 1:2L, j in 1:L
        rows.values[j,r] = bf_selection_value(check.backflow, L, r, j)
    end
    return nothing
end

function bf_selection_step!(check, old, new, spin)
    rows = check.selection
    b = check.backflow
    stats = check.rebuild
    L = check.data.modpara.nsite
    cfg = gc_config!(check, new)
    bf_complete_rows!(check)
    bf_selected_rows!(rows, rows.values, b, old, new, spin, cfg.ele_num, stats, check.data.modpara.nelec)
    # The two halves have independent summation orders. Copy the up
    # rows first, then the down rows, exactly as in the sampler.
    for s in 0:1, i in 1:L
        r = i+s*L
        rows.selected[r] || continue
        for j in 1:L
            rows.values[i,j+(1-s)*L] = rows.values[j,r]
        end
    end
    return nothing
end

# A Green probe writes to a separate buffer to retain the base rows.
function bf_selected_rows!(rows, dest, b, old, new, spin, num, stats=nothing, ne=0)
    L = length(rows.affected)
    changed = xor(old, new)
    fill!(rows.affected, false)
    fill!(rows.selected, false)
    for i in 1:L
        fock_occupied(changed, i-1+spin*L) || continue
        for (r, _, _) in b.neighbors[i]
            rows.affected[r+1] = true
        end
    end
    for s in 0:1, i in 1:L
        rows.affected[i] || continue
        r = i+s*L
        changes = 0
        for j in 1:L
            x = bf_selection_value(b, L, r, j)
            changes += x != rows.values[j,r]
            dest[j,r] = x
        end
        changes > 0 || continue
        rows.selected[r] = true
        # The first moved electron is already on the list. An exchange
        # can add the other moved electron through the ordinary row test.
        stats !== nothing && num[r] == 1 || continue
        s == spin && fock_occupied(changed, r-1) && continue
        stats.rows += 1
        stats.partial_rows += changes < ne
    end
    return nothing
end
