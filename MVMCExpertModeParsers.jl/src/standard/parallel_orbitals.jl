# Keep the lower of the two directed orbital indices. For equal indices
# the upper-triangle entry is visited first by StdFace. Reversing a pair
# contributes a minus sign in addition to the boundary phase.
function parallel_pair(p, i, j)
    forward, sign = orbital_index(p, i, j)
    backward, inverse_sign = orbital_index(p, j, i)
    return forward <= backward ? (forward, sign) : (backward, -inverse_sign)
end

function write_parallel_orbitals(emit, p, anti_count)
    # Number pairs in order of appearance below the diagonal. The files
    # use the opposite traversal, with i < j and i as the outer index.
    ids = Dict{Int,Int}()
    for j in 1:p.nsite-1, i in 0:j-1
        key, _ = parallel_pair(p, i, j)
        get!(ids, key, length(ids))
    end
    count = length(ids)
    emit("OrbitalParallel", "orbitalidxpara.def") do io
        header(io, "NOrbitalIdx", count, ""; complex_type=p.complex_type)
        for i in 0:p.nsite-1, j in i+1:p.nsite-1
            key, sign = parallel_pair(p, i, j)
            @printf(io, "%5d  %5d  %5d  %5d\n", i, j, ids[key], sign)
        end
        write_flags(io, count)
    end
    emit("OrbitalGeneral", "orbitalidxgen.def") do io
        total = anti_count + 2count
        header(io, "NOrbitalIdx", total, ""; complex_type=p.complex_type)
        for i in 0:p.nsite-1, j in 0:p.nsite-1
            id, sign = orbital_index(p, i, j)
            @printf(io, "%5d  0  %5d  1  %5d  %5d\n", i, j, id, sign)
        end
        for i in 0:p.nsite-1, j in i+1:p.nsite-1
            key, sign = parallel_pair(p, i, j)
            for spin in 0:1
                id = anti_count + spin * count + ids[key]
                @printf(io, "%5d  %d  %5d  %d  %5d  %5d\n", i, spin, j, spin, id, sign)
            end
        end
        write_flags(io, total)
    end
end
