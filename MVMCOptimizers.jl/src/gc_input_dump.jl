# Only the group root needs the path. All ranks learn of I/O errors before
# the next collective, even if only the root has the variable set.
function gc_root_output(write_output, ctx, name)
    failure = nothing
    if is_output_rank(ctx)
        path = get(ENV, name, "")
        try
            isempty(path) || write_output(path)
        catch err
            failure = err
        end
    end
    if bcast_scalar(ctx, !isnothing(failure))
        isnothing(failure) && error("$name failed on group rank zero")
        throw(failure)
    end
    return nothing
end

# C vmcmain.c DumpGCInputAudit reads the validated sign tables once on world
# rank zero. In MultiDef mode each group separately owns its spin QP dump.
function gc_input_audit(data, ctx)
    gc_root_output(ctx, "MVMC_GC_INPUT_AUDIT") do path
        ctx.is_mpi && MPI.Comm_rank(MPI.COMM_WORLD) != 0 && return
        write_gc_input_audit(data, path)
    end
end

function write_gc_input_audit(data, path)
    p = data.modpara
    n, m = p.nsite, abs(p.nmp_trans)
    anti = data.i_flg_orbital_general == 0
    idx, signs = data.orbital_idx_matrix, data.orbital_sgn
    # For antiparallel input the two axes refer to opposite spins.
    pairs = ((i, j) for i in axes(idx, 1) for j in (anti ? 1 : i+1):size(idx, 2))
    negative = count(ij -> signs[ij...] < 0, pairs)
    ntrans = sum(k -> count(<(0), data.qp_trans_sgn[k]), 1:m)
    open(path, "w") do io
        anti && println(io, "orbital_mode antiparallel")
        println(io, "ap_flag ", Int(p.nmp_trans < 0))
        println(io, "nsite ", n)
        println(io, "nmptrans ", m)
        println(io, "nslater ", p.n_orbital_idx)
        println(io, "negative_orbital_input_sign_count ", negative)
        println(io, "negative_qptrans_sign_count ", ntrans)
        for (i, j) in pairs
            @printf(io, "ORBITAL %d %d %d %d\n", i-1, j-1 + (anti ? n : 0), idx[i,j], signs[i,j])
        end
        for k in 1:m
            w = data.para_qp_trans[k]
            @printf(io, "TRANSWEIGHT %d %.17e %.17e\n", k-1, real(w), imag(w))
            for i in 1:n
                @printf(io, "TRANS %d %d %d %d\n", k-1, i-1, data.qp_trans[k][i], data.qp_trans_sgn[k][i])
            end
        end
        flush(io)
    end
end

# C qp.c GCTestDumpSpinQP uses the actual binary64 coefficients, after
# InitQPWeight. Hexadecimal output preserves them without decimal rounding.
function gc_spin_qp_dump(data, ctx)
    gc_root_output(ctx, "MVMC_GC_SPIN_QP_DUMP") do path
        g, weights = data.modpara.nsp_gauss_leg, data.qp_weights
        open(path, "w") do io
            println(io, "GC_SPIN_QP_V1 G ", g, " Q ", length(weights.qp_full_weight))
            for (q, w) in enumerate(weights.qp_full_weight)
                s = mod1(q, g)
                @printf(io, "%d %d %a %a %a %a %a\n", q-1, s-1,
                        real(weights.spgl_cos_sin[s]), real(weights.spgl_cos_cos[s]),
                        real(weights.spgl_sin_sin[s]), real(w), imag(w))
            end
            flush(io)
        end
    end
end
