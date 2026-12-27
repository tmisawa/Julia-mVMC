# C mVMC 1.5.0 vmccal*.c and backflow_vmc.c. Paths are relative to the
# working directory and each bin replaces the previous bin's diagnostic.
function lanczos_oracle_path(data, ctx)
    value = get(ENV, "MVMC_LANCZOS_ORACLE_DUMP", "")
    value in ("", "0") && return nothing
    if value == "1"
        fsz = data.i_flg_orbital_general != 0
        kind = isempty(data.bf_params) ? (fsz ? "fsz" : "nonfsz") : (fsz ? "bf_fsz" : "bf")
        value = "lanczos_oracle_$(kind).dat"
    end
    return ctx.size0 > 1 ? @sprintf("%s.rank%04d", value, ctx.rank0) : value
end

# Validate local support moments after all workers finish and before
# gathering. Stop the optional diagnostic immediately before an invalid row.
# Unowned and rejected samples have zero weight. The canonical sampler keeps
# bit masks instead of the ordinary sampler's flat occupation array.
function dump_lanczos_oracle!(data, state, ctx, sampling, sequence=nothing)
    path = lanczos_oracle_path(data, ctx)
    failure = nothing
    try
        if path === nothing
            rows = reshape(state.phys_quantities.lanczos_samples, 4, :)
            for i in axes(rows, 2)
                lanczos_support_terms(rows, i, data.modpara.lanczos_step)
            end
        else
            write_lanczos_oracle(path, data, state, sampling, sequence)
        end
    catch err
        failure = err
    end
    # A rank-local file error must stop every chain before weight averaging.
    if allreduce_max_scalar(ctx, Int(failure !== nothing)) != 0
        failure === nothing && error("Lanczos sample validation or oracle write failed on another rank")
        throw(failure)
    end
end

function write_lanczos_oracle(path, data, state, sampling, sequence)
    ncodeunits(path) < 1024 || throw(ArgumentError("Lanczos oracle path too long"))
    rows = reshape(state.phys_quantities.lanczos_samples, 4, :)
    n = 2 * data.modpara.nsite
    second = data.modpara.lanczos_step == 2
    occ = state.electron_config.ele_num
    open(path, "w") do io
        for i in axes(rows, 2)
            lanczos_support_terms(rows, i, data.modpara.lanczos_step)
            w = real(rows[1, i])
            w > 0 || continue
            print(io, "sample ", i - 1, " occ")
            for j in 1:n
                bit = sequence === nothing ? occ[(i - 1) * n + j] : Int((first(sequence[i]) >> (j - 1)) & 1)
                print(io, " ", bit)
            end
            h1, h2, h3 = rows[2, i], rows[3, i], rows[4, i]
            print(io, second ? " ls2power" : " lslq")
            values = second ? (one(h1), h1, h2, h3) : (one(h1), h1, h1, h2)
            for z in values
                @printf(io, " %.17e %.17e", real(z), imag(z))
            end
            if sampling isa NearZeroGuide
                ratio, floored = sampling.oracle[i]
                @printf(io, " guide %.17e %.17e %d", w, ratio, floored)
            end
            println(io)
        end
    end
end
