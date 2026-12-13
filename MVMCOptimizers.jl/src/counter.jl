"""
    reduce_counter!(state)
    reduce_counter!(ctx, state; weighted=false)

Sum sampler statistics across independent chains. Serial runs keep local counts.
"""
reduce_counter!(::VMCOptimizationState) = nothing

function reduce_counter!(
    ctx::ParallelContext,
    state::VMCOptimizationState;
    weighted = false,
)
    reduce_counter!(ctx, state.electron_config.counter; weighted)
    return nothing
end

# C vmcclock.c OutputTime uses the run's starting index even for later bins.
function output_time!(data, state, step, output_dir)
    p = data.modpara
    head = isempty(p.c_data_file_head) ? "zvo" : p.c_data_file_head
    filename = @sprintf("%s_time_%03d.dat", head, p.n_data_idx_start)
    weighted = data.update_weights !== nothing
    open(_output_path(filename, output_dir), step == 0 ? "w" : "a") do io
        @printf(io, "%05d  ", step)
        if step == 0
            print(io, "acc_hop acc_ex  acc_lsf n_hop    n_ex      n_lsf   ")
            weighted && print(io, "acc_psf n_psf   ")
        else
            c = state.electron_config.counter
            rate(i) = iszero(c[i]) ? 0.0 : c[i+1] / c[i]
            @printf(
                io,
                "%.5f %.5f %.5f %-8d %-8d  %-8d",
                rate(1),
                rate(3),
                rate(5),
                c[1],
                c[3],
                c[5]
            )
            weighted && @printf(io, " %.5f %-8d", rate(7), c[7])
        end
        println(io, ": ", Libc.strftime("%a %b %e %H:%M:%S %Y", time()))
    end
    return nothing
end
