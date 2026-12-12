# Cache the common namelist paths without reading inputs, running a chain or
# initializing MPI at build time. Each fresh MPI rank otherwise compiles them.
if ccall(:jl_generating_output, Cint, ()) != 0
    let rng = SFMT.SFMT19937RNG, timer = CTimer{Val{false}}
        opt_args = NamedTuple{(:nsteps, :mode, :output_dir),Tuple{Int,Symbol,String}}
        phys_args = NamedTuple{(:opt_para, :mode, :output_dir),Tuple{String,Symbol,String}}
        precompile(Core.kwcall, (opt_args, typeof(run_para_opt_from_namelist), String))
        precompile(Core.kwcall, (phys_args, typeof(run_phys_cal_from_namelist), String))

        # Timer selection depends on the environment. Inference at the public
        # entry points stops before these calls. Cache the default (timer off).
        opt = NamedTuple{(:rng, :output_dir, :c_timer, :ctx),Tuple{rng,String,timer,ParallelContext}}
        phys = NamedTuple{(:rng, :output_dir, :ctx, :c_timer),Tuple{rng,String,ParallelContext,timer}}
        precompile(Core.kwcall, (opt, typeof(vmc_para_opt!), ExpertModeData))
        precompile(Core.kwcall, (phys, typeof(vmc_phys_cal!), ExpertModeData))

        for kwargs in (NamedTuple{(:ctx,),Tuple{ParallelContext}},
                       NamedTuple{(:ctx, :sampling),Tuple{ParallelContext,Nothing}})
            precompile(Core.kwcall, (kwargs, typeof(vmc_make_sample_real!),
                                     ExpertModeData, VMCOptimizationState, rng, timer))
        end
    end
end
