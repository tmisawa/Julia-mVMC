"""
MVMCOptimizers.jl

A Julia package for VMC parameter optimization using Stochastic Reconfiguration method.
"""

module MVMCOptimizers


using LinearAlgebra
using LinearAlgebra.LAPACK: potrf!, potrs!

using Printf
using Random

using SFMT

using LoopVectorization: @turbo

# Import ExpertModeData and update_qp_weight! from MVMCExpertModeParsers
using MVMCExpertModeParsers: MVMCExpertModeParsers
using MVMCExpertModeParsers: ExpertModeData
using MVMCExpertModeParsers: ModParaParameters
using MVMCExpertModeParsers: init_qp_weight!
using MVMCExpertModeParsers: initialize_parameters!, init_parameter!, read_input_parameters!
# sync_modified_parameter! is defined in parameter_sync.jl

# PfaPack computes the Pfaffian from the skew factorization.
# calculate_m_all_* and PfaPackWorkspace are defined locally (GPL-bound helpers)
# in workspace.jl and calculate_m_all.jl, included below.
using PfaPack: utu2pfa

# C-compatible lightweight timer (CTimer). No dependencies beyond Base/Printf;
# included first so later files (vmc_para_opt.jl, etc.) can reference it.
include("backflow_profile.jl")
include("c_timer.jl")

# MPI infrastructure for v0.4 (ParallelContext, split_loop, communication
# wrappers, seed resolution). Serial runs never touch MPI APIs.
include("parallel.jl")

# Thread-local Pfaffian workspaces (GPL helpers, formerly in MVMCPfaPack).
# Must be included before types.jl because some types reference
# ThreadedPfaPackWorkspace.
include("workspace.jl")

# Include type definitions
include("reference_math.jl")
include("rbm_counters.jl")
include("rbm_math.jl")
include("types.jl")
include("gpu.jl")

# Threading helpers for C OpenMP-equivalent inner loops and local accumulation.
include("threading.jl")

# calculate_m_all helpers (GPL helpers, formerly in MVMCPfaPack).
include("calculate_m_all.jl")

# Aliases preserve the historical _pfapack! suffix used by vmc_sampling.jl
# wrappers (same generic name `calculate_m_all_fcmp!` is also overloaded there
# with a (data, state) signature).
const calculate_m_all_fcmp_pfapack! = calculate_m_all_fcmp!
const calculate_m_all_real_pfapack! = calculate_m_all_real!

# Include optimization functions
include("qp_weight_update.jl")
include("slater_update.jl")
include("lanczos_sampling.jl")
include("vmc_sampling.jl")
include("vmc_main_cal.jl")
include("weight_average.jl")
include("counter.jl")
include("stochastic_opt.jl")
include("parameter_sync.jl")
include("data_io.jl")
include("initial_params.jl")
# Runtime compatibility contract: reject unsupported global and entry-point
# ModPara combinations. Must precede the entry points that call it below.
include("unsupported_inputs.jl")
include("vmc_para_opt.jl")
include("grand_canonical.jl")
include("grand_canonical_sr.jl")
include("backflow_pair_factor.jl")
include("backflow.jl")
include("backflow_dumps.jl")
include("backflow_green_dumps.jl")
include("backflow_nbody.jl")
include("backflow_checks.jl")
include("backflow_updates.jl")
include("backflow_dispatch.jl")
include("backflow_sr.jl")
include("backflow_fsz_sr.jl")
include("lanczos_scale.jl")
include("gc_lanczos.jl")
include("gc_refinement.jl")
include("fixed_lanczos.jl")
include("independent_lanczos.jl")
include("lanczos_gevp.jl")
include("stabilized_lanczos.jl")
include("canonical_sampling.jl")
include("vmc_phys_cal.jl")
include("run_para_opt_from_namelist.jl")
include("run_phys_cal_from_namelist.jl")
include("run_mvmc_150.jl")
include("greenr2k.jl")
using .GreenR2K: greenr2k
export greenr2k

# Export main functions
export ParallelContext, serial_context, build_parallel_context, is_output_rank
export bcast!, bcast_scalar, allreduce_sum!, reduce_sum_to_root!, barrier,
       reduce_counter!, abort_parallel, split_loop, split_range, qp_split_range,
       allreduce_sum_scalar, allreduce_max_scalar, resolve_rnd_seed
export count_total_parameters, pack_parameters, unpack_parameters!,
       set_parameter_value!, get_parameter_value
export vmc_para_opt!
export vmc_phys_cal!
export gpu_pfaffians!, gpu_para_opt!, gpu_phys_cal!
export gpu_state, gpu_wavefunctions!
export gpu_sample!
export gpu_observables!
export gpu_observables_workspace
export run_gpu_para_opt_from_namelist, run_gpu_phys_cal_from_namelist
export run_para_opt_from_namelist
export run_phys_cal_from_namelist
export run_mvmc_150
export read_initial_def!
export read_opt_para_file!

include("cli.jl")
include("precompile.jl")

end # module MVMCOptimizers
