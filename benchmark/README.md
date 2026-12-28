# C mVMC 1.5.0 and Rust comparison

See [timings and reproduction commands](results/mvmc150.md).

## Complete Standard examples from C mVMC 1.5.0

Use a checkout of [v1.5.0](https://github.com/issp-center-dev/mVMC/tree/v1.5.0)
with a serial Release build. From the Julia workspace, run

```sh
export MVMC_150_BIN=/path/to/mVMC/build/src/mVMC/vmc.out
julia -t1 --project=. benchmark/compare_standard_150.jl /path/to/mVMC Hubbard/square
julia -t1 --project=. benchmark/compare_standard_150.jl /path/to/mVMC
```

The first command with Julia runs one example. Omitting the sample names runs
all seven examples under `samples/Standard`, including the 600-step Kagome
and 1,000-step Kitaev calculations. Multiple names can follow the checkout
path. The default executable is `build/src/mVMC/vmc.out` under that checkout.

The script copies each upstream `StdFace.def` to separate temporary directories
and runs the C Standard interface and the native Julia generator and optimizer.
It sets one BLAS and OpenMP thread. Use the default sampler with
`VMC_BLOCK_UPDATE_SIZE` unset. The checks cover every row of `zvo_out`,
`zvo_var`, `zvo_SRinfo` and the final `zqp_opt.dat`. The report counts unequal
numeric fields and gives the maximum absolute difference. Missing rows,
nonfinite values and differences outside `atol=rtol=1e-8` fail the comparison.
Different math libraries or reduction orders can change a later Monte Carlo
decision. The first failing row helps locate where the trajectories diverge.

## Blocked Pfaffian diagnostics

Build mVMC v1.5.0 with MPI, `-DPFAFFIAN_BLOCKED=ON` and
`-DUSE_GEMMT=ON`. Use the same MPI implementation as MPI.jl and matching
BLAS arithmetic. Run from the Julia workspace root.

```sh
julia --project=. benchmark/compare_blocked_150.jl /path/to/blocked/vmc.out
```

The script runs C and Julia in separate temporary directories. It exercises
reweighted diagonal SR-CG at widths 1 and 2 and the ten-site real GeneralRBM
at width 2. A six-site GeneralRBM runs with two MPI ranks sharing one chain
at width 4 and four independent chains (`NSplitSize=1`, `NSRCG=1`) at width 2.
It requires exact numeric equality in every `zvo_SRinfo.dat`
column, including `sDiagMax` and the SR-CG iteration count. Energy, parameter
history and the final parameter file use the Standard comparison tolerances.
The report also counts unequal values within tolerance. The diagnostic check
is sensitive to the BLAS implementation and floating-point reduction order.

For strict MPI comparisons, run each case in a fresh MPI job on both sides.
In long batches in a single process, MPICH 5.0.2 can switch collective
algorithms as its shared memory budget is consumed. On four local ranks
this changed low bits in some observables and parameters. It did not
change any of the reported SR diagnostics.

### Reproduce the C block arithmetic on long runs

For a direct comparison with a serial Release build of mVMC 1.5.0, set
`PFAFFIAN_BLOCKED=ON` and `USE_GEMMT=ON` at build time. The comparison
uses one BLAS and OpenMP thread. Specify the checkout and the block width.

```sh
export MVMC_150_BIN=/path/to/blocked/vmc.out
julia -t1 --project=. benchmark/compare_block_replay_150.jl /path/to/mVMC 4 Spin/Kagome
julia -t1 --project=. benchmark/compare_block_replay_150.jl /path/to/mVMC 2 Hubbard/L128
julia -t1 --project=. benchmark/compare_block_replay_150.jl /path/to/mVMC 4
```

The last command runs all seven Standard examples and five SR steps with
300 samples each on the repository's 128-site Hubbard chain. This is a CPU
comparison. Width 1 is restricted to the chain's one-electron moves.
The script checks every numeric field of the energy, parameter history,
SR diagnostics and final restart file for equality. The reference uses
OpenBLAS with a 64-column SYTRF panel. Other BLAS builds can change the result.

This script uses `MVMCOptimizers.with_c_block_replay` for comparison only.
It retains finite errors in near-singular projections that can change a
Metropolis decision. For production calculations, `VMC_BLOCK_UPDATE_SIZE`
enables the guarded updates described in the [optimization guide](../docs/src/en/optimization.md).

### Check the bundled Expert inputs with both samplers

Use the same serial blocked executable. The command below runs the four
inputs in `examples/inputs` for 7,500 SR steps per sampler at each width.
Append a directory name such as `heisenberg_chain_fsz` to select one input.

```sh
for width in 2 4 20 100; do
    julia -t1 --project=. benchmark/compare_expert_150.jl "$MVMC_150_BIN" "$width"
done
```

Each case gets a fresh C run. Both guarded and replay runs must match
every numeric field, including SR diagnostics and each separate indexed
restart table. The checker also compares the index headers and row counts.
It uses temporary directories and reads `initial.def` when present.

# Inner conversion-copy dispatch

Run the standalone copy timing probe through the workspace project, with native
PfaPack/SFMT libraries already built. It uses existing production copy methods,
preallocated arrays, one warmup per method, and the median of five batches.
Each batch repeats the copy enough times to process at least ten million items
(at least twenty calls for the largest case). The CSV time is nanoseconds per
call; setup and compilation are excluded.

```sh
JULIA_NUM_THREADS=4,0 JULIA_NUM_GC_THREADS=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
UCX_ERROR_SIGNALS=SIGILL,SIGBUS,SIGFPE UCX_MEMTYPE_CACHE=no \
julia +1.13.1 --project=. --startup-file=no benchmark/inner_copy_dispatch.jl
```

Use `2,0` for the two-worker run. The zero interactive pool keeps the driver
and the statically scheduled work in the default compute pool and keeps thread
IDs compatible with the reference's workspace arrays. UCX's signal setting is
needed at process startup with the benchmark machine's MPICH `ch4:ucx` build;
Julia uses SIGSEGV for threaded GC safepoints.

The results in `results/` include the unchanged `8d815db` baseline. The baseline
uses the generic 64-item numerical-kernel gate even for SIMD copies; the patch
uses a copy-specific 65,536-item gate. The generic kernel gate is unchanged.
The source/destination bounds, empty-copy handling, conversion values and
untouched destination tails remain the same. Neither copy consumes randomness.

The source workspace used for these measurements has an isolated, pinned Julia
1.13 lock and system-MPICH preferences supplied by the Rust comparison harness.
Use the same project and providers when reproducing the recorded data. See the
dated report for hardware, BLAS, MPI, full-workload timing scope and validation.

## Remaining runtime gap

`results/runtime_gap_20261010.md` profiles the remaining gap after the copy patch.
It records the exact executed source hashes, prepared inputs, lock, MPI/BLAS
providers, raw repetitions and correctness audit. The benchmark uses an isolated
Julia 1.13.1 project supplied by the Rust comparison harness, not a newly resolved
workspace environment. Keep that lock and system-MPI preferences to reproduce
the numbers. Its prepared namelist contains `NVMCSample=300` for the following
one-process diagnostic; `STEPS=300` controls the SR loop.

```sh
JULIA_NUM_THREADS=1,0 JULIA_NUM_GC_THREADS=1 \
JULIA_MVMC_MPI=1 JULIA_MVMC_INNER_THREADS=1 JULIA_MVMC_PFAPACK_THREADS=0 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
UCX_ERROR_SIGNALS=SIGILL,SIGBUS,SIGFPE UCX_MEMTYPE_CACHE=no \
/opt/mpich/bin/mpiexec -n 1 julia +1.13.1 --project=/path/to/isolated-project \
  --startup-file=no benchmark/runtime_gap_profile.jl \
  /path/to/L32/namelist.def /path/to/profile-output 300
```

This performs a full warmup, a sampled CPU/allocation timing, then a separately
warmed CTimer run. It writes rank-local timing and profile files. Use
`runtime_gap_allocations.jl INPUT OUTPUT` with the same one-process environment
for a separate 20-step allocation-site probe. Neither instrumented probe supplies
the headline medians. `runtime_gap_child.jl WARNTYPE_OUTPUT` measures an isolated
fixed-input child kernel, with preallocated buffers, one warmup and three batches
of 10,000 calls; it does not measure the whole optimizer.

`runtime_gap_prefix.jl PREPARED_INPUT_ROOT OUTPUT_ROOT RANKS` compares 20-step
production outputs and non-consuming SFMT blocks. Its prepared input tree is
`L{16,24,32}-ranks{1,2,4}-threads{4,2,1}/inputs/namelist.def`. Run each matching
MPI/thread layout on the baseline and candidate. Then compare the two output
roots through `uv run --no-project python benchmark/compare_runtime_gap_prefixes.py
BEFORE AFTER SUMMARY_JSON`; the roots contain `ranksN-threadsM/` directories.
The comparison uses the existing abs=rel=1e-11 budget and exact integer RNG blocks.

`runtime_gap_rng_trace.jl` takes the same three arguments. It is a separate,
optional developer audit that forwards the original C SFMT primitives, hashes
their integer words and primitive/seed tags, and records draw counts per rank.
The real2 conversion is checked against C `to_real2` for the consumed word. Its
runtime method instrumentation is excluded from all performance measurements
and does not modify the SFMT library or source. Compare each baseline/candidate
rank's trace text exactly; the published parity JSON retains counts and hashes.
