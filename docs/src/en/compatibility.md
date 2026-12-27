# Compatibility and Verification

[日本語](../ja/compatibility.md)

Julia-mVMC treats C-mVMC compatibility as the default correctness target.

## Function correspondence

| C function | Julia function | Status |
|------------|----------------|--------|
| `VMCParaOpt` | `vmc_para_opt!` | verified |
| `VMCPhysCal` | `vmc_phys_cal!` | verified for supported paths |
| `VMCMainCal` | `vmc_main_cal!` | verified |
| `VMCMainCal_fsz` | `vmc_main_cal_fsz!` | verified |
| `VMCMakeSample` | `vmc_make_sample!` | verified |
| `InitParameter` | `init_parameter!` | verified |
| `ReadInitParameter` | `read_initial_def!` | verified |
| `ReadInputParameters` | `read_input_parameters!` | parser verified; block consumption depends on feature |
| `CalculateGreenFunc` | `calculate_green_func!` | verified for supported direct/factored paths |

## Public test gates

Run from the repository root:

```bash
julia --project=@. test/integration/runtests.jl
julia --project=@. test/integration/ctest_equivalent.jl
julia --project=@. test/integration/phys_cal_equivalent.jl
julia --project=@. test/integration/lanczos_equivalent.jl
```

MPI smoke tests:

```bash
OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=@. test/mpi/run_mpi_smoke.jl
```

## Reference provenance

Committed reference fixtures live under `test/integration/reference/`. They
record the C commit, build flags, and regeneration commands in metadata files
where applicable. Normal CI does not require a local C-mVMC build.

## C reference version

C mVMC 1.5.0 (`fbe4d1da`) is partially supported. Native CPU additions include
NBodyG including spin flips with general orbitals, complex NBodyInterAll without Lanczos, InUpdateWeight,
OutputDir, single-sample restart triplets and the Power-Lanczos support test.
Second-step Power-Lanczos uses `NLanczosMode=1` and `NLanczosStep=2` on
supported electron or pure spin models. Grand-canonical measurements and direct SR
optimization support complex general and antiparallel pairing.
Grand-canonical spin projection uses the system trigonometric functions on
glibc Linux and rounds to 53 bits with MPFR elsewhere. Small differences
between math libraries can change the sampled path near a cancellation.
For ordinary grand-canonical measurements and direct SR, the sampler updates
each projected Pfaffian and inverse after accepted hops and pair moves.
It recomputes singular components directly. With `reweight 1`, a fresh
factorization in the sampled particle order provides the measurement weight.
For up to eight sites, runs without reweighting or simultaneous spin and
momentum projection reuse amplitudes by occupation. Checking updates or
splitting multiple projection components across MPI ranks disables this cache.

Set `MVMC_GC_B0_STATS=1` for move counts from the C testing build.
The leader of each sampling chain appends to `gc-b0-stats.rankN` in the
working directory, where `N` is the world rank. Generations start at zero.
Each generation separates warmup from measurement and reports selections,
valid proposals, self-loops, acceptances and rejections. For spin bridges
the report also counts the projection components at proposed endpoints
and the accepted endpoint rebuilds. The periodic refresh count carries
over from warmup into sampling. The six standard rows cover hops, addition
and removal of two or four particles, and global redraws. For finite-spin
projection Julia includes a separate `swap` row for spin exchanges.

To test error propagation in grand canonical measurements and SR, use
`MVMC_GC_FAULT_MEASURE=zero_ip:3` or
`MVMC_GC_FAULT_MEASURE=rebuild_nonfinite:3:rank=1`. The sample number
and optional world rank start at zero. The selected chain keeps its visits
in order, so the test also reaches repeated occupations. The first setting
injects a zero amplitude. The second triggers a matrix rebuild error or
a nonfinite amplitude for the vacuum. The failure stops all ranks.

For parallel grand-canonical measurements, run Julia with multiple threads
(e.g. `-t4`) and set `JULIA_MVMC_INNER_THREADS=1`. A static team on each
rank shares the Slater table and the inverses of the sampled state. Each
worker keeps its own scratch space. The team evaluates one-body, two-body, N-body and anomalous Green
functions. In SR it computes independent Pfaffian minors when an inverse
is unavailable. The gradient sum retains its serial order. Worker-local caches can change
rounding in Green functions. Parallel speedups depend on the number of terms.
Set `MVMC_GC_OMP_AUDIT=1` to print the team size, active workers and work
count per rank in the C test format. The `green` count covers one-body,
two-body and anomalous entries. Repeated occupations can share measurements.
The `cofactor` count covers minors for components with four or more electrons.
Both rows report zero for a path with no work.

Set `MVMC_GC_DEBUG_REBUILD_INTERVAL=N` (1 to 1,000,000,000) to compare
the updated Pfaffians and inverses with a fresh factorization every N
accepted moves, excluding spin bridges. The run stops if an entry differs
by more than `1e-8 * max(1, abs(rebuilt))`. The `GC component stats` line
on standard output sums counters over the job. Counts can differ from C
with cached occupations, repeated measurements or different MPI reduction
orders near a zero of the projected amplitude.

For more than eight sites, Green functions reuse the inverse for the
current occupation. One-body moves and pair creation or annihilation use
the sampler's ratios. Simultaneous hops factor a small skew matrix built
from the changed columns. The trial leaves the sampled state unchanged.
Strong cancellation between projections triggers a full evaluation.
If the input translation weights sum to exactly zero, the grand-canonical
projection excludes vacuum and full filling. With spin projection and an
antisymmetric pair matrix, the electron count must satisfy `N/2-S` even.
This also applies to the initial state of stabilized Power-Lanczos.
BackFlow supports measurements, direct SR and first-step Power-Lanczos on fixed-number electron models. Antiparallel pairing supports t-J and doublon-only sampling on paths 4 through 6.
Use `NLanczosEstimatorMode=1` for stabilized fixed-number Power-Lanczos. The first step also supports grand-canonical sampling or a real independent operator.
The stabilized estimator uses log magnitudes for guide weights, basis
normalization, moment products and final sampling. This also covers Pfaffian
pivot products, the projected sum and each application of the Hamiltonian,
including the independent operator. Individual matrix entries and elimination
steps must still fit in double precision. The moment matrices use compensated
summation within each block. For the autocorrelation time, mVMC 1.5.0 centers
the real energies using a serial sum. A zero centered variance gives
`tau_int = 0.5`, but roundoff can produce a much larger result even for
identical energies. In that case the effective sample count is unreliable.
Use at least eight samples per chain. The pooled sample count must allow
4–16 equal blocks with at least two samples each. This partition must also
be possible within each chain unless an independent operator is used.
The solver checks the moment matrices and eigenpair for both the full
estimate and each jackknife replicate. A small sample can satisfy the
block requirements and still fail if forward and reverse Hamiltonian
estimates disagree too strongly.

The grand-canonical final chain checks roundoff bounds on both the wave
function and the local energy. It retries an unresolved starting point up
to 1,024 draws. During sampling, a zero or unresolved proposal amplitude,
or an unresolved local energy, triggers exact rational and MPFR evaluation
in Julia with the same proposal and uniform draw. Equal-exponent rejection
and exact nodes can be resolved without MPFR. The precision limit is 4,096
bits. A failed decision stops the calculation.

`GC Lanczos bootstrap` reports the starting attempts and retry reasons
across chains. Each chain using refinement prints `GC Lanczos refinement`
with its calls, accepted moves, exact nodes and highest precision in bits.
`GC Lanczos energy check` compares the coefficient estimate with the final
sampled energy. Different math libraries or eigensolvers can change the last
bits and the refinement decisions near cancellation. The integration tests
can compare with an external C build configured with
`-DMVMC_GC_REFINEMENT=ON` through `MVMC_150_REFINED_BIN`.

For the grand-canonical first-step estimator, a nonempty
`MVMC_GC_LANCZOS_TEST_SUMMARY` writes one `GC_LANCZOS_SUMMARY v1` record per
successful bin. It contains both frozen physical coefficients, their energy,
the bootstrap counts for up to 16 chains and the final particle histogram
over all chains. The following `MVMC_GC_LANCZOS_TEST_FAULT` values reproduce
the controls in the C testing build. The root selects the setting for all ranks.

- `bootstrap_numeric` retries the first candidate. `bootstrap_exhausted`
  rejects all 1,024 starting candidates per chain.
- `final_numeric` fails on the first final sampling step. `refine_final`
  uses exact refinement on the first 128 such steps for finite spin.
- `allocation:rank=1` and `nonfinite:rank=1` exercise collective failures on
  jobs with at least two ranks. The latter targets the chain containing rank 1.

Set `MVMC_GC_B0_LANCZOS_TRACE=1` to record the particle count at each
pilot, coefficient and final sample. Each chain leader writes
`gc-b0-lanczos.chainN` in the working directory, replacing it at the
first sample of each bin. The trace lists elapsed times and counts of
draws, changed proposals, acceptances and accepted changes for each
stage and move type. At finite spin it also records the final
configuration, accepted generation, local energy, three Krylov amplitudes
and the amplitudes of the final state and its Hamiltonian image.
The snapshot identifier checks consistency within a run. It can differ
from the C identifier, which includes private solver data. An `END 0`
record marks successful sampling.

For Standard mode, `tool/vmc.jl -s` checks `MVMC_150_DRY_BIN` and then
`vmcdry.out` on PATH. If neither is available, Julia can generate inputs
for Hubbard, spin and Kondo models on supported lattices.
See [Input files](input_files.md).

The previous regression baseline is mVMC 1.4.0 (`v1.4.0`, `e83aa6cb`; nested StdFace `6fa4ef1f`,
BLIS `a32257ee`, PFAPACK `ebaa11b7`, the same pins as 1.3.0). C-native fixtures
were re-verified or regenerated against it; see
`test/integration/reference/README.md` and the fixture READMEs under
`MVMCOptimizers.jl/test_unit/fixtures/`. Adopted 1.4.0 contracts:

- SR-CG returns the C status: the iteration count on convergence, `-(iter+1)` on
  the breakdown guards (non-finite `delta`, `d.q`, `alpha`, `beta`; `|d.q|` or the
  old `|delta|` below `1e-20`) and `-(max_iter+1)` at the iteration limit. A
  failure aborts by default (`NSRCGAbortOnFail 1`, a Julia error with C's
  message); `NSRCGAbortOnFail 0` continues with the approximate solution, and
  `NSRCGFallback 1` first retries with the other CG variant from `x = 0`.
- `NSRCG 2` (or `useDiagScale 1` with `NSRCG 1`) selects DiagScale-preconditioned
  CG; `RescaleSmat 1` rescales the Slater block before SR-CG and requires
  `NSRCG 1`. SR-CG with a negative `DSROptStepDt` is rejected.
- `zvo_SRinfo.dat` CG rows end with `"%5d %d"` (the C status) and the header has
  the ` info` title.
- The Jastrow reader requires every directed pair exactly once with the same
  class for `(i,j)` and `(j,i)`.
- The real two-electron Pfaffian update reads the old b-site (`rbOld`); the
  PhysCal timer report has the `addPhysTwist [54]` line.
- Ordinary fixed-number CPU calculations support `reweight 1`.

With the default CG tolerance some ordinary inputs reach the iteration limit or
the absolute `1e-20` guards and therefore abort by default under 1.4.0; set
`NSRCGAbortOnFail 0` for the previous continue-anyway behavior.

Kept deviations: a real-parameter RBM keeps the correct RBM factor (C 1.4.0
rejects RBM with real parameters, Julia-mVMC#59); OptTrans flags and real-mode
OptTrans derivative slots (#94, #55); an SR-CG step with no active parameter is a
no-op (C 1.4.0 aborts and reads `r[0]` out of bounds). The CPU solver supports Twist and SpinJastrow. The GPU path is unchanged: it supports direct SR only.

## Floating-point tolerances

Energy and spin accumulators generally match the C reference within BLAS
summation-order noise. Derived quantities such as variance can amplify small
differences through cancellation.

`NSRCG = 1` parameter updates use a tolerance gate rather than bit parity
because truncated CG is sensitive to FMA and reduction-order differences.
The discrete C 1.4.0 SR-CG status, fallback and abort decisions and the integer
`zvo_SRinfo.dat` fields are compared exactly (`test/integration/srcg_option_equivalent.jl`).

## Threading compatibility

Julia-mVMC uses `JULIA_NUM_THREADS` for shared-memory execution. The
C-compatible policy is conservative:

- sample-level Markov-chain splitting is disabled;
- `VMCMakeSample` keeps sequential rank-local chain semantics;
- selected inner-loop threading is opt-in through `JULIA_MVMC_INNER_THREADS=1`;
- PfaPack QP-level threading remains a debug/benchmark triage mode.

## MPI restrictions

- `NSplitSize > 1` with SR-CG;
- FSZ Lanczos with spin projection or OptTrans.
