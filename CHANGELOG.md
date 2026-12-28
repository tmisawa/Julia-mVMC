# Changelog

## Unreleased

### Added

- Compare CUDA sampling, direct SR and PhysCal with C mVMC 1.5.0 on the
  six real Standard examples, including the triangular and kagome lattices.

- Add `MVMCOptimizers.with_c_block_replay` for reproducing the finite-precision
  behavior of C mVMC 1.5.0 on long runs. Ordinary blocked calculations keep
  the inverse residual check and the near-singular ratio safeguard.

- Native Standard-mode input generation for Hubbard, spin and Kondo models
  on chains, ladders, square, triangular, honeycomb, kagome, orthorhombic,
  face-centered orthorhombic and pyrochlore lattices. This includes
  skew supercells and sublattices, complex hopping, boundary twists, directional
  exchange tensors, transverse fields and parallel orbitals for magnetized
  or spin-unrestricted systems. `OutputMode = full` generates all one- and
  two-body Green function requests.
- Standard-mode Wannier90 support for Hubbard and spin inputs. Julia reads
  geometry, hopping, Coulomb and Hund matrices, applies the real-space
  cutoffs and writes the site map and Expert files. Wannier90 density
  matrices can supply double-counting corrections and a UHF initial guess.
  `tool/vmcdry.jl` generates Expert definitions. `tool/vmc.jl -s` uses Julia
  when no external generator is configured or on PATH.
- CPU sample reweighting for ordinary fixed-number runs. Real RBM
  sampling now includes the RBM ratio in hop and exchange decisions.
- Stabilized Power-Lanczos with separate coefficient and final chains,
  block statistics and effective sample counts. First-step runs also support
  grand-canonical number histograms or an independent real operator.
- Antiparallel t-J and doublon-only measurements and direct SR. Kondo
  initialization retries local-spin configurations when the remaining
  sites cannot hold the itinerant electrons.
- Fixed-number BackFlow with signed bonds, compact group input, direct SR,
  Green functions and first-step Power-Lanczos.
- Grand-canonical measurements and direct SR optimization for complex pairing,
  including anomalous operators, particle moments and spin projection.
- Support split Lanczos measurements, real first-step guided sampling and
  automatic projection component repair with per-rank drift summaries.
- Native second-step Power-Lanczos for spin-conserving electronic and pure
  spin models. Both steps now report support diagnostics and stop on failed
  or inconclusive checks unless `NLanczosSupportMode=1` is set.
- [Partial C mVMC 1.5.0 compatibility](docs/mvmc-1.5.0.md) with CPU N-body
  operators, weighted spin proposals, OutputDir and explicit external execution.
- [CPU benchmark against C and Rust](benchmark/results/mvmc150.md) with
  numerical checks. Reuse duplicate SR rows within a step on small systems
  and reduce temporary storage and complex division work.

### Fixed

- Build the small CUDA inverse from the pivoted Pfaffian factors and
  preserve exact skew symmetry. This fixes two-electron observables near
  a node of one projection sector, including in the kagome SR history.
- Accumulate CUDA direct SR means in sample order for batches of up to
  256 configurations to reduce rounding errors in the covariance matrix.
- Recompute CUDA exchange amplitudes and SR cofactors directly for
  ill-conditioned projection sectors. Even when a factorization succeeds,
  subtracting two large inverse products can lose the entire exchange term.
- Check inverse conditioning before reusing CUDA hopping updates and
  rebuild the cache after a tiny accepted sector ratio. This prevents
  both spurious acceptances and spurious rejections near a node.
- Accumulate real one- and two-body Green measurements in the same order
  as the C measurement routines. Keep the separate reduction order for
  Metropolis proposals and local energies.
- Preserve the operator order of small `NBodyG` measurements and compute
  disjoint complex hops with a small Pfaffian update. This also removes
  the remaining low-bit differences in the blocked correlation tests.
- Match the C mVMC 1.5.0 delayed Pfaffian update order, including
  rejected proposals and two-electron moves. This fixes rounding
  differences in `sDiagMax` and SR-CG iteration counts for the reweighted
  Hubbard and GeneralRBM regression inputs.
- Use the overlap ratio in all CUDA Metropolis kernels. A fixed offset
  previously made moves between tiny overlaps too likely to be accepted.
- Include CUDA direct SR parameters at the exact `DSROptRedCut` threshold,
  matching C and the CPU solver. Ignore negative roundoff when computing
  the largest diagonal variance.
- Reject unsupported grand-canonical, BackFlow and reweighted runs on CUDA.
  Reject diagonalization in CUDA optimization. Check physical observables
  and direct SR against C mVMC 1.5.0 for three real chain models. Test all
  occupations of these small chains and provide a 20-step SR replay check.
  Compare the 128-site Hubbard CUDA kernels with C over five direct SR
  updates and eight configurations for physical measurements.
  Replay C Metropolis decisions with recorded proposals and uniforms on
  the small chains and on 128 sites.
- Preserve nonzero pairing parameters at and below `1e-14` in Slater
  matrices. Tiny restart amplitudes can determine which particle sectors
  are accessible after momentum projection.
- Scale the inverse residual by the matrix norms before triggering an
  early refactorization in blocked sampling. This preserves SR-CG
  diagnostics on independent MPI chains while retaining an absolute
  limit on the error.
- Apply the full sample weight to SR-CG derivative averages when
  `reweight = 1`, including real and complex stored samples.
- Form the complex direct-SR matrix from stored derivatives with the
  same column-major BLAS product as C mVMC. This restores the imaginary
  signs of the off-diagonal entries and removes the scalar triple loop.
- Check spin conservation for each `InterAll` and `LsInterAll` bilinear at
  fixed magnetization. Report missing spin, orbital and RBM files before
  sampling and enforce RBM restrictions even for empty mappings.
- Compute the relative variance in `zvo_out*.dat` at all energy scales.
  The fourth column now follows C mVMC for very small mean energies,
  including an undefined ratio at zero.
- Count opposite-spin pairs at site zero in general-orbital measurements
  and optimization. Previously a two-electron configuration with both site
  indices zero was discarded as an empty sample.
- Honor orbital `ComplexType` when loading a complex restart. In real
  calculations, use real factorization and local energies while retaining
  the stored orbital values for Green functions, as in C mVMC 1.5.0.
- Preserve imaginary parts in single-sample restart triplets. Report empty
  SR-CG updates in SRinfo. Validate operator tables and Kondo electron counts.

### Changed

- Run CI and documentation builds on the latest stable Julia 1.x release.
  Keep Julia 1.13 manifests for the workspace and GPU tests.
- Accelerated the CPU L=128 half-filled Hubbard path toward the Rust-port
  timings. The real accepted-hop rank-1 update holds 16 accumulators in
  registers, the real `utu2inv` uses the Rust port's 64-column upper-triangle
  panel product, the real Slater derivative accumulates in `Float64`,
  saved-sample measurement batches run on the persistent pinned hop team and
  reuse inversion slots by vector swap, and CPU main-calculation kernels use
  dynamic default-pool scheduling. Persistent hop workers are pinned to
  distinct physical cores (Linux, best effort; `JULIA_MVMC_PIN_CPUS=0`
  disables it). PhysCal skips unused SR-accumulator allocation/reset/merge
  work, runs its one-body Green loop in parallel with reusable per-thread
  scratch, and the parser avoids reparsing the large orbital table for
  OptFlags.
- On the 2026-11-05 benchmark host, the 20-step L=128 optimization improved
  from 78.0/40.3/34.2/29.2 s to 66.3/24.4/16.9/16.1 s for 1/4/8/16 cores
  (Rust: 69.0/24.4/16.7/14.8 s). The fixed-parameter PhysCal improved from
  4.38/2.84/2.30/2.01 s to 3.75/1.47/1.01/0.98 s (Rust: 3.73/1.38/0.95/0.90 s).
  All eight target cells are within 0.96–1.09x of the Rust port.
- Moved the C reference from mVMC 1.3.0 to mVMC 1.4.0 (`v1.4.0`, `e83aa6cb`)
  (#95). C-native fixtures were re-verified or regenerated against 1.4.0 with
  recorded provenance.
- SR-CG follows the C 1.4.0 contract: breakdown guards and the iteration-limit
  status, `NSRCGAbortOnFail` (default 1: a failed solve aborts),
  `NSRCGFallback`, DiagScale-preconditioned CG (`NSRCG = 2` / `useDiagScale`),
  `RescaleSmat`, rejection of SR-CG with `DSROptStepDt < 0`, and the
  `zvo_SRinfo.dat` CG row format `"%5d %d"` with the ` info` header title.
  With the default tolerance, some inputs now stop with an error; set
  `NSRCGAbortOnFail 0` to continue with the approximate solution.
- The Jastrow reader requires the C 1.4.0 complete, symmetric table.
- The real two-electron Pfaffian update reads the old b-site (`rbOld`, C 1.4.0;
  roundoff-level change). The PhysCal timer report gains `addPhysTwist [54]`.
- `reweight = 1` is rejected (C 1.4.0 reweighting is not ported).

## v0.5.0 - 2026-07-08

This release extends the experimental PhysCal and MPI split coverage after
v0.4.2. It adds C-referenced Full-Lanczos PhysCal output, split normal-Green
PhysCal runs, sz-conserved standard-projection sample splitting, pair-hop
fixtures, and FSZ/general-orbital `TwoBodyGEx` measurements.

### Added

- Added `VMCPhysCal` Full-Lanczos output support for `NLanczosMode = 1/2` on
  the sz-conserved `NSplitSize = 1` path, with C-reference fixtures for
  Lanczos energy, QQQQ, one-body, direct two-body, and factored two-body Green
  output where supported.
- Added C-reference integration coverage for pair-hop Hubbard fixtures in real
  and FSZ/general-orbital modes.
- Added direct-SR `VMCParaOpt` `NSplitSize > 1` support for sz-conserved
  standard-projection `NQPFull > 1` inputs when `NQPOptTrans = 1`
  (`NSPGaussLeg > 1` and/or `NMPTrans > 1`), including MPI self-consistency
  smoke coverage.
- Added `VMCPhysCal` `NSplitSize > 1` support for sz-conserved normal-Green
  runs (`NLanczosMode = 0`), including MPI reduce-to-root and rank0 output
  smoke coverage.
- Added FSZ/general-orbital `TwoBodyGEx` / `greentwoex.def` support for
  factored two-body Green output and a C-referenced FSZ PhysCal fixture.
- Added RBM-bearing `initial.def` / `zqp_opt.dat` parameter loading and promoted
  `GeneralRBM_cmp` to the C ctest-equivalent integration gate.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.5.0`.
- Tightened unsupported-input validation for split PhysCal, split Lanczos,
  FSZ/general-orbital standard-projection splitting, OptTrans-derived QP
  sectors, and additional SR-CG modes.
- Updated README and manual compatibility notes for the v0.5.0 PhysCal,
  Lanczos, MPI split, and unsupported-input scope.

### Notes

- `VMCPhysCal` remains experimental. Split PhysCal is limited to
  sz-conserved normal-Green runs (`NLanczosMode = 0`); FSZ/general-orbital
  split, Lanczos split, and OptTrans-derived QP-sector split runs remain
  rejected.
- `VMCPhysCal` Lanczos support is limited to the sz-conserved
  `NSplitSize = 1` path. FSZ/general-orbital Lanczos, split Lanczos, and
  ParaOpt Lanczos remain unsupported.
- `VMCParaOpt` split standard projection is limited to sz-conserved inputs.
  FSZ standard-projection `NQPFull > 1`, OptTrans-derived QP sectors with
  `NSplitSize > 1`, SR-CG with `NSplitSize > 1`, `NSRCG >= 2`,
  `useDiagScale != 0`, and `RescaleSmat != 0` remain rejected.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.4.2 - 2026-06-23

This patch release adds the next MPI compatibility slice after v0.4.1. It adds
MPI-compatible standard SR-CG (`NSRCG = 1`) for `NSplitSize = 1` and direct-SR
grouped sample splitting for `NSplitSize > 1` with `NStore = 0/1` when
`NQPFull = 1`.

### Added

- Added MPI-compatible standard SR-CG support for `VMCParaOpt` with
  `NSRCG = 1` and `NSplitSize = 1`, including the C-compatible
  broadcast/allreduce ordering in `operate_by_s`, rank0 parameter update, and
  parameter synchronization across ranks.
- Added direct-SR `NSplitSize > 1` support for `VMCParaOpt` with
  `NStore = 0/1`, non-FSZ and FSZ paths, and the `NQPFull = 1` scope.
- Added MPI smoke coverage for serial-vs-MPI `NSRCG = 1` first-step
  C-reference checks and four-way direct-SR `NSplitSize`/`NStore`
  self-consistency gates under `mpiexec -n 2/-n 4`.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.4.2`.
- Tightened unsupported-input validation for SR-CG split runs, additional CG
  modes, grouped QP splitting, and `VMCPhysCal` `NSplitSize > 1` before
  MPI context construction or long-running computation.
- Updated README and manual compatibility notes for the v0.4.2 MPI scope.

### Notes

- `NSplitSize > 1` support is currently the R1 direct-SR scope:
  `VMCParaOpt`, `NSRCG = 0`, `NStore = 0/1`, non-FSZ/FSZ, and `NQPFull = 1`.
  Grouped QP splitting (`NSplitSize > 1` with `NQPFull > 1`) is not ported.
- Standard SR-CG (`NSRCG = 1`) remains limited to `NSplitSize = 1`.
  `NSplitSize > 1` with SR-CG, `NSRCG >= 2`, `useDiagScale != 0`, and
  `RescaleSmat != 0` remain rejected.
- `VMCPhysCal` still supports only `NSplitSize = 1`.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.4.1 - 2026-06-19

This patch release hardens the experimental MPI sample-parallel path introduced
in v0.4.0 and improves the real Hubbard optimization kernels. The supported MPI
scope is unchanged: `VMCParaOpt` with `NSplitSize = 1`, `NSRCG = 0`, direct SR,
and one software thread per MPI rank.

### Added

- Added CI/site smoke coverage for the Hubbard MPI path alongside the existing
  Heisenberg and `VMCPhysCal` MPI checks.
- Added focused MPI failure-mode checks for unsupported `NSRCG != 0` and
  `NSplitSize > 1` inputs before long computation or rank-divergent collectives.
- Added gated C-style diagnostic timers for Julia `VMCParaOpt` runs to support
  kernel-level performance triage without changing the default execution path.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.4.1`.
- Reused main-calculation workspaces and optimized real Hubbard kernels,
  including Slater/Green-function update paths, `CalHamiltonian1`, and
  WeightAverage active-range handling.
- Tightened the release benchmark scaffold for Genkai/Ohtaka MPI timing,
  correctness, and launcher checks.
- Documented the current MPI performance status in
  <https://github.com/tmisawa/Julia-mVMC/issues/37>.

### Notes

- MPI support remains experimental and limited to `NSplitSize = 1`.
  C's grouped MPI/QP split (`NSplitSize > 1`) still raises an unsupported-input
  error.
- `VMCParaOpt` under MPI still supports the direct SR solver only
  (`NSRCG = 0`). `NSRCG != 0` under MPI remains rejected pending a separate
  MPI SR-CG design and C-parity gate.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.4.0 - 2026-06-14

This release adds experimental MPI sample-parallel execution, hardens the
parameter-layout and input-overlay paths, and brings the serial `NSRCG = 1`
SR-CG solver onto a documented C-reference gate. The default serial path
remains C-parity oriented; grouped MPI/QP splitting and MPI CG solver runs are
still rejected.

### Added

- Added MPI.jl-based sample-parallel infrastructure for `VMCParaOpt` and
  `VMCPhysCal` with `NSplitSize = 1`, including rank0 output/readback guards,
  comm0 reductions, seed offset handling, and MPI smoke gates for
  `mpiexec -n 2/-n 4`.
- Added fail-fast MPI detection policy for common launcher environments,
  including explicit `JULIA_MVMC_MPI` handling.
- Added serial `NSRCG = 1` SR-CG parity fixes and a first-step C-reference
  integration fixture (`heisenberg_chain_real_nsrcg`).
- Added MPI-aware parameter synchronization helpers and shared flat-layout
  walkers for variational parameter blocks.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.4.0`.
- Applied `InOrbital` overlays by variational-parameter index instead of array
  position, matching duplicate-index semantics.
- Tightened rank0-only logging/warning behavior under MPI so multi-rank runs do
  not duplicate user-visible output.
- Documented the `NSRCG = 1` serial tolerance gate and the remaining MPI
  limitations in the README and manual.

### Notes

- MPI support is experimental and currently limited to `NSplitSize = 1`.
  C's grouped MPI/QP split (`NSplitSize > 1`) still raises an unsupported-input
  error.
- `VMCParaOpt` under MPI supports the direct SR solver only (`NSRCG = 0`).
  `NSRCG != 0` under MPI raises an unsupported-input error because C's CG
  `operate_by_S` broadcast/allreduce path is not ported yet.
- Serial `NSRCG = 1` is supported, but the post-CG parameter update is a
  tolerance gate (`NSRCG_PARAM_TOL = 1e-2`) rather than bit parity because
  truncated SR-CG amplifies FMA and reduction-order differences.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.3.0 - 2026-06-10

This release expands the C-reference coverage for physical-quantity
calculation, tightens unsupported-input handling, and adds conservative
single-process threading infrastructure. The default execution path remains
C-parity oriented; MPI and independent-chain sampling are still unsupported.

### Added

- Added `VMCPhysCal` runner support from `namelist.def` and C-referenced
  end-to-end fixtures for one-body, direct two-body, and factored/product
  two-body Green-function output.
- Added `greentwoex.def` / `TwoBodyGEx` parsing and factored two-body Green
  output (`zvo_cisajscktaltex`) for the supported non-FSZ path.
- Added DH2/DH4 projection-layout parsing and runtime support, including
  C-reference regression fixtures.
- Added `InOrbitalParallel` offset handling, warn-only `OptTrans` input
  handling, and additional `ReadInputParameters` / parameter-sync regression
  tests.
- Added conservative threading helpers for selected inner loops, local
  accumulator construction/merge, and CI guards for `JULIA_NUM_THREADS > 1`.
- Added explicit unsupported-input gates for `NSplitSize > 1` and
  `NLanczosMode > 0`.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.3.0`.
- Expanded the C ctest-equivalent and PhysCal reference gates used by CI.
- Kept `VMCMainCal` sample processing sequential by default and removed the
  sample-level threading opt-in to preserve C-compatible stochastic semantics.
- Documented the threading policy, PhysCal coverage, and unsupported-input
  contract in the manual and package README files.

### Notes

- `JULIA_MVMC_INNER_THREADS=1` enables only selected C OpenMP-equivalent
  inner-loop threading. Leave it unset for the default C-parity path.
- `JULIA_MVMC_PFAPACK_THREADS=1` remains a debug/benchmark triage mode and is
  not yet treated as C-compatible.
- `NSplitSize > 1` still raises an unsupported-MPI error. MPI support is
  planned as a separate design/review track.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.2.0 - 2026-06-03

This release is an infrastructure, verification, and diagnostics update.
The VMC solver path is unchanged in intent, and the committed C-reference
checks continue to verify numerical compatibility.

### Added

- Added a C ctest-equivalent integration runner covering 12 standard C-mVMC
  fixtures with the same `ref_mean.dat` / `ref_std.dat` acceptance rule as
  C-mVMC's `test/python/runtest.py`.
- Added committed ctest-equivalent reference data and regeneration tooling
  for the supported standard fixtures.
- Added a C-compatible opt-in section timer for Julia VMCParaOpt runs.
  Enable it with `MVMC_C_TIMER=1` to write `zvo_CalcTimer.dat`.
- Added CI coverage for Ubuntu and macOS on Julia 1.11 and 1.12.
- Added Julia 1.11 manifest snapshot `Manifest-v1.11.toml` as a
  reproducibility aid.

### Changed

- Updated the public version metadata for the in-repo packages
  `MVMCOptimizers` and `MVMCExpertModeParsers` to `0.2.0`.
- Updated README, citation metadata, and manual pages for the v0.2 release.
- Documented timer behavior, ctest-equivalent integration tests, and
  reference-data provenance.
- Removed the old `TimerOutputs` dependency from `MVMCOptimizers`.

### Notes

- `MVMC_C_TIMER` is disabled when unset or exactly `0`; any other value,
  including `false`, `off`, `no`, or an empty string, enables timing.
- Timer-enabled runs include measurement overhead. Use them for bottleneck
  analysis, not as primary elapsed-time benchmarks.
- GitHub-generated source ZIP/TAR archives do not include submodule contents.
  Use `git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC`
  for a functional checkout.
- `PfaPack.jl` and `SFMT.jl` are submodules and remain at their own package
  version `0.1.0` in this release.

## v0.1.0 - 2026-05-14

- Initial public release of Julia-mVMC.
