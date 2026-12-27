# Output Files

[日本語](../ja/output_files.md)

Julia-mVMC follows C-mVMC output naming where supported.

## Optimization output

| File | Contents |
|------|----------|
| `zvo_out.dat` | per-step energy, variance, and spin diagnostics |
| `zvo_var.dat` | per-step parameter snapshot |
| `zqp_opt.dat` | final optimized parameters |
| `zqp_gutzwiller_opt.dat` | optimized Gutzwiller block |
| `zqp_jastrow_opt.dat` | optimized Jastrow block |
| `zqp_orbital_opt.dat` and related files | optimized orbital blocks |
| `zvo_SRinfo.dat` | per-step SR diagnostics |
| `zvo_varbin_*.dat` | binary parameter records written with `-b` |
| `zvo_time_*.dat` | per-update trial and acceptance counters |
| `zvo_CalcTimer.dat` | C-compatible section timings, enabled by default on the CLI and with `MVMC_C_TIMER=1` in the Julia API |

The main energy file records six values per step.

```text
real(<H>) imag(<H>) <H^2> variance <Sz> <Sz^2>
```

The fourth column gives the relative variance.

```math
\mathrm{variance} =
\frac{\langle H^2\rangle - \langle H\rangle^2}
     {\langle H\rangle^2}.
```

For complex energies, the writer takes the real part after division.
It uses the same formula at every energy scale. Near zero, small differences
in summation order can strongly affect this column. At exactly zero mean
energy the ratio is undefined. As in C mVMC, the output can contain `NaN`
or `Inf` here. The same convention applies to `zvo_out_*.dat` in PhysCal.

### Largest SR update

In direct SR, `absRmax` in `zvo_SRinfo.dat` gives the signed update with
the largest magnitude. The `imax` column gives its zero-based component
index. When several components have nearly equal magnitudes, floating-point
rounding can change the selected index and sign. Compare the full parameter
vectors in `zvo_var.dat` when this happens.

### BackFlow SR cutoff

The solver records the largest and smallest diagonal entries of the SR matrix
in `zvo_SRinfo.dat` before it removes fixed directions. It multiplies the
largest entry by `DSROptRedCut` to set the threshold for the remaining entries.

In complex BackFlow with antiparallel orbitals and a single identity
translation with all positive signs, mVMC 1.5.0 includes the imaginary
direction of the first BackFlow parameter in this calculation. The parameter
itself stays real. Setting `MVMC_BF_FORCE_CANONICAL_NONFSZ=1` uses zero for
that direction, which can change the threshold and the number of updates.

For antiparallel BackFlow, SR retains the particle labels of each visit.
Changing the order can change the last digits of the local energy and the
logarithmic derivatives, enough to break a tie in `imax`. A singular
projection component uses Pfaffian minors when the total amplitude is nonzero.

In the legacy identity path, the reverse contribution to the BackFlow
derivative uses the shell numbers at the corresponding forward bond positions.
Keep the center and each shell in the same positions at every site in
`BFRange`. Changing that order at just a few sites can change the SR update
even if the set of bonds is unchanged.

With general orbitals (FSZ), SR uses a separate LU inverse for each
projection. The one- and two-body Green functions keep the sampled labels,
including for spin changes. The solver cross-checks a column update against
a full Pfaffian when at least a third of the particles are affected, when
projection terms nearly cancel, or when the inverse contraction loses skew
symmetry. It uses the rebuilt value if the comparison fails. This can change
the last digits from the unguarded update in mVMC 1.5.0.

## PhysCal Green output

| File | Input |
|------|-------|
| `zvo_cisajs_001.dat` | `greenone.def` |
| `zvo_cisajscktalt_001.dat` | `greentwo.def` |
| `zvo_cisajscktaltex_001.dat` | `greentwoex.def` |

For a one-sample PhysCal run, the suffix is usually `_001.dat`.

## Full Lanczos output

| File | Contents |
|------|----------|
| `zvo_ls_out_001.dat` | Lanczos energy, norm, and alpha |
| `zvo_ls_qqqq_001.dat` | QQQQ moments |
| `zvo_ls_cisajs_001.dat` | one-body Lanczos Green output |
| `zvo_ls_cisajscktalt_001.dat` | direct two-body Lanczos Green output |
| `zvo_ls_cisajscktaltex_001.dat` | factored two-body Lanczos Green output when requested |

## Grand-canonical and N-body output

| File | Contents |
|------|----------|
| `zvo_gc.dat` | grand-canonical particle-number mean, second moment, and variance |
| `zvo_anomalousg_*.dat` | `AnomalousG` correlation values |
| `zvo_NBodyG_*.dat` | `NBodyG` correlation values |
| `zvo_twist_*.dat` | `Twist` expectation values |

Like C mVMC, `tool/vmc.jl` writes `zvo_gc.dat` and `sampler_drift_rNNNN.dat`
in the working directory. With `-m`, each job uses its own directory and
`NNNN` is the MPI world rank. The Julia API writes both files in `output_dir`.
Anomalous correlations and timers use the data prefix and output directory.
Set `MVMC_C_TIMER=0` to disable the default CLI timing report.
The timer follows the 1.5.0 section order. For BackFlow, `[91]` measures
row selection and channel preparation, and `[92]` measures recomputation
of the selected rows. Julia writes each entry and its skew partner in place,
so the separate copy timer `[93]` stays zero.

BackFlow updates a row when either spin occupation changes at its center or
at one of its `BFRange` neighbors. General orbitals use this rule for each
projection. For antiparallel pairing, the `legacy` path applies it to a
single positive identity translation. Other translations and
`MVMC_BF_FORCE_CANONICAL_NONFSZ=1` select a full rebuild.

For antiparallel BackFlow the occupied skew matrix has an up/down block
and its negative transpose. Julia computes the Pfaffian from the signed
determinant of this block using real or complex pivoted LU. The `legacy`
path assembles proposals from the saved block and the changed columns for
hops, exchanges and Green function probes. Only accepted moves replace the
saved block and inverse. A singular proposal has zero amplitude. When all
electrons change or at least 32 columns change, Julia rebuilds the full
block. Drift and reweighting also use a separate full evaluation.

Set `MVMC_BF_PF_UPDATE_CHECK=1` to check the `legacy` sampler against
independent full factorizations. Rank zero writes cumulative hopping and
exchange counts and the maximum scaled Pfaffian deviations to standard
error after each sampling call. Deviations above `1e-6` produce warnings.
An accepted singular candidate or a rejected move that changed the saved
state stops the run. These checks use extra memory and computation.

Set `MVMC_BF_SAMPLER_REBUILD_CHECK` to a path prefix for a separate
hopping check on the same sampler. Each rank appends one line per bin or
SR step to `<prefix>.rank<world rank>`. The report includes the local
projection range, accept and reject counts and maximum Slater, Pfaffian
and inverse differences. Split chains share the leader's statistics.
Ranks without local projections write zero for the Pfaffian and inverse
differences. The two `row_select` counters cover hopping, exchange and
rollback. They count additional occupied rows whose entries change at
any endpoint, including empty ones. The first moved electron is already
on the list and does not count. The second counter restricts this to rows
with fewer than `Ne` changed entries. Either check can run independently.

With antiparallel orbitals on the full rebuild path,
`MVMC_BF_MULTI_QP_STATE_CHECK=1` checks particle labels, occupations and
cached trial amplitudes against a fresh factorization. The split leader
reports counts on stderr for each bin or SR step, counting one copy per
rank as in C. Julia checks the shared chain once. The run stops on a
discrepancy or if no proposal is accepted or none is rejected.
`MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE=1` also enables the check and
discards the first valid hopping trial before retrying it without drawing
another random number. An unused injection fails the check.

Two additional test controls affect the canonical antiparallel path.
`MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE` takes `real1`, `real2`,
`complex1` or `complex2`. It fails a Green function that requires a
rebuild of the indicated arithmetic and order. A contraction may reduce
a two-body term to one hop. The observable loop uses complex arithmetic
even for real parameters. Setting `MVMC_BF_CANONICAL_PF_INJECT_ZERO` to
any value, including `0`, zeros the first component of each nonempty
projection range for trial moves and the first component of the full
range for Green functions. Provisional accepts must still pass the full
recalculation with the same random draw. **Unset both variables before
production runs.** Zero injection changes both sampling and observables.

Set `MVMC_BF_PROFILE=1` to append BackFlow counters to the timing report.
For API calls, also set `MVMC_C_TIMER=1`. The setting on rank zero controls
profiling, and counts are summed over the job. The report includes row and pair
reuse, channel counts, hopping and exchange attempts and outcomes, and
histograms of changed and affected endpoints for general orbitals (FSZ).

For general orbitals, the sample and green histograms compare each
proposal with its starting configuration. The report also counts Pfaffian
updates on both paths and inverse updates for accepted proposals. The
`optimized` path evaluates the changed columns and factors a skew matrix
of order twice their count. Only accepted moves update the stored inverse.
A singular component or an unreliable update triggers a full evaluation
(`fallback`). A full evaluation can reuse an exact cached amplitude.

The `full materialize` rows count actual full matrices built for Green
functions and sampling. Cache hits need no new matrix. An inverse rebuilt
after a failed update is counted when the sampler next uses that configuration.
The `oracle` counts include independent checks. The `sample Slater commits`
row counts accepted configurations by inverse update path. The `inverse checks`
row reports the largest time spent checking inverses on any rank, the maximum
relative antisymmetry error and the maximum residual on changed columns.

Two inverse diagnostics can be used independently of `MVMC_BF_PROFILE`.
Set `MVMC_BF_FSZ_INV_GEMM_CHECK=1` to verify the products in accepted
updates by scalar summation. The run stops if the scaled difference
exceeds `1e-11`. The timer reports the number of checks and maximum error
over the job.

Set `MVMC_BF_FSZ_INV_DETAIL_PROFILE=1` to break down timer 63 by stage.
Each line gives the time on rank zero, the largest time on any rank,
and the fraction of timer 63 on rank zero. Julia reuses the proposal's
matrix products, and the sampling leader commits one shared update.
The `w`, `small-transpose`, `u` and `mpi-agreement` entries therefore
take zero time in this stage. Enable `MVMC_C_TIMER=1` for API reports.

Set `MVMC_BF_FSZ_C2_DETAIL_PROFILE=1` for the two-body Green function
section. It describes **rank zero**. Each source (measurement, pair
hopping, exchange or InterAll) has counts for the 15 equality patterns
of its four spin-orbital indices. Class 15 has four distinct indices.
Its calls are split into occupancy zeros, sector zeros and evaluated
moves. The latter also have path counts and histograms of the changed
and affected endpoints. `affected_gate` compares the affected count with
`k_full`. A zero in the `pass` column reports a threshold crossing and
does not stop the calculation.

Add `MVMC_BF_FSZ_C2_REUSE_CENSUS=1` to count identical **ordered** pairs
of hops. The measurement and Hamiltonian each start a fresh set on every
visit. The reuse ratio is the number of evaluated moves divided by the
sum of these set sizes, or zero when no move was evaluated. Julia keeps
repeated visits in sampling order while profiling, so the run can use
more memory and the last digits of summed results may differ.

Set `MVMC_BF_FSZ_PF_UPDATE_KFULL` to a number from 1 to 32 on rank zero.
The default is 32. When the number of changed columns reaches this threshold
or the electron count, Julia uses the full evaluation (`direct-full`).
Set it to 1 to compare against full evaluations throughout. The same
threshold applies to sampling and Green functions.

For general BackFlow orbitals, set the following environment variables to
`1` on rank zero to check individual stages of a column update. These
checks add full evaluations and stop on a mismatch.

| Variable | Check or action |
|---|---|
| `MVMC_BF_FSZ_AFFECTED_CHECK` | Check that no changed pair was omitted. |
| `MVMC_BF_FSZ_MATRIX_FREE_CHECK` | Compare selected columns and updated Pfaffians with a full build. |
| `MVMC_BF_FSZ_GREEN_REBUILD_CHECK` | Compare entries of the trial Slater matrix, including unchanged pairs. |
| `MVMC_BF_FSZ_PF_UPDATE_CHECK` | Check each Pfaffian and the projected amplitude to a scaled tolerance of `1e-10`. |
| `MVMC_BF_FSZ_INV_UPDATE_CHECK` | Check the accepted Pfaffians and the inverse entries, with an inverse tolerance of `1e-9`. |
| `MVMC_BF_FSZ_PF_UPDATE_FORCE_FALLBACK` | Force a full evaluation after trying the Pfaffian update. |
| `MVMC_BF_FSZ_INV_UPDATE_FORCE_FALLBACK` | Discard the inverse on acceptance and rebuild it on the next use. |
| `MVMC_BF_FSZ_PERMUTE_PARTICLE_LABELS` | Swap the first particle label with the first opposite-spin label when starting a new chain. |
| `MVMC_BF_FSZ_SAMPLING_REJECT_CHECK` | Reject every trial and verify that the accepted state stays intact. |
| `MVMC_BF_FSZ_PF_UPDATE_ARGUMENT_CHECK` | Probe affected labels, short scratch arrays and overlapping Pfaffian buffers. |
| `MVMC_BF_FSZ_INV_UPDATE_ARGUMENT_CHECK` | Probe the accepted inverse workspace, including overlaps with the previous inverse. |
| `MVMC_BF_FSZ_MATRIX_FREE_ARGUMENT_CHECK` | Check candidate column dimensions and enable the full matrix-free comparison. |
| `MVMC_BF_FSZ_PF_UPDATE_EXPLICIT_STATE_CHECK` | Recompute using an explicit snapshot while the stored Pfaffian and inverse are poisoned with NaN. |
| `MVMC_BF_FSZ_INV_UPDATE_EXPLICIT_STATE_CHECK` | Replay the accepted inverse update with a separate input and compare the result. |
| `MVMC_BF_FSZ_MULTI_MOVE_ROW_CHECK` | Check both orders of a two-particle move against the full occupied Slater block, including affected neighbors. |
| `MVMC_BF_FSZ_C2_STATE_CHECK` | Verify that a two-body probe preserves the accepted labels, occupations, Pfaffians and inverses. |
| `MVMC_BF_FSZ_C2_BUFFER_CHECK` | Check with a sentinel that column updates leave the full Slater workspace untouched. |
| `MVMC_BF_FSZ_C2_FORCE_SECTOR_ZERO` | Force a sector zero for two disjoint hops, including N-body products that reduce to two hops. |

**Use `MVMC_BF_FSZ_C2_FORCE_SECTOR_ZERO` only for testing.** It changes the
Hamiltonian and Green measurements for genuine two-particle moves. A
product that reduces to a single hop or to density factors keeps its
ordinary value.

The argument checks use the number of changed columns in the current
trial to test the lower bound on workspace size. The C 1.5.0 Pfaffian
self-test subtracts one element from the maximum allocation. A smaller
trial can still fit and trigger a spurious argument-check failure there.
These checks are optional and leave the sampling decisions unchanged.

Set `MVMC_BF_FSZ_PF_UPDATE_INJECT_STATUS` to 1 (exact zero), 2 (LAPACK
failure) or 3 (nonfinite result) to test full recomputation following an
optimized update. `MVMC_BF_FSZ_PF_UPDATE_INJECT_RANK` selects a world rank.
Julia retries the shared sampling proposal for its entire split group and
applies the Green-function test only on the selected rank. After a forced
Pfaffian retry, an accepted move can still use the staged columns for a
checked inverse update.

`MVMC_BF_FSZ_INV_UPDATE_INJECT_STAGE` accepts 1 through 5 for the LU,
inversion, finiteness, antisymmetry and residual stages respectively.
`MVMC_BF_FSZ_INV_UPDATE_INJECT_RANK` selects a rank **within each split
group** and also scopes forced inverse fallback. A failure on one rank
invalidates the shared inverse. Both rank selectors are zero-based. An
unset or negative selector applies to every rank.

The label check requires both spin species. It preserves the starting occupations
but can change which particles a fixed random seed selects later. A chain resumed
from the preceding bin keeps its labels.

The last switch changes sampling. Do not use results from a forced-rejection
run for physical estimates. The scaled comparisons divide each absolute
difference by `max(1, abs(reference))`. Differences in roundoff or in when
the sampler falls back to a full calculation can affect these checks.

The counters measure work done in Julia. Cached amplitudes can skip matrix
builds, and a split chain can run proposals on one rank. Julia counts complex
hops even where C 1.5.0 leaves `[940]`–`[944]` at zero.

## Checking BackFlow sampling recovery

For antiparallel BackFlow, the sampler checks the projected sum before
requiring the inverse of each component. A zero sum rejects a proposal.
If an accepted proposal still has a singular component after rebuilding,
the calculation stops. The `BackFlow recovery` line counts proposal,
acceptance and periodic retries, followed by zero proposals.

The C test-build diagnostics below are also available in Julia.

- Defining `MVMC_BF_TEST_TRACE` appends one JSON object per initial state
  and valid proposal to `bf_transaction_trace.rankN.jsonl`. The sampler
  records both particle orders, the random draw, the acceptance decision,
  the projection counters and the committed matrices. Split chains write
  the corresponding projection slice for each world rank. Keep traces
  short because each row includes a complete Slater table.
- `MVMC_BF_TEST_FAILURE` takes comma-separated, one-time injections per
  sampling call. Use `proposal`, `proposal_nan`, `accept_lu`, `accept_pf`,
  `accept_inverse` or `periodic` to exercise a rebuild. `accept_reject`
  forces a provisional acceptance and rechecks it with the original draw.
  `proposal_negative` tests invalid arguments. Combine `full_pf` or
  `full_inverse` with an applicable first failure to test a failed retry.

## Replaying BackFlow measurements

The antiparallel solver supports the following C test-build controls.
Use a separate directory per job. These controls affect the measured
samples. The sampler still advances its own chain.

- `MVMC_BF_TEST_RECORD_CONFIG=path` saves rank zero's particle labels at each
  step or bin, replacing the file. The first line gives the sample and
  particle counts. Each row lists zero-based sites, up spins first.
- `MVMC_BF_TEST_REPLAY_CONFIG=path` reads those labels on rank zero and
  broadcasts them to the job. Counts must match the run. The reader rejects
  extra or missing fields, out-of-range sites and repeated sites of the same
  spin. Recording and replay are mutually exclusive. Replay recomputes the
  projection and stored log weight from each configuration.
- `MVMC_BF_TEST_STORED_WEIGHT_SHIFT` adds a finite offset to the stored
  log squared amplitude on even zero-based samples before any replay.
  With `reweight=1`, an offset of `log(4)` (enter `1.3862943611198906`)
  reduces their weights by a factor of four.
- `MVMC_BF_TEST_WEIGHT_DUMP=path` appends each accumulated sample to
  `path.rankNNNN` by world rank. The columns are sample index, stored
  log squared amplitude, direct log magnitude, log projection, weight
  and real part of the local energy.

## BackFlow derivative diagnostics

For antiparallel BackFlow, set one or more variables below to distinct file
paths. Rank zero writes its local samples in particle-label order. The first
sample replaces any previous contents at each SR step or PhysCal bin, so
the files describe the last step or bin.

| Variable | Contents |
|---|---|
| `MVMC_BF_IDENTITY_DUMP` | Maximum changes in Slater entries and Pfaffians for the first sample when BackFlow is enabled. |
| `MVMC_BF_DIFF_DUMP` | Local energies and maximum differences between orbital log derivatives with and without BackFlow. |
| `MVMC_BF_FD_DUMP` | Configuration, channel counts, signed transformations, Slater matrices, analytic derivatives and central-difference errors. |
| `MVMC_BF_GREEN1_DUMP` | Compare every allowed single-spin hop with a full rebuild. |
| `MVMC_BF_GREEN2_DUMP` | Check the general two-hop terms in `TwoBodyG`. No file is written when the list is empty. |

The Green checks record skipped, nonzero and compared terms, the largest
absolute error and changes to the accepted state. The direct calculation
moves particle labels and rebuilds the matrix independently. A two-hop
term with disallowed occupations still tests state preservation.

The finite-difference check perturbs a private copy of each parameter by
`1e-6` in the real and imaginary directions. It skips the fixed imaginary
part of `ProjBF[0]`. Each perturbation rebuilds the occupied matrix, so use
a short run. The index of the largest error can vary with rounding. Both
Slater derivative comparisons use the same combined Julia traversal.

With `MVMC_BF_FD_DUMP`, set `MVMC_BF_TEST_FD_STEP` to change the
step size (positive and at most `0.01`). Defining
`MVMC_BF_TEST_COEFFICIENT_DUMP` also writes six `coef_*` rows for every
translation and ordered pair of sites. Each direction has a vector of
orbital coefficients and vectors for real and imaginary changes of the
BackFlow parameters. The first imaginary coefficient is zero.

For general-orbital BackFlow in PhysCal, set `MVMC_BF_FSZ_SR_DIFF_DUMP` to
a path to check the derivatives on the first local sample. This report
also checks restoration of the caller's Slater matrix. Setting
`MVMC_BF_FSZ_SR_DIFF_FIXED_CONFIG` to any value selects the four-site
fixture (four particles and `Nrange = 3`) for the diagnostic. The
`configuration` row always describes the fixture. The
`fixed_configuration` flag records whether it was used.

## BackFlow N-body samples

Set `MVMC_BF_NBODY_COMPONENT_DUMP` to a path to check the antiparallel
Slater matrix and Pfaffians on the first sample of each bin or optimization
step. The output rank replaces the previous file. The check compares a
pivoted LU factorization of the up/down block with a partial skew
factorization of the full matrix. It also tests a zero matrix and invalid
workspaces. The three `pf_invalid_*_status` fields should be 3.
`pf_max_abs_diff` is an absolute difference and depends on the scale of the
Pfaffians.

Two additional diagnostics exercise contractions, blocked moves, and
one- through four-particle moves on the first sample. Set the appropriate
variable to an output file. The output rank replaces the file at each
optimization step or bin. The checks compare Green functions against
independent particle moves and full Pfaffian rebuilds. They also check
that overlapping workspaces are rejected. With `MVMC_BF_NBODY_STATE_CHECK=1`
they deliberately perturb the base Slater matrix, Pfaffian and inverse
in a private workspace.

- `MVMC_BF_NBODY_DISPATCH_DUMP` requires antiparallel BackFlow with
  exactly two occupied or exactly two empty sites per spin, at least two
  of each, a normal projection parameter and a nonzero four-particle probe.
- `MVMC_BF_FSZ_NBODY_DISPATCH_DUMP` requires general orbitals with at least
  four occupied and four empty spin-orbitals. The probes must exercise all
  spin-change categories and produce a nonzero imaginary component.

These are small-system tests. The general-orbital check enumerates all
ordered pairs of different destinations and all ordered triples for a
fixed source triple. A failed requirement or a comparison error above
`1e-11` stops the run after the report is written.

Set `MVMC_BF_NBODY_ORACLE_DUMP` to a file path for a complex BackFlow
PhysCal run with at least one `NBodyG` or `NBodyInterAll` term. An empty
value or `0` disables the trace. Each bin replaces the previous one. Under
MPI each rank writes a separate `.rank0000`, `.rank0001`, … file, including
an empty file for a rank without samples.

Rows follow the original sample order, including repeated occupations.
For each sample the `g` rows precede the `h` rows. Sample and term numbers
start at zero. Each row records the original and reduced order, the
occupations, independently rebuilt amplitudes, the measured Green function
and the coefficient. For a blocked move, `target_valid` is zero and
`target_occ` shows the partial occupation when the move failed. For a
valid move, the Green function should equal the fermionic sign times
`conj(target_psi / base_psi)`.

`MVMC_BF_NBODY_STATE_CHECK=1` checks the accepted configuration and
amplitude against a fresh rebuild before each N-body evaluation. When
updates use a cached inverse, it also verifies the Pfaffians and inverses.
It checks again for changes to the accepted state after the evaluation.
Use `0` to disable the check.

For failure tests only, pair `MVMC_BF_NBODY_INJECT_STAGE` with
`MVMC_BF_NBODY_INJECT_TERM`, a zero-based decimal index in either list.
The `workspace` stage always fails for that term. The `candidate` and
`pfaffian` stages apply only when at least one hop survives contraction.

## Power-Lanczos diagnostics

| File | Contents |
|------|----------|
| `zvo_ls_support_*.dat` | support-audit statistics and classification |
| `zvo_nzguide_*.dat` | guided-sampling statistics |
| `zvo_pl_out_*.dat` | stabilized first-step energy and variance estimate |
| `zvo_ls2_out_*.dat` | second-step Power-Lanczos energy and coefficients |
| `zvo_ls2_moment_*.dat` | second-step centered moment matrix |
| `zvo_gc_pl_number_*.dat` | grand-canonical stabilized-estimator particle-number moments |

## Sampling diagnostics

| File | Contents |
|------|----------|
| `sampler_drift_rNNNN.dat` | per-rank projection-component drift summary |
| `zvo_SRinfo.dat` | direct-SR or SR-CG diagnostics (see the optimization page) |

For BackFlow, a strict Power-Lanczos support failure stops every rank
before the next bin. With drift logging enabled, each rank keeps the
stopped bin's `Q`, `Z`, `R` and `B` records. The final `F refreshTotal`
line appears only after the last bin succeeds.

## Post-processing with greenr2k

`greenr2k` writes `zvo_corr.dat` and the FermiSurfer `*.frmsf` files under the
input/output directory. It also writes `kpath.gp` next to the namelist.
In geometry files, operator indices and measured values, the reader accepts
comma or whitespace separators, blank lines and continued records. A record
ends after the requested fields. For example, `1.0D+00, 2*0` denotes the
vector `1 0 0`. Quote a path label containing spaces, as in
`"K point" 0.5 0 0`. In the Fourier converter, numerical settings in
`ModPara` and `CalcMod` can also span lines. The last `NumAve` or
`NDataQtySmp` setting supplies the sample count.

### Legacy FermiSurfer grids

For an older correlation table with four header lines and a uniform
three-dimensional grid, use the Julia equivalent of `gen_frmsf.sh`.

```sh
julia tool/gen_frmsf.jl mesh.dat 8 6 4
```

This example expects 192 data rows, with the first index varying fastest.
Columns 1–3 give Cartesian wave vectors starting at the origin. The tool
infers the reciprocal vectors from one step in each direction, so each
axis needs at least two points. Columns 4, 6, 8 and 14 produce
`mesh.dat.up.frmsf`, `mesh.dat.down.frmsf`, `mesh.dat.density.frmsf`
and `mesh.dat.s2.frmsf`. For current mVMC 1.5.0 output use the grid
files written directly by `greenr2k`. Its `zvo_corr.dat` describes a path.

## Rank0 output under MPI

MPI runs write user-facing files from rank0 only. Non-root ranks participate in
sampling and reductions but do not duplicate output files.
