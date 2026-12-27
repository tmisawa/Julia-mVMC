# Physics Calculation

[日本語](../ja/physics_calc.md)

`VMCPhysCal` (`NVMCCalMode = 1`) is C-verified for supported paths in the
current release. Use `run_phys_cal_from_namelist` for file-based workflows.

## Green functions

| Input | Output | Status |
|-------|--------|--------|
| `greenone.def` (`OneBodyG`) | `zvo_cisajs_*.dat` | C-referenced |
| `greentwo.def` (`TwoBodyG`) | `zvo_cisajscktalt_*.dat` | C-referenced |
| `greentwoex.def` (`TwoBodyGEx`) | `zvo_cisajscktaltex_*.dat` | C-referenced for supported real, complex, Kondo, DH, and FSZ fixtures |

The factored/product two-body quantity follows the C weighted-average
convention:

```math
G_{\mathrm{ex}} =
\frac{\sum_q w_q\,G^{(1)}_q\,\overline{G^{(2)}_q}}
     {\sum_q w_q}.
```

## Full Lanczos PhysCal

`NLanczosMode = 1/2` output is supported for sz-conserved PhysCal runs. The
strict C-reference gate uses `NSplitSize = 1` and compares:

- `zvo_ls_out_001.dat`;
- `zvo_ls_qqqq_001.dat`;
- `zvo_ls_cisajs_001.dat`;
- `zvo_ls_cisajscktalt_001.dat`;
- `zvo_ls_cisajscktaltex_001.dat` when `TwoBodyGEx` is present.

Spin-conserving Lanczos also supports `NSplitSize > 1` with multiple OptTrans
sectors. For `OrbitalGeneral` / FSZ, Lanczos is first-step energy measurement
only (`NLanczosMode = 1`, `NLanczosStep = 1`) and uses diagonal plus Transfer
Hamiltonian terms; OptTrans, Twist, reweighting and spin projection are not
combined with it.

### First-step real Lanczos measurements

In ordinary spin-conserving calculations, Julia evaluates the Hamiltonian on
the configuration reached by each allowed one- or two-electron move. It
restores the measured Pfaffians and inverses after each term. A zero or
nearly singular component selects a direct sum over final overlaps.

With `DLanczosGuideEps > 0`, even a total weight smaller than machine epsilon
can represent a valid sample. The energy and Green functions use the same
global denominator. Check the weight sum, the number of numerical skips in
`zvo_nzguide_001.dat` and the support test before using the result.

On Linux with glibc the ordinary real output follows the operation order of
C mVMC 1.5.0, including the cubic power in the discriminant. When the two
Krylov vectors are nearly dependent, a change of one unit in the last place
in the moments can affect several digits of the reported variance and
coefficient. Compare `zvo_ls_qqqq_001.dat` first when investigating differences
between platforms. Other arithmetic paths use a centered expression for a
positive discriminant that has lost more than half its precision.

## Checking the sampled state

Set `MVMC_LANCZOS2_STATE_CHECK=1` to check each worker's electron
configuration, projection counts, Pfaffians and inverse matrices before
and after evaluating the second-step powers.

For first-step measurements with BackFlow or FSZ, set
`MVMC_BF_LANCZOS_STATE_CHECK=1`. Julia reconstructs the occupation,
projection counts and occupied pairing matrix after evaluating the powers.
It also checks the persistent particle labels and any saved BackFlow
inverse and Pfaffians on the sampling rank. Reconstructing BackFlow rows
can increase the work reported by the profiler.

Both checks stop the calculation if the state changes. Unset the variable
or give it an empty value or `0` to disable the corresponding check.

## Second-step Lanczos diagnostics

In the ordinary `NLanczosStep 2` estimator, the following C testing
controls are enabled by any nonempty value except `0`.

- `MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE=1` injects a nonfinite third power
  at the first sample on rank 0. The run stops on all ranks before the
  affected bin is written.
- `MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT=1` requires a single rank with
  multiple projection components. It counts nonzero projected hops,
  including two transfers that reduce to one hop, and requires at least
  one with a vanishing component. Julia evaluates powers directly at
  intermediate configurations, including nodes.
- `MVMC_LANCZOS2_HEISENBERG_AUDIT=1` applies to pure-spin exchange
  calculations on a single rank. It expands the paths through three
  exchanges and compares their local powers with the cached calculation.
  It reports the number of two-, four- and six-body paths and requires
  an intermediate state with zero overlap.

## Rejected first-step samples

FSZ and BackFlow exclude failed candidate rebuilds and nonfinite local
Lanczos vectors from both the moments and the Green functions. Each bin
counts checked and rejected samples across the parent communicator. A
rejection rate of exactly 1% produces a warning. A higher rate or zero
checked samples stops the calculation before writing the bin's averages.
An enabled oracle dump retains the surviving local rows.

Lanczos support statistics ignore zero-weight samples. A negative or
nonfinite weight, or a nonfinite weighted moment in a retained row, stops
all ranks before averaging. An oracle dump ends before that row. If the
individual moments are finite but a block sum, effective sample count or
standard error overflows, the support file reports `result=invalid`.
Strict mode stops. Experimental mode warns and marks the output as a
diagnostic.

The following test controls reproduce C 1.5.0 diagnostics. Leave them
unset for production calculations.

- `MVMC_LANCZOS_TEST_NONFINITE_SAMPLE` selects a zero-based sample in
  each bin. `MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK` optionally restricts
  the test to one zero-based parent rank. Only the rank owning that
  sample can drop it. A value of `0` selects the first sample or rank.
- `MVMC_LANCZOS_TEST_REBUILD_FAILURES` rejects the first specified number
  of eligible outer-hop rebuilds per process across all bins. The test
  follows the C rebuild decision even when Julia evaluates the power
  directly in the occupation basis.
- `MVMC_LANCZOS_TEST_PROJECTION_BRANCH_AUDIT=1` checks small bare
  Pfaffian ratios that the projection amplifies above `1e-12`.

## MPI PhysCal

Normal Green measurements and spin-conserving Lanczos support MPI splitting
with multiple OptTrans sectors. In FSZ first-step Lanczos, ranks in each group
share a Markov chain and measure disjoint samples. The MPI smoke gate checks rank0 Green output,
reduce-to-root paths, and `NSplitSize = 1` versus `NSplitSize = 2`
self-consistency for the same chain count.

## Limitations

The following combinations are unsupported.

- FSZ/general-orbital Lanczos beyond the first step.
- FSZ Lanczos with spin projection, OptTrans, Twist, reweighting, or
  `PairHop` / `Exchange` / `InterAll` / N-body Hamiltonian terms.

Unsupported combinations raise errors rather than silently producing output.
