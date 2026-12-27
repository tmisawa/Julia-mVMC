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
