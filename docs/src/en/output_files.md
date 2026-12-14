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
| `zvo_CalcTimer.dat` | optional C-compatible timer output |

The main energy row contains:

```text
real(<H>) imag(<H>) <H^2> variance <Sz> <Sz^2>
```

The variance is computed by cancellation:

```math
\mathrm{variance} =
\frac{\langle H^2\rangle - \langle H\rangle^2}
     {\langle H\rangle^2}.
```

Small BLAS summation-order differences in ``\langle H\rangle`` can therefore be
amplified in the variance column.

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

`zvo_gc.dat` is written to the calculation output directory in Julia-mVMC; C
mVMC writes it to the current working directory.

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

## Post-processing with greenr2k

`greenr2k` writes `zvo_corr.dat` and the FermiSurfer `*.frmsf` files under the
input/output directory. It also writes `kpath.gp` next to the namelist.

## Rank0 output under MPI

MPI runs write user-facing files from rank0 only. Non-root ranks participate in
sampling and reductions but do not duplicate output files.
