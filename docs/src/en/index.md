# Overview

[日本語](../ja/index.md)

Julia-mVMC is a Julia implementation of the mVMC many-variable variational
Monte Carlo workflow. It reads C-mVMC expert-mode `.def` input files and focuses
on reproducible compatibility with the C reference implementation.

This v0.5.0 manual describes the public, verified scope of the current release,
which targets partial C mVMC 1.5.0 compatibility. It is not a full replacement
for every C-mVMC feature. Unsupported combinations are documented explicitly
and should fail early rather than silently producing incompatible results.
The detailed 1.5.0 gap list is maintained in
[C mVMC 1.5.0 compatibility](https://github.com/tmisawa/Julia-mVMC/blob/main/docs/mvmc-1.5.0.md).

## Current (v0.5.0) status

| Component | Status | Notes |
|-----------|--------|-------|
| `VMCParaOpt` | Verified | Strict first-10-step C-reference checks, C ctest-equivalent gates, and serial / MPI `NSRCG = 1` first-step tolerance gates. |
| `VMCPhysCal` | Verified for supported paths | One-body, direct two-body, and factored/product two-body Green functions are C-referenced for supported fixtures. |
| Full Lanczos PhysCal | Verified for supported paths | `NLanczosMode = 1/2` is C-referenced on the sz-conserved `NSplitSize = 1` gate. Spin-conserving Lanczos also supports `NSplitSize > 1` with multiple OptTrans sectors. FSZ/general-orbital Lanczos is first-step only. |
| Power-Lanczos | Verified for supported paths | First-step stabilized estimator, second step (`NLanczosStep = 2`), support audit, guided sampling, projection repair and `LsTrans` / `LsInterAll`. |
| Grand canonical VMC | Supported on CPU | Measurements, direct SR and first-step stabilized Power-Lanczos. Anti-parallel and general pairing, momentum/spin projection, anomalous terms and `AnomalousG` are covered. |
| BackFlow | Supported on CPU (fixed particle number) | Real and complex parameters, FSZ, momentum projection / anti-periodic boundaries, measurements, direct SR, first-step Power-Lanczos, `PairHop` / `Exchange` / `InterAll`, and N-body terms. |
| N-body operators | Supported on CPU | `NBodyG` measurement and `NBodyInterAll` interactions with the C 1.5 combination restrictions. |
| Real RBM, `InUpdateWeight`, `OutputDir` | Supported on CPU | Real RBM factors, weighted `NExUpdatePath = 2` updates, and output-directory handling. |
| MPI parallelization | Partially verified / smoke-tested | Direct-SR split, standard-projection split, multiple OptTrans sectors, SR-CG `NSplitSize = 1`, rank0 output, and PhysCal split paths have targeted smoke gates. |
| Standard mode | Partial | Julia can generate Expert inputs for Hubbard, spin and Kondo models. See [Input files](input_files.md) for supported lattices. |
| Shared-memory threading | Experimental opt-in | Conservative inner-loop opt-ins only. Sample-level Markov-chain threading is intentionally disabled for C parity. |
| [GPU](gpu.md) | Experimental | Direct SR and PhysCal checked against C 1.5.0 for real spin-conserving chains. Use the CPU for grand-canonical, BackFlow, Lanczos and N-body calculations. |

## Wave-function convention

Julia-mVMC follows the same high-level variational form as C-mVMC:

```math
|\Psi\rangle = \mathcal{P} |\Phi\rangle,
```

where ``|\Phi\rangle`` is the Slater or generalized orbital reference state and
``\mathcal{P}`` collects projection and correlation factors such as Gutzwiller,
Jastrow, doublon-holon, and quantum-number projections.

The sampled variational energy is

```math
E = \frac{\langle \Psi | H | \Psi \rangle}
         {\langle \Psi | \Psi \rangle}.
```

The implementation goal for the current release is not to introduce new
stochastic semantics. Verified paths should match the C reference within the
documented floating-point tolerances.

## Manual map

- [Installation](installation.md): native prerequisites and clone-based setup.
- [Tutorial](tutorial.md): run a bundled Heisenberg-chain optimization.
- [Input files](input_files.md): supported expert-mode `.def` files.
- [Optimization](optimization.md): `VMCParaOpt` usage and MPI scope.
- [Physics calculation](physics_calc.md): `VMCPhysCal` Green and Lanczos output.
- [Output files](output_files.md): main `zvo_*` and `zqp_*` files.
- [Compatibility](compatibility.md): C-reference tests and unsupported features.
