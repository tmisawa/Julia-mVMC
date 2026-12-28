# Julia-mVMC

Julia port of the [mVMC](https://github.com/issp-center-dev/mVMC) (many-variable Variational Monte Carlo) solver for quantum lattice models.

## Status

[Partial C mVMC 1.5.0 support](docs/mvmc-1.5.0.md) includes native CPU grand-canonical measurements and optimization, N-body operators, weighted spin updates and second-step Power-Lanczos. See the [CPU and MPI comparisons with C and Rust](benchmark/results/mvmc150.md).

The [full Standard comparison](benchmark/README.md#complete-standard-examples-from-c-mvmc-150)
runs the seven upstream Hubbard, Kondo and spin examples through 3,400 SR steps.
It checks energy, parameters, SR diagnostics and the final restart file.
The [compatibility notes](docs/src/en/compatibility.md) describe restrictions
on combining features and the available diagnostics.

| Component | Status | Notes |
|-----------|--------|-------|
| Blocked Pfaffian updates | Verified SR diagnostics | [Guarded updates](docs/src/en/optimization.md#blocked-pfaffian-updates) matched all 272,185 reported diagnostic fields in the serial and MPI comparisons. Use `with_c_block_replay` only for reproducing the C build's rounding on long trajectories. |
| VMCParaOpt (parameter optimization) | ✅ Verified | Strict first-10-step C-reference checks, C ctest-equivalent gates for supported standard fixtures, and `NSRCG = 1` first-step tolerance gates for serial and `mpiexec -n 2`; see `test/integration/` and `test/mpi/`. |
| VMCPhysCal (physical quantities) | ✅ Verified for supported paths | C-referenced one-body, direct two-body, and factored/product two-body Green-function output for supported fixtures. `NSplitSize > 1` is supported for sz-conserved normal-Green and Lanczos runs and smoke-tested under MPI. |
| Shared-memory threading | 🚧 Experimental | Conservative inner-loop opt-ins only; sample-level `VMCMainCal` threading is intentionally disabled for C-parity. |
| Lanczos | ✅ Verified for supported PhysCal paths | Native CPU `NLanczosMode = 1/2` on spin-conserving inputs. Set `NLanczosMode = 1` and `NLanczosStep = 2` for quadratic Power-Lanczos on supported electron and spin models. Use `NLanczosEstimatorMode = 1` for stabilized Power-Lanczos. The default classic support test requires at least 32 valid samples. |
| Projected sectors | Native CPU | t-J and doublon-only measurements and direct SR on paths 4, 5 and 6 with antiparallel pairing. |
| BackFlow | Native CPU | Signed bonds, compact or full groups, measurements, direct SR and first-step Power-Lanczos. |
| CUDA | Verified for real, spin-conserving chains | [Comparisons with C](test/gpu/reference/mvmc150/README.md) cover Metropolis decisions, PhysCal and direct SR on Hubbard, Heisenberg and Kondo chains, including the 128-site Hubbard kernels. CUDA and C use different random streams. |
| MPI parallelization | 🧪 Partially verified / smoke-tested | Direct SR and normal Green measurements support multiple OptTrans sectors with spin-conserving or general orbitals. Spin-conserving Lanczos can also split multiple OptTrans sectors. FSZ first-step Lanczos distributes samples within each chain and requires OptTrans off. FSZ has no spin projection. SR-CG requires `NSplitSize = 1`. |

The [command-line guide](docs/mvmc-1.5.0.md) covers Expert and MultiDef jobs,
Standard mode for Hubbard, spin and Kondo models, and the Julia greenr2k, ComplexUHF,
respack2wan90 and wout2geom tools. For a prepared input directory, run
`julia --project=. tool/vmc.jl -e namelist.def initial.def` from the workspace
or use absolute paths for both the project and the script.

The native input generator supports chains, ladders, square, triangular,
honeycomb, kagome, orthorhombic, face-centered orthorhombic and pyrochlore
lattices. Run `julia --project=. tool/vmc.jl -s stan.in` in the working
directory for the calculation. To generate only the Expert files
with Julia, use `julia --project=. tool/vmcdry.jl stan.in`.
See the [example inputs](test/integration/reference/mvmc150/standard).
For separate Standard jobs in MPI, use
`mpiexec -n 4 julia -t1 --project=. tool/vmc.jl -s -m 2 dirs stan.in`.
Put one `stan.in` in each directory listed in `dirs`. The first rank of
each group generates that group's Expert files. The order matters because
`-s` clears an earlier `-m` setting.
For a [Wannier90 model](test/integration/reference/mvmc150/standard/wannier90),
place the `zvo_*.dat` inputs from `tool/respack2wan90.jl` beside `stan.in`.
To generate the geometry directly from a Wannier90 calculation, run
`julia tool/wout2geom.jl seed.wout zvo_geom.dat` and supply the matrix files separately.

## Installation

Requires **Julia 1.11+**, `gfortran`, `g++`, `make`, BLAS/LAPACK.

CI and documentation builds use the latest stable Julia 1.x release.
Use Julia 1.13 to reproduce the dependencies in `Manifest-v1.13.toml`.

The supported install path in this release is to clone the repo **with submodules** and activate the workspace project:

```bash
git clone --recurse-submodules https://github.com/tmisawa/Julia-mVMC
cd Julia-mVMC
juliaup add 1.13.5
julia +1.13.5 --project=@. -e 'using Pkg; Pkg.instantiate(); Pkg.build()'
```

If you cloned without `--recurse-submodules`, run `git submodule update --init --recursive` before `Pkg.instantiate()`.

`Pkg.add(url=..., subdir=...)` is **not** a supported install path in this release because Julia-mVMC and its dependencies are coupled via the workspace `[sources]` block in the root `Project.toml` (relative paths into the submodules, not committed URLs). See [docs/src/en/installation.md](docs/src/en/installation.md) for native prerequisites and detailed setup.

## Quickstart

After completing the [Installation](#installation) step above (`Pkg.instantiate()` and `Pkg.build()` must have run at least once on a clean clone), run:

```bash
julia --project=@. examples/heisenberg_chain_real.jl
```

Expected output ends with a line like `Final energy / site = -0.44...`. Each example runs a 50-step VMCParaOpt by default (override with `JULIA_MVMC_EXAMPLE_STEPS`).

## Documentation

An optional experimental CUDA backend runs both optimization and PhysCal with
resident walkers and CUDA-generated XORWOW proposal words. See the
[GPU guide](docs/src/en/gpu.md) for supported real/sz-conserved inputs, CPU parity
checks, two-device benchmarking, and measured performance limits. The
[CUDA reference tests](test/gpu/reference/mvmc150/README.md) compare fixed
configurations and direct SR updates against C mVMC 1.5.0.

[`docs/src/`](docs/src/) — bilingual user manual source (English / Japanese), built with Documenter.jl for GitHub Pages.

[`docs/manual/`](docs/manual/) — legacy Markdown manual pages retained during the Documenter.jl migration.

[`CHANGELOG.md`](CHANGELOG.md) — release notes.

## Repository structure

```
Julia-mVMC/
├── MVMCOptimizers.jl/        # main package (VMCParaOpt, VMCPhysCal)
├── MVMCExpertModeParsers.jl/ # .def file parsers
├── PfaPack.jl/               # submodule: Pfaffian (Fortran/C++ wrapper)
├── SFMT.jl/                  # submodule: SFMT random number generator (C wrapper)
├── examples/                 # 4 runnable examples
├── docs/src/                 # bilingual Documenter.jl manual source
└── test/integration/         # C reference comparison tests
```

`PfaPack.jl/` and `SFMT.jl/` are external Julia packages developed in
their own repositories (<https://github.com/tmisawa/PfaPack.jl>,
<https://github.com/tmisawa/SFMT.jl>) and vendored here as git
submodules under non-GPL open-source licenses (BSD-3-Clause + MPL-2.0
for PfaPack, BSD-3-Clause for SFMT). MPL-2.0 is a file-scoped weak
copyleft, not a permissive license — see
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) for the per-license
notices.

## License

GPL-3.0-or-later. See [LICENSE](LICENSE) and [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).

## Citation

See [CITATION.cff](CITATION.cff). Plain-text:

> Misawa, T. (2026). Julia-mVMC v0.5.0. https://github.com/tmisawa/Julia-mVMC

## Acknowledgments

The [PfaPack.jl](https://github.com/tmisawa/PfaPack.jl) and [SFMT.jl](https://github.com/tmisawa/SFMT.jl) Julia wrappers used here as submodules were primarily authored by **Satoshi Terasaki** ([AtelierArith](https://atelier-arith.jp/)). Their original placement inside Julia-mVMC as `MVMCPfaPack.jl/` and `SFMT19937.jl/` predates the initial v0.1 release; they were extracted to standalone repositories under non-GPL open-source licenses (BSD-3-Clause for SFMT; BSD-3-Clause + MPL-2.0 for PfaPack) with Terasaki's consent.

The mVMC C reference implementation is developed at ISSP, University of Tokyo: <https://github.com/issp-center-dev/mVMC>. Julia-mVMC retains the 1.4.0 regression fixtures alongside [1.5.0 reference cases](test/integration/reference/mvmc150/README.md). See [compatibility](docs/src/en/compatibility.md#c-reference-version).

## Contributing

Issues and pull requests are welcome.
