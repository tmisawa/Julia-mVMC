# C mVMC 1.5.0 inputs for CUDA tests

These three tables record physical measurements and a single direct SR step on
real spin-conserving chains. The CUDA tests replay the exact electron sites
saved by C. C draws from one SFMT chain and CUDA draws from independent XORWOW
chains, so a common seed alone would give different samples.

Run the comparison from the workspace on a CUDA device with
`julia --project=test/gpu test/gpu/mvmc150.jl`. The tests use the committed
tables and need no C installation.

The GPU suite also runs [chain_transitions.jl](../../chain_transitions.jl).
It enumerates 400 Hubbard, 20 Heisenberg and 346 Kondo occupations. For each
electron and each destination allowed by the update path, the test compares
the CUDA acceptance decision with the ratio of CPU wavefunction weights.
It tests two acceptance words per proposal, including moves which must stay
at the current site. All 95,952 packets are deterministic.

## Contents

[inputs.jl](inputs.jl) stages the existing Expert files and PhysCal checkpoints
from [the integration tests](../../../integration/reference). Each list of
sites is zero-based, with spin-up electrons first. The order within a spin
sector is preserved.

- `phys` contains eight consecutive measurements with one sample each.
  Each `values` vector holds the local energy, one-body, direct two-body
  and factored two-body Green functions in the C output order.
- `opt` contains the 32 samples for one optimization step. Its energy and
  updated real parameters are from the first and subsequent parameter
  triplets of `zqp_opt.dat`, skipping the second moment triplet.
  `max_cutoff_parameters` comes from a second C run with `DSROptRedCut=1`.
  Each chain retains one parameter at the exact variance threshold.
  Regeneration checks that the configurations and energy are unchanged
  and that `zvo_SRinfo.dat` reports one active parameter.

## Regeneration

Use a serial Release build of [mVMC v1.5.0](https://github.com/issp-center-dev/mVMC/tree/v1.5.0)
with MPI disabled, `USE_GEMMT=OFF` and `PFAFFIAN_BLOCKED=OFF`. Build a second
copy with the same options and add the following recording hook to
`saveEleConfig` in `src/mVMC/vmcmake.c`, just after the loop that copies
`eleIdx` to `EleIdx`.

```c
{
  FILE *fp = fopen("sample-index.txt", "a");
  if (!fp) abort();
  for (int j = 0; j < nsize; ++j)
    fprintf(fp, "%s%d", j ? " " : "", eleIdx[j]);
  fprintf(fp, "\n");
  fclose(fp);
}
```

From the workspace, pass the unmodified binary first.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/capture.jl \
  /path/to/original/vmc.out /path/to/recording/vmc.out
```

The script checks that the numerical files from the two runs are identical
before writing a fixture. Only the site lists come from the recording build.
Compiler and BLAS differences can affect low-order digits.

## Direct SR across 20 updates

To exercise parameter feedback, run the following optional integration test
with the same two binaries on a CUDA machine.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_steps.jl \
  /path/to/original/vmc.out /path/to/recording/vmc.out
```

The test uses temporary files and leaves the committed fixtures unchanged.
After each update it supplies the next 32 C configurations to the GPU and
refreshes their overlaps using the parameters just computed by CUDA.
For steps 1 through 19 it checks the new parameters against the following
row of `zvo_var_001.dat`. With `NSROptItrSmp=1`, `zqp_opt.dat` supplies the
last update. It checks all 60 energies and 2,180 updated parameters over
the three chains, with absolute tolerances of `1e-9` and `1e-8` respectively.

## Large-matrix kernels on the 128-site Hubbard chain

The optional [large-chain test](verify_large.jl) uses the two C executables
above and stages the repository's `benchmark/cuda/inputs/hubbard_chain_L128`
input in a temporary directory.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_large.jl \
  /path/to/original/vmc.out /path/to/recording/vmc.out
```

It runs five SR steps with 300 samples per step. Each new batch of C
configurations needs a fresh inverse cache. The test calls `gpu_para_opt!`
once per batch on the same model, carrying the updated CUDA parameters
forward. It checks five energies and 3,860 updated parameters.

The PhysCal comparison uses the optimized C checkpoint on both sides.
It checks each of eight local energies, all requested one-body and
two-body Green functions, and their means. The test checks the 8,200
individual values and the 1,025 means to an absolute tolerance of `1e-9`.

## Replay the C Metropolis decisions

The optional [sampler test](verify_sampler.jl) exercises each kernel with
the actual proposals and acceptance uniforms from C. Use another copy of
the recording build above. Keep the `saveEleConfig` hook. In
`src/mVMC/vmcmake_real.c`, insert the following block immediately before
the outer `outStep` loop in `VMCMakeSample_real`.

```c
{
  FILE *fp = fopen("sample-index.txt", "a");
  if (!fp) abort();
  fprintf(fp, "-1");
  for (int j = 0; j < Nsize; ++j) fprintf(fp, " %d", TmpEleIdx[j]);
  fprintf(fp, "\n");
  fclose(fp);
}
```

In the same function, insert the following block after **each** of the two
`SamplerRepairProposal` calls for hopping and exchange.

```c
{
  FILE *fp = fopen("sample-index.txt", "a");
  if (!fp) abort();
  int ex = updateType == EXCHANGE;
  fprintf(fp, "%d %d %d %d %.0f %d\n", ex ? -3 : -2, mi, s,
          ex ? mj : rj, uniform * 4294967296.0, accepted);
  fclose(fp);
}
```

Rebuild this serial C executable. Use this version for the sampler and
Standard tests. Fixture generation and the SR history test expect a
recording with only saved samples.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_sampler.jl \
  /path/to/original/vmc.out /path/to/sampler-recording/vmc.out
```

The negative tags identify the initial configuration, a hop and an
exchange. The C acceptance uniform is a 32-bit word divided by `2^32`,
so the recording recovers the word exactly. Proposals discarded by C
before the Metropolis test consume no entry. The test checks the numerical
C files against the original build and reconstructs every retained sample
from the recorded decisions.

The GPU receives the initial state and proposal words. It computes the
acceptance decisions independently. For each proposal the test checks
that decision and every electron label. A second run in one kernel launch
checks the total number accepted and the final configuration.

- The three small chains exercise full refactorization and inverse updates
  over the warm-up and 32 samples.
- The 128-site Hubbard chain exercises immediate and delayed updates over
  the warm-up and 300 samples. Each recorded destination is converted to
  its rank among the empty sites of that spin, as expected by this kernel.

Replay controls the proposals and the uniforms. Production runs still
use independent CUDA random streams.

## Standard examples from C mVMC 1.5.0

The optional [Standard test](verify_standard.jl) uses the same sampler
recording build. Pass the v1.5.0 checkout first. The original serial
build must have `vmcdry.out` next to `vmc.out`.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_standard.jl \
  /path/to/mVMC /path/to/original/vmc.out /path/to/sampler-recording/vmc.out
```

The C input generator reads the upstream `StdFace.def` for each model.
The test runs one optimization step with the original seed, warm-up
and 1,000 samples. It checks the Hubbard square and triangular lattices,
the Kondo chain, the Heisenberg chain and square lattice, and the kagome
lattice. The Kitaev example uses general complex orbitals, so its test
checks that the CUDA runner rejects the input.

For each real example, both the full factorization and cached inverse
kernels receive the recorded proposals and acceptance uniforms. The SR
comparison separately uses the saved sites to check the energy and every
updated parameter. Both PhysCal runs start from the same C checkpoint
and check eight samples and their means. The absolute tolerances are
`1e-9` for energy and Green functions and `1e-8` for parameters. The
proposal-by-proposal comparisons are exact and can take several minutes
because each decision is checked on the host.

### Standard direct SR histories

Run the [20-step check](verify_standard_steps.jl) with the same checkout
and the simpler recording executable used for the three chains. Only
the `saveEleConfig` hook is needed.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_standard_steps.jl \
  /path/to/mVMC /path/to/original/vmc.out /path/to/recording/vmc.out
```

Each step takes a fresh batch of 1,000 C samples and the parameters from
the preceding CUDA update. Across the six examples this checks 120
energies and 16,240 updated parameters with the same absolute tolerances
as the three chains. The kagome example exercises two-electron exchange
near a node of a single projection sector. The smaller
[`skew_inverse.jl`](../../skew_inverse.jl) regression uses an analytic
exchange ratio and runs without C binaries.

Append `--full` to use each generated input's original `NSROptItrStep`.
This runs 2,400 steps across the six real examples. The check retains
`NSROptItrSmp=1` to compare the last individual update to `zqp_opt.dat`.
The original and recording C executables run separately for every model.

```sh
julia --project=test/gpu test/gpu/reference/mvmc150/verify_standard_steps.jl \
  /path/to/mVMC /path/to/original/vmc.out /path/to/recording/vmc.out --full
```
