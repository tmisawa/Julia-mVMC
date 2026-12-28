# C mVMC 1.5.0 inputs for CUDA tests

These three tables record physical measurements and a single direct SR step on
real spin-conserving chains. The CUDA tests replay the exact electron sites
saved by C. C draws from one SFMT chain and CUDA draws from independent XORWOW
chains, so a common seed alone would give different samples.

Run the comparison from the workspace on a CUDA device with
`julia --project=test/gpu test/gpu/mvmc150.jl`. The tests use the committed
tables and need no C installation.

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
