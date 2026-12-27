# mVMC 1.5.0 reference data

Generated with upstream `fbe4d1daeb152874e498d52a53259f3c6c0b290c`, Release,
OpenBLAS, GEMMT off, one process and one thread. See [the test](../../mvmc150.jl)
for the exact transformations. Work on a copy of each `physcal_ref` directory.

* For `real` and `cmp`, start from `../hubbard_chain_real/physcal_ref`.
  Set NLanczosMode to 0, copy nbody.def into inputs and append
  `NBodyG nbody.def` to namelist.def. For cmp only, set ComplexType to 1
  in orbitalidx.def and add `NBodyInterAll nbodyint.def` with its file.
* For `weighted`, start from `../heisenberg_chain_fsz/physcal_ref`.
  Copy weights.def into inputs and append `InUpdateWeight weights.def`.

From each inputs directory run `vmc.out namelist.def ../zqp_opt.dat`.
Save output/zvo_out_001.dat as MODE_out.dat and, for the Hubbard cases,
output/zvo_NBodyG_001.dat as MODE_NBodyG.dat. The test redirects OutputDir
to a temporary location.

## Second-step Power-Lanczos

The five cases under `ls2/` use [prepare_lanczos2](../../lanczos2_inputs.jl)
to derive their inputs from the 1.4.0 PhysCal fixtures. The Hubbard cases
share a real parameter file. The complex Heisenberg case uses its own complex
parameters. Each calculation uses 256 samples. Run `vmc.out namelist.def`
with the absolute path of the fixture's `zqp_opt.dat` as the second argument.
For each of ls2_out, ls2_moment and ls_support, save output/zvo_KIND_001.dat
as ls2/NAME_KIND.dat. Set MVMC_150_BIN to compare both C and Julia against
these files when running `julia -t1 --project=. test/integration/lanczos2.jl`.

## First-step sampling

The [first-step sampling tests](../../lanczos_sampling.jl) reproduce the inputs
under `ls1/`. Start from the Hubbard real (guide) or Kondo real (repair)
PhysCal inputs. Remove Green output requests, set NLanczosMode to 1 and keep
the default first step. For the guide set NVMCSample to 256 and DLanczosGuideEps
to 0.98. Leave both sampler environment switches unset. Use the same command
as for the second step. Save the output files under their case prefixes.
The C solver writes sampler_drift_r0000.dat in the working directory. The
repair case has 566 accepted proposals and 3 component refreshes. The guide
case floors the envelope in 6 samples. The guide fixture uses a large
epsilon to exercise the sampling correction.

## Grand canonical

The inputs under `gc/` are from [samples/GrandCanonical](https://github.com/issp-center-dev/mVMC/tree/fbe4d1daeb152874e498d52a53259f3c6c0b290c/samples/GrandCanonical)
at the same tag. APBC_chain uses the expert directory with NVMCCalMode set
to 1. S1 and S2 are the FiniteSpin measurements. Generate SpinProjection
with `python3 generate.py --gauss 8 --calmode 1 --samples 10000 --outdir g8`.
Run `vmc.out namelist.def initial.def` in each inputs directory. Save
zvo_gc.dat and the numeric measurement tables in output/ under expected/.
For the SR cases, apply the [test transformations](../../grand_canonical.jl)
and run the same command. Save particle moments, energy, parameters and
the restart file under sr/ without the zvo_ or zqp_ prefix.

## BackFlow

The signed nearest-neighbor definitions in `bf/` use the upstream
`test/python/backflow_def_helper.py` chain generator at v1.5.0. Apply
[the input transformations](../../backflow_inputs.jl) to the real, complex
and general-orbital Hubbard fixtures. Run `vmc.out namelist.def initial.def`
for each mode and save the numeric tables as `<name><cal>_<table>.dat`.
For the Lanczos tables use the measurement inputs with NLanczosMode set to 1.

## Projected sectors and stabilized Power-Lanczos

For `sector/`, use the real and complex Hubbard inputs, Ncond 4 and
NExUpdatePath 4, 5 or 6. Apply the [measurement and SR settings](../../sector.jl)
and run `vmc.out namelist.def initial.def`. Prefix each table with path, mode
and NVMCCalMode. For `stabilized/`, use the same five inputs as the Lanczos
second step with NLanczosEstimatorMode 1 and NLanczosStep 1 or 2. Save
the three lines of zvo_pl_out_001.dat under the model name and step.

The grand-canonical first-step fixtures in `gc/PLFirstLanczos` and
`gc/PLFiniteSpin` use the FirstLanczos and FiniteSpin/FirstLanczos samples
from the same upstream tag. For PLAPBC, remove the Green requests from
APBC_chain and set NLanczosMode and NLanczosEstimatorMode to 1 and
NVMCSample to 1024. Run `vmc.out namelist.def initial.def` and retain
both output tables. PLFiniteSpin requires GMP and MPFR development headers
and `-DMVMC_GC_REFINEMENT=ON`. Set `MVMC_150_REFINED_BIN` to this binary
to repeat its C comparison.

The independent-operator cases use the real Hubbard input with 256 samples
and stabilized step 1. Replace CoulombIntra by the supplied equivalent
InterAll. Use the physical Trans as LsTrans for hop and both, and the
U=2 table as LsInterAll for inter and both. Save zvo_pl_out_001.dat as
`independent_<case>.dat`.

For first-step Lanczos in projected sectors, set NVMCSample to 256,
NLanczosMode and NLanczosSupportMode to 1. Change U at site 0 to 6 for
path 6 to avoid a singular constant-energy solution. The path 5 real
example reports inconclusive support and is used only for diagnostic
agreement, including the 16 entries of the moment table.

The `rbm/` tables use the 10-site `general_rbm_cmp/inputs` with real
orbital and RBM flags, zero imaginary initial values, three optimization
steps and one retained step. C 1.5.0 generated the reference with
`reweight 0`. The real GeneralRBM test checks both reweight settings
against the same reference within rounding tolerance. The filename prefix
is the value of `NVMCCalMode`.

The `bf/spinflip_*` files use the FSZ chain with and without BackFlow.
The spin-changing test in `backflow.jl` constructs the NBodyG rows and
the Hermitian pair of three-body terms. For each input, run C 1.5.0
with `vmc.out namelist.def initial.def` and save zvo_out_001.dat and
zvo_NBodyG_001.dat. The boolean in the filename denotes BackFlow.

The `rbm/mixed_*` files use the same 10-site input and step counts as
the real GeneralRBM case, with `ComplexType 0` only on the orbitals
and the original complex RBM flags and values. Set the imaginary column
of the last ten orbital triplets in `initial.def` to zero. Run C 1.5.0
with `vmc.out namelist.def initial.def` for both calculation modes. The
optional C comparison in `mvmc150.jl` reconstructs the input.

The `fsz_lanczos/` tables use `hubbard_chain_fsz/inputs` with 256 samples,
NVMCCalMode 1 and NLanczosMode 1. Run C 1.5.0 with namelist.def and
initial.def. The transfer table includes on-site spin flips.

The `rbm/mixed_*` tables use complex GeneralRBM parameters with real
orbitals. The transformation and C comparison are in `mvmc150.jl`.

The `twist/` tables are C 1.5.0 `zvo_twist_001.dat` results for 100 samples
with two interleaved, spin-dependent twists. `test/integration/twist.jl`
constructs the inputs from the real, complex, fixed- and variable-spin FSZ Hubbard chains and the
grand-canonical APBC chain. Set `MVMC_150_BIN` to rerun C for comparison.

The `spinjastrow/` files contain C 1.5.0 results for the Hubbard and
Heisenberg inputs generated in `test/integration/spinjastrow.jl`.
The test also compares the averaged projection parameters and their
separate parameter file when `MVMC_150_BIN` is set.

## Standard mode

For the [native input generator](../../standard.jl), run
`OMP_NUM_THREADS=1 vmc.out -s MODEL.in` for each of `hubbard`, `spin`,
`kondo`, `hubmz`, `kondogc`, `square`, `triangular`, `spintensor`, `kitaev`,
`kagome`, `skew`, `hopping`, `ladder` and `pyrochlore` in a separate clean copy of
`standard/`. Save
`output/zvo_out_001.dat` as `MODEL_out.dat`. The Kitaev case uses the
couplings of the upstream Standard sample with three optimization steps
and 100 samples per step.

For the two-orbital Wannier90 fixture, copy `wannier90/` to a temporary
directory and run `OMP_NUM_THREADS=1 vmc.out -s stan.in` there. Save
`output/zvo_out_001.dat` as `wannier90/stan_out.dat`. The four small
matrix and geometry inputs use an artificial lattice with unequal
on-site energies and Coulomb integrals.

In a fresh copy of the same directory, run `OMP_NUM_THREADS=1 vmc.out -s full.in`
with `zvo_dr.dat` to regenerate `wannier90/full_out.dat` from
`output/zvo_out_001.dat`. The generated `initial.def` holds the UHF
density guess. Leave it out of the VMC restart arguments.

Run `OMP_NUM_THREADS=1 vmc.out -s full.in` in a clean directory without
a restart file to reproduce the selected full one- and two-body rows.
Set `MVMC_150_BIN` to compare both full measurement tables during testing.
Set `MVMC_150_DRY_BIN` to the absolute path of the corresponding
`vmcdry.out` to compare generated definitions during testing.
