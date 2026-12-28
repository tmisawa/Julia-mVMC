# Parameter Optimization

[日本語](../ja/optimization.md)

`VMCParaOpt` (`NVMCCalMode = 0`) is the most mature Julia-mVMC path. Use the
high-level wrapper `run_para_opt_from_namelist`.

## API

```julia
using MVMCOptimizers

result = run_para_opt_from_namelist(
    namelist_path;
    nsteps,
    mode,
    nsmp = nothing,
    output_dir = tempname(),
    seed = nothing,
    initial_def = :auto,
)
```

| Argument | Meaning |
|----------|---------|
| `namelist_path` | path to `namelist.def` |
| `nsteps` | number of SR optimization steps |
| `mode` | sanity label: `:real`, `:cmp`, or `:fsz` |
| `nsmp` | final-sample count for ctest-style averaging |
| `output_dir` | directory for `zvo_*` and `zqp_*` files |
| `seed` | optional SFMT19937 seed override |
| `initial_def` | `:auto`, `:none`, or an explicit `initial.def` path |

For `NVMCCalMode = 0`, the C mVMC 1.5 contract is enforced at parse and runtime
entry points: `NSROptItrStep >= 1` and
`1 <= NSROptItrSmp <= NSROptItrStep`.

## Blocked Pfaffian updates

Set `VMC_BLOCK_UPDATE_SIZE=4` to try delayed inverse updates in ordinary
fixed-particle sampling. This enables the Julia counterpart of the optional
C build with `PFAFFIAN_BLOCKED=ON`. Leave the variable unset for the default
sampler. Both parameter optimization and physical measurements use the setting.

The width counts changed electron labels. The sampler collects accepted
corrections and applies them together before a label is reused or the block
overflows. An exchange or pair spin flip always fits as a single proposal,
including at width 1. The sampler evaluates each proposed Pfaffian relative
to the start of the block. It undoes rejected changes before the next proposal.
Tiny or nonfinite ratios and large inverse residuals trigger full factorization.
For a residual between `1e-10` and `sqrt(eps(Float64))`, the sampler also
checks its size relative to the product of the infinity norms of the inverse
and the changed columns. It corrects small accumulated errors when publishing
the inverse.

The comparison in `benchmark/compare_blocked_150.jl` checks every numerical
field of `zvo_SRinfo.dat` against C mVMC 1.5.0, including `sDiagMax` and
the SR-CG iteration count. Use matching BLAS and MPI implementations when
reproducing these rounding-sensitive cases.

For comparisons of complete trajectories, use the scoped CPU option below.
The setting expires when the call returns, including on exceptions.

```julia
using MVMCOptimizers

job = MVMCOptimizers.with_c_block_replay(4) do
    run_para_opt_from_namelist("namelist.def"; mode=:real, nsteps=5, nsmp=1)
end
```

This option reproduces the arithmetic of the blocked C build, including
finite errors that the regular sampler corrects. For example, at width 4
the two samplers can make different Metropolis decisions at step 95 of
the Kagome example. Near a singular projection, use the guarded sampler
for physical results. See `benchmark/compare_block_replay_150.jl` for the
strict energy, parameter and diagnostic comparison.

The C range is 1 through 100. Other values select 20 for exchange paths
and 2 (real) or 4 (complex) for hopping alone. For real general orbitals,
C always uses 4 for hopping alone and 20 otherwise. Julia follows these
defaults when the variable is present. The separate BackFlow, grand
canonical, projected-sector and sampler repair algorithms are unchanged.

## RBM weights

`NBlockSize_RBMRatio` sets the number of hidden neurons in each block of
the RBM ratio. The default is 200. For each full or partial block the
solver adds the linear terms and takes the principal complex logarithm of
the product. Blocks divisible by eight use groups of eight factors, as in
single-threaded C mVMC. Only the exponentiated ratio is independent of
the choice of logarithm branch. Large real fields use a scaled form of
`log(cosh(z))` to avoid overflow when computing the log weight.

At the start of a sampling pass, the solver indexes the current couplings by
site and neuron. Each hop subtracts the source contribution and then adds
the destination contribution. Each visit stores the resulting physical
counts and hidden fields for reweighting, SR derivatives, and one- and
two-body Green functions. The storage cost in complex numbers is
`NVMCSample` times the sum of the number of physical parameters and the
number of hidden neurons.

## Storing SR derivatives

With `NStore = 1`, direct SR stores a column of logarithmic derivatives
multiplied by the square root of the sample weight. It forms the overlap
matrix using BLAS `DGEMM` for real parameters or `ZGEMM` for complex ones.
Grand canonical, BackFlow, t-J and doublon-only runs
preserve sample order, including repeated occupations and their individual
weights. In split chains each rank stores its own range of columns.

Energies, SR matrices and Green's functions use the same complex division
as the C implementation to compute the reciprocal of the total weight.
Even for real weights, rounding this reciprocal can affect convergence
tests in reweighted SR-CG runs.

Use `NStore = 0` to accumulate the direct SR matrix without those columns.
Roundoff can affect parameter selection near a cutoff. SR-CG always uses
stored columns and requires `NSplitSize = 1`.

Real single-hop Pfaffian ratios use the four partial sums per spin of the
x86-64 GCC/OpenMP reference build. For Gutzwiller and Jastrow factors,
the real hopping kernel sums integer changes for each parameter before
multiplying by its value. It adds transfer terms to the diagonal energy in
file order. Real two-electron updates use two partial sums for each row.
The proposal adds row contributions in order. The accepted update uses
two partial sums for that outer sum as well.

The two spin layouts use the same pivot selection and arithmetic for a
full Pfaffian and inverse rebuild. The fixed-number and grand canonical
spin projections share the quadrature nodes, weights and spin rotations.
Complex hopping proposals use a partial sum for each fixed spin, or a
single sum for general orbitals. Both use the same rank-two inverse update
on acceptance. Green functions and orbital derivatives follow the
platform's C complex division order. A zero projected overlap has a log
magnitude of `-Inf` and triggers the initial configuration retry. Only an
explicit Lanczos guide imposes a floor. Differences in the math library or
BLAS can still change rounding and affect a long SR-CG run.

## Projected sampling

For t-J sampling (`NExUpdatePath = 4` or `5`) and doublon-only sampling
(`6`), the sampler tracks particle labels and updates the Pfaffian and
inverse after accepted moves. It rebuilds them after `Nsite + 1` accepted
moves. If a projected component is singular, it evaluates the full
amplitude until the inverses can be rebuilt.

Stored SR and SR-CG keep the ordered spin-orbitals of each visit. Each
rank reconstructs the configurations it measures in that order. The
projection applies to the result of a complete operator, so a pair hop or
an exchange can be allowed even if one hop by itself is forbidden. If a
component is singular, the orbital derivatives use Pfaffian cofactors.

Small systems with up to eight sites can use the occupation cache directly.
Setting `reweight = 1` keeps an independent running amplitude even on these
systems. The weight compares a fresh amplitude for the sampled occupation
with the running amplitude. For first-step Power-Lanczos, each sample
retains its own weight in the support test, the moments and the mode 2
Green functions. This also applies to repeated occupations and split
chains. Guide sampling uses the full amplitude and requires `reweight = 0`.

## Verified models

The strict public integration gate compares the first 10 SR steps against
committed C-mVMC references.

| Fixture | Mode | Coverage |
|---------|------|----------|
| `heisenberg_chain_real` | real | spin-only Hamiltonian, real Slater |
| `heisenberg_chain_cmp` | complex | complex orbital path |
| `heisenberg_chain_fsz` | FSZ/general orbital | individually tracked spin path |
| `hubbard_chain_real` | real | charge fluctuations with Gutzwiller/Jastrow |

A broader C ctest-equivalent gate covers supported standard fixtures and
`GeneralRBM_cmp` with C's `ref_mean.dat` / `ref_std.dat` acceptance rule.

## MPI scope

Sample-parallel MPI supports:

- direct SR (`NSRCG = 0`) with `NSplitSize >= 1`;
- multiple OptTrans sectors for spin-conserving or general orbitals;
- standard SR-CG (`NSRCG = 1`) with `NSplitSize = 1`.

Each rank reduces the active overlap matrix (two columns for SR-CG) and
energy derivative sums together, in chunks of up to 2²⁰ entries as in C.
MPI implementations may change the summation order with message length.

Smoke gates cover rank0-only output, comm0 reductions, direct-SR
`NSplitSize/NStore` self-consistency, standard-projection self-consistency, and
one-step `NSRCG = 1` C-reference behavior under `mpiexec`.

## Rejected combinations

The following combinations are intentionally rejected in this release:

- `NSplitSize > 1` with SR-CG;
- `RescaleSmat != 0` without `NSRCG = 1`, and SR-CG with `DSROptStepDt < 0` (C 1.4.0);
- `NVMCCalMode = 0` with `NSROptItrStep < 1`, or `NSROptItrSmp` outside
  `[1, NSROptItrStep]` (C 1.5);
- FSZ spin projection. Ordinary fixed-number runs warn and reset `NSPGaussLeg > 1` to 1.

These rejections avoid silently mixing unsupported stochastic or MPI semantics
with C-compatible paths.

## Timer output

Set `MVMC_C_TIMER=1` to write C-compatible section timing data:

```bash
MVMC_C_TIMER=1 julia --project=@. examples/heisenberg_chain_real.jl
```

The timer writes `zvo_CalcTimer.dat` in the output directory.
