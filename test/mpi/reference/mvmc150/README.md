# Direct SR with stored derivatives and split chains

C mVMC 1.5.0 (`fbe4d1da`), Release build with MPI (MPICH), GCC 13,
OpenBLAS, GEMMT disabled, one BLAS and OpenMP thread per rank.

For each `<model>_<samples>_<mode>` prefix, copy
`test/integration/reference/<model>_chain_<mode>/inputs`.
In `modpara.def` set `NSplitSize 2`, `NStore 1`, `NSRCG 0`,
`NSROptItrStep 2`, `NSROptItrSmp 1`, `NVMCWarmUp 3` and
`NVMCSample <samples>`. From that copy run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mpiexec -n 4 vmc.out namelist.def initial.def
```

Use `output/zvo_out_001.dat`, `output/zvo_var_001.dat` and
`output/zqp_opt.dat` as the `_out.dat`, `_var.dat` and `_opt.dat` tables.
Only trailing horizontal whitespace was removed.
