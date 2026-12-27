# Input Files

[日本語](../ja/input_files.md)

Julia-mVMC reads C-mVMC expert-mode `.def` files. The entry point is
`namelist.def`, and paths listed there are resolved relative to the directory
containing `namelist.def`.

This page summarizes the current v0.5.0 support status, which includes partial
C mVMC 1.5.0 compatibility. For detailed input syntax and keyword definitions,
see the C-mVMC manual:
[Input files for Expert mode](https://issp-center-dev.github.io/mVMC/docs/expert.html)
and [Input files for Standard mode](https://issp-center-dev.github.io/mVMC/docs/standard.html).

## Standard mode

Run `julia --project=. tool/vmcdry.jl stan.in` to generate Expert files and
`geometry.dat` with Julia. The generator replaces files in the current working
directory. Use `MVMCExpertModeParsers.generate_standard_inputs("stan.in"; output_dir="inputs")`
to choose a directory. To generate files and solve, use `tool/vmc.jl -s stan.in`.
This honors `MVMC_150_DRY_BIN` and `vmcdry.out` on PATH before using Julia.

The standalone `tool/vmcdry.jl` accepts `-v` or `--version`. Like C
`vmcdry.out`, it can write files that need editing before a calculation.
For example, a complex transfer with real parameters or a spin-changing
`InterAll` at fixed `2Sz` will fail the solver's input checks. The Julia
function checks these combinations before writing by default. Pass
`check_hamiltonian=false` to generate the same files as the standalone tool.

Standard input accepts double quotes and spaces in keywords and names.
For example, `model = "Fermion Hubbard"` and `lattice = Square Lattice`
select the Hubbard model on a square lattice. Spaces in `CParaFileHead`
are removed, so `"My Params"` gives `MyParams`. Use decimal integers for
site counts and iteration counts. As in StdFace, integer fields read only
the leading signed digits, so both `L=4.75` and `L=4e2` select length 4.
Julia also accepts `#` and `//` comments at the end of a line.

Julia warns when StdFace accepts a keyword but leaves it unused for the
selected model and lattice. Examples include Wannier90 cutoffs on a square
lattice, `phase2` in a planar model and `J2''` on kagome. Remove the listed
keywords to suppress the warning. Unknown names, incompatible parameters
and conflicting shared and directional couplings still raise errors.

For chains, ladders and planar lattices, run `gnuplot lattice.gp` to check
site numbers and bonds across periodic boundaries. Kondo labels refer to
itinerant sites. Three-dimensional and Wannier90 inputs produce `lattice.xsf`
with cell vectors and site coordinates for XCrySDen.

The native generator supports Hubbard chains with even `nelec` (or `ncond`),
`Lsub` dividing `L`, hopping and density interactions through third neighbors,
`U`, `mu`, a boundary angle `phase0` in degrees and `ComplexType`
of 0 or 1. Use negative `NMPTrans` for antiperiodic signs.

`OutputMode` defaults to `correlation`. Use `none` to omit Green functions.
Use `full` (also `all` or `raw`) to include every one-body operator and
every ordered pair of these operators. This excludes hopping between
distinct localized spins. For a Hubbard model with N sites the two-body
file contains 16 N⁴ rows. Use a general orbital model for spin-changing
matrix elements. The antiparallel solver uses the spin of the annihilation
operator for both indices of a one-body measurement, as in C mVMC.

For complex hopping, specify the real and imaginary parts separated by
a comma. For example, `t = 1, 0.25` sets the forward hopping to
`1 + 0.25im` and the reverse hopping to its conjugate. A hop across a
boundary gains the phase for that direction on each crossing. Only an
antiperiodic boundary affects the signs in the orbital and translation
tables. Set `ComplexType = 1` if the Hamiltonian has imaginary coefficients.

For a spin-1/2 chain set `model = "Spin"`, specify `2Sz` and omit
`nelec`. Use `J`, `J'` and `J''` for exchange through third neighbors.
For a Kondo chain set `model = "Kondo"`, use `J` for the on-site coupling
and set `nelec` to the conduction electron count. The sum of `L` and
`nelec` must be even. A single Kondo cell with `L = 1` and `nelec = 1`
has two sites in the generated input, a local spin at site 0 and an
itinerant site at 1. Both models accept XXZ couplings with equal `Jx`
and `Jy` and a separate `Jz`. Use `h` for a longitudinal field.

A `ladder` has `W` legs and `L` rungs. The width is open. Use `phase0`
and `Lsub` along its length. Sites are numbered by leg within each rung.
Use directional couplings, for example `J0` on rungs, `J1` and `J1'` along
legs at distances one and two, and `J2` and `J2'` on the forward and
backward diagonals. The same suffixes apply to `t` and `V`. StdFace in C
mVMC 1.5.0 rejects unsuffixed `J`, `t` and `V` on ladders. This also rules
out a nonzero on-site Kondo exchange in Standard mode on this lattice.

For a square (`square`, `tetragonal`) or triangular (`triangular`) lattice,
use `W` and `L` to set the dimensions. The site index is `w + W*l` with zero-based coordinates.
Use `phase0` for the W boundary and `phase1` for L. Both are in degrees.
The same three models are available. Kondo uses `W*L` local spins,
followed by the itinerant sites.

The variational cell defaults to the whole lattice. If you specify either
`Wsub` or `Lsub`, the other defaults to 1. Each must divide its corresponding
dimension. The upper limit on `abs(NMPTrans)` is `Wsub*Lsub`. Use `t` for
uniform nearest-neighbor hopping or specify `t0` (W), `t1` (L) and, for
triangular lattices, `t2` (W minus L) individually. The same convention
applies to `V` and the spin model's `J`. Use primes for more distant bonds.

For `honeycomb` and `kagome`, `W` and `L` count unit cells. Each cell has
two or three sites, respectively. Number sites within each cell first,
then advance along W and finally L. For example, a `2 × 3` honeycomb
lattice has 12 spins. Use `model = "SpinGC"` with `J0x = -1`, `J1y = -1`
and `J2z = -1` for the isotropic Kitaev model. Honeycomb supports bonds
through the third neighbor and kagome through the second. Momentum
projection translates whole cells, preserving the site within the cell.

For a skew periodic box, specify its two vectors in lattice coordinates
as `(a0W, a0L)` and `(a1W, a1L)`. Omit `W` and `L`. For example, `(2, 2)`
and `(-2, 2)` enclose eight cells. Boundary angles follow these vectors.
To use a skew variational cell, append `sub` to the component names.
Unspecified components inherit the corresponding full-box components.
Each full-box vector must be an integer combination of the two variational
cell vectors. The upper limit on `abs(NMPTrans)` is the absolute value
of their determinant.

Planar lattices also accept `Height` and `Hsub`. For a rectangular
variational cell, setting any of `Wsub`, `Lsub`, `Hsub` sets the other
unspecified lengths to 1. The limit on `abs(NMPTrans)` then becomes
`Wsub*Lsub*Hsub`. All three axes are available for sublattice vectors.

Use `Height=1` for ordinary planar models, chains and ladders. With a
larger height on square, triangular, honeycomb or kagome lattices, mVMC
1.5.0 assigns local terms to every cell but repeats the bonds at height
zero. Julia warns about this convention and rejects skew boxes that lack
a height-zero representative for a bond source. For bonds along all three
axes, choose a three-dimensional lattice.

For `orthorhombic` (`cubic`), `fco` (`fcc`) and `pyrochlore`, specify
`W`, `L` and `Height` in unit cells. Use `Wsub`, `Lsub` and `Hsub` for the
variational cell. In a skew box, supply three vectors with W, L and H
components, from `a0W` through `a2H`. The third boundary angle is `phase2`.
Use `Hlength` to set the height scale in the geometry.

Orthorhombic lattices have three axial couplings, three pairs of face
diagonals and one shared body-diagonal coupling (`t''`, `V''` or `J''`).
Face-centered lattices use primitive vectors and two neighbor shells.
Pyrochlore has four sites per primitive cell. Its six nearest-neighbor
directions take a shared `J` or independent `J0`, `J1`, `J2`, `J0'`, `J1'`,
`J2'` for spins. The same suffixes apply to `t` and `V`.

Use `lattice = Wannier90` with a Hubbard or spin model. Julia looks for
`zvo_geom.dat` in the output directory first, then beside the Standard
input. The geometry fixes the lattice vectors, orbital count and
fractional centres. All matrices come from the same directory. Omit
`zvo_hr.dat` (hopping), `zvo_ur.dat` (Coulomb) or `zvo_jr.dat` (Hund)
to leave out those terms. Spin superexchange requires nonzero on-site
Coulomb integrals for both orbitals of each retained hopping.
The additional `wan2site.dat` maps zero-based sites to cells and orbitals.

To extract the geometry from [Wannier90 output](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/files/),
run `julia tool/wout2geom.jl seed.wout zvo_geom.dat` from the repository root.
Omit the output path to print the geometry. The converter keeps the lattice
units in the input and uses the reciprocal vectors to express the final
centres in fractional coordinates, including translations outside the unit
cell. Supply the hopping and interaction files separately. The optional
`--indexed` flag before the input adds the zero-based column from the
legacy shell script. Omit that flag for the three-column mVMC 1.5.0 reader.

Set `lambda` to scale both interactions or override it separately with
`lambda_U` and `lambda_J`. The magnitude thresholds `cutoff_t`, `cutoff_u`
and `cutoff_j` default to `1e-8`. Distance cutoffs `cutoff_length_t`,
`cutoff_length_u` and `cutoff_length_j` default to `-1`, `0.3` and `0.3`
in the geometry's length units. Nonpositive values disable the distance
test. Each integral also has a cutoff box whose vectors default to half
the periodic box vectors. Override components with e.g. `cutoff_t_a0W`.

For double-counting corrections, supply a spin-summed density matrix
`zvo_dr.dat` with the same block format as `zvo_hr.dat`. Missing translation
blocks contribute zero. The default `doublecounting = none` disables the
correction. Use `hartree_u` for the Coulomb shift, `hartree` to include
the Hund shift in a Hubbard model, or `full` to also correct hopping.
`alpha` ranges from 0 to 1 and defaults to 0.5.

Enabling the correction also writes `initial.def` with a density matrix
for ComplexUHF. Add `Initial initial.def` to a copy of the namelist for
UHF. The VMC optimizer skips this file during automatic restart discovery.
ComplexUHF reads numerical `ModPara` settings as floating-point values.
For integer settings, it discards the fractional part toward zero.
For example, `Ne 1.9` means one electron pair and `IterationMax 2e2`
allows 200 iterations. File header counts and site indices require integers.

Set `2Sz` to an allowed even integer to fix magnetization. The default
is zero for Hubbard and Kondo models. For `HubbardGC`, `SpinGC` and
`KondoGC`, omit `2Sz` to allow spin changes at fixed particle number.
Expert `NGrandCanonical` controls particle-number fluctuations separately.
For a nonzero `2Sz` or a GC model, omit `NSPGaussLeg` and `NSPStot`.
The generator adds `OrbitalParallel` and defaults to complex orbitals.
The alternative `OrbitalGeneral` file groups parallel parameters by spin.
The active `Orbital` and `OrbitalParallel` pair interleaves them.

To model spin flips, use a GC model or `2Sz = -1`. The transverse fields
`Gamma` and `Gamma_y` couple to the x and y spin components. For itinerant
electrons, StdFace drops each component whose half-field magnitude is below
`1e-12` before combining the two transfer entries. For localized spins it
applies that cutoff to the combined complex entry. This distinction also
applies to the two sets of sites in a Kondo lattice.

For the spin
exchange or on-site Kondo interaction, specify the diagonal components
`Jx`, `Jy`, `Jz` and any of `Jxy`, `Jyx`, `Jxz`, `Jzx`, `Jyz`, `Jzy`.
Unspecified components are zero. For a direction-dependent bond, put the
direction and primes before the axes, for example `J0x` or `J1'yz`.
A scalar `J` specifies isotropic exchange and excludes tensor components.
Generated spin-changing `InterAll` terms require unfixed magnetization.
Use `ComplexType = 1` when the generated coefficients have imaginary parts.

A short Hubbard chain example follows.

```text
model = "Hubbard"
lattice = "chain"
L = 6
Lsub = 2
nelec = 6
t = 1
U = 4
```

## Core files

In Expert `modpara.def`, legacy integer fields such as `Nsite`,
`NSROptItrStep` and `RndSeed` accept a floating-point number and truncate
toward zero. For instance, `Nsite 6.75` selects six sites. Use plain
integers to avoid losing a fractional part. Julia rejects nonfinite
numbers and values outside the signed 32-bit range after truncation.

`NVMCInterval` and `NVMCSample` require positive, integral values.
`NLanczosStep`, `NLanczosEstimatorMode` and `NLanczosSupportMode` also
require integral values. `NMPTrans` requires a decimal integer with no
extra fields.

| File / keyword | Purpose | Status |
|----------------|---------|--------|
| `namelist.def` | Lists all other input files | Supported |
| `modpara.def` (`ModPara`) | system size, sampling, SR settings, RNG seed | Supported |
| `locspn.def` (`LocSpin`) | local-spin site flags | Supported |
| `trans.def` (`Trans`) | hopping / transfer terms | Supported |
| `coulombintra.def` (`CoulombIntra`) | on-site Coulomb interaction | Supported |
| `coulombinter.def` (`CoulombInter`) | inter-site Coulomb interaction | Supported |
| `hund.def` (`Hund`) | Hund coupling | Supported |
| `exchange.def` (`Exchange`) | spin exchange | Supported |
| `interall.def` (`InterAll`) | general four-fermion interaction | Spin restrictions below |
| `pairhop.def` / `pairhopp.def` (`PairHop`) | pair hopping | Supported for non-FSZ and FSZ paths |
| `nbodyg.def` (`NBodyG`) | N-body correlation measurement | Supported; C 1.5 combination restrictions apply |
| `nbodyinterall.def` (`NBodyInterAll`) | N-body interaction | Supported with complex variational parameters and `NLanczosMode = 0` |
| `anomalousterm.def` (`AnomalousTerm`) | pair creation/annihilation Hamiltonian terms | Supported in grand-canonical runs |
| `anomalousg.def` (`AnomalousG`) | anomalous correlation measurement | Supported in grand-canonical measurement |
| `rangebf.def` (`BFRange`) and `bf.def` (`BF`) | BackFlow range and parameter groups | Supported on CPU, fixed particle number |
| `lstrans.def` (`LsTrans`) and `lsinterall.def` (`LsInterAll`) | independent Lanczos operator | Supported for the stabilized first step |
| `Lattice` + `Twist` | twist operator and boundary phases | Supported on CPU |

A VMC run needs both `ModPara` and `LocSpin`, including for itinerant systems.
Line two of `locspn.def` contains a label and the number of local spins.
After five header lines, give every site from 0 through `Nsite - 1` once,
in any order. The second field is 1 for a local spin and 0 for an itinerant
site. The flags must sum to the header count. Blank lines and separate
comment lines in this table are errors. Use `NExUpdatePath=2` when all
electrons are localized. Path 0 requires all flags to be zero.

After the five-line header, `NBodyG`, `NBodyInterAll`, `AnomalousTerm` and
`AnomalousG` skip blank lines and lines whose first non-space character is
`#`. Keep comments on their own lines. Even a zero-count `AnomalousTerm`
or `AnomalousG` file requires `NGrandCanonical = 1`. An `AnomalousG`
entry also requires `NVMCCalMode = 1`.

At fixed `2Sz`, each creation and annihilation pair in an `InterAll` or
`LsInterAll` row must preserve spin. This includes products in which the
two spin changes cancel. General orbitals with `2Sz = -1` allow spin
changes. Grand-canonical antiparallel pairing checks the total spin
change of the entire interaction.

## Variational-parameter and projection files

| File / keyword | Purpose | Status |
|----------------|---------|--------|
| `gutzwilleridx.def` (`Gutzwiller`) | Gutzwiller correlator indexing | Supported |
| `jastrowidx.def` (`Jastrow`) | Jastrow correlator indexing | Supported |
| `spinjastrowidx.def` (`SpinJastrow`) | spin-density Jastrow correlator | Supported with real parameters |
| `dh2.def`, `dh4.def` (`DH2`, `DH4`) | doublon-holon projection slices | Supported |
| `orbitalidx.def` (`Orbital`) | Slater orbital indexing | Supported |
| `orbitalidxgen.def` (`OrbitalGeneral`) | FSZ/generalized orbital indexing | Supported |
| `orbitalidxpara.def` (`OrbitalParallel`) | parallel-orbital block | Supported |
| `OrbitalAntiParallel` | anti-parallel pairing for grand-canonical runs | Supported |
| `qptransidx.def` (`TransSym`) | quantum-number projection symmetry | Supported |
| `opttrans.def` (`OptTrans`) | OptTrans mapping and weights | MPI splitting for direct SR, normal Green measurements and spin-conserving Lanczos |
| `updateweight.def` (`InUpdateWeight`) | relative weights for `NExUpdatePath = 2` updates | Supported |
| `initial.def` | initial variational parameters, including RBM triples | Auto-detected when present |
| `ChargeRBM_*`, `SpinRBM_*`, `GeneralRBM_*` | RBM layers and hidden/visible couplings | Supported; real RBM is supported on CPU |
| `InChargeRBM_*`, `InSpinRBM_*`, `InGeneralRBM_*` | RBM parameter overlays | Supported |

Every definition referenced in `namelist.def` must exist. Remove unused
RBM definitions when using general orbitals or update paths 4–6. A listed
RBM definition activates these restrictions even with no mapping rows.

RBM mapping sizes follow `Nsite` and the hidden counts `NneuronCharge`,
`NneuronSpin` and `NneuronGeneral`. Charge and spin layers use one visible
unit per site. The general layer uses one per site and spin. List each
visible unit in `PhysLayer`, each hidden unit in `HiddenLayer` and every
visible–hidden pair in `PhysHidden`. Then give one `index flag` pair per
declared parameter in file order. Whitespace can separate or split records.

In `Gutzwiller`, `Jastrow`, `SpinJastrow`, `DH2` and `DH4`, follow the
mapping table with `index flag` pairs. The flags apply in file order.
Use 0 to fix a parameter and 1 to optimize it. Whitespace and line breaks
both separate fields. Each class needs six pairs for `DH2`, ten for `DH4`
and one for each of the other three factors.

Choose either `Orbital` or `OrbitalAntiParallel` for antiparallel pairing.
Add `OrbitalParallel` for parallel spins. The parallel block always follows
the antiparallel block in parameter space, regardless of the order in
`namelist.def`. Use `OrbitalGeneral` on its own.

Most orbital files assign optimization flags in the order the `index flag`
pairs appear. Number them consecutively from zero to keep each label aligned
with its parameter. Antiperiodic `OrbitalGeneral` and grand-canonical
antiparallel pairing use the explicit indices. Write one pair per line and
include each index exactly once in those files.

With `NGrandCanonical 1`, write `NSPGaussLeg` and `NSPStot` as decimal
integers. For antiparallel pairing, every `2Sz` record must also contain
one integer, even if a later record overrides it. The fourth orbital
column is optional and ignored for periodic boundaries, but its value
must fit in a signed 32-bit integer. Antiperiodic boundaries require
this column and accept only `1` and `-1`.

## Measurement files

| File / keyword | Output | Status |
|----------------|--------|--------|
| `greenone.def` (`OneBodyG`) | `zvo_cisajs_*.dat` | Supported |
| `greentwo.def` (`TwoBodyG`) | `zvo_cisajscktalt_*.dat` | Supported |
| `greentwoex.def` (`TwoBodyGEx`) | `zvo_cisajscktaltex_*.dat` | Supported for verified PhysCal paths |

## `In*.def` overlays

`In*.def` files overwrite parameter values after `initial.def` is applied,
matching the C ordering `InitParameter -> ReadInitParameter ->
ReadInputParameters`. If both `initial.def` and an overlay provide the same
parameter, the overlay wins.

Supported overlays include `InGutzwiller.def`, `InJastrow.def`, `InDH2.def`,
`InDH4.def`, `InOrbital*.def`, `InOptTrans.def`, and RBM layer overlays.

The body contains `index real imaginary` triples. Unlike the optimization
flags, each triple updates the indicated zero-based index. A triple can
span lines, and multiple triples can share a line. When several files
update the same orbital, the last applicable keyword in this sequence wins
regardless of namelist order.

1. `InOrbital`
2. `InOrbitalAntiParallel`
3. `InOrbitalParallel`
4. `InOrbitalGeneral`

The parallel file covers both spins. The general file covers the entire
orbital vector, including any antiparallel and parallel blocks.

## SpinJastrow and Twist

The CPU solver supports real `SpinJastrow` parameters and the `InSpinJastrow` overlay.
Use `Lattice` together with `Twist` to measure the twist expectation value.

## RNG seed rule

`RndSeed` in `modpara.def` follows the C-parity rule:

| Value | Meaning |
|-------|---------|
| missing | C default `11272` |
| `0` | seed `0` |
| negative | time-derived seed |
| positive | that seed value |

Under MPI, Julia-mVMC also applies the C-compatible per-group offset.
