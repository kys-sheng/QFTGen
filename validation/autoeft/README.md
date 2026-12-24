# QFTGen 0.6.1 and AutoEFT cross-check

Run in this directory with Python 3.10+ and the two QFTGen dependencies.

    python3 -m pip install "sympy>=1.14" "PyYAML>=6"
    python3 run.py

run.py imports the checked-out QFTGen source. The CSVs are regenerated.
This SM benchmark uses upstream data. The frozen YAMLs are actual upstream AutoEFT
1.0.0 output, in the all-left convention with three generations and one
Higgs doublet. No additional baryon-number restriction was imposed.
The operator counts include distinct Hermitian-conjugate orientations.
They are not counts of free physical parameters after field rotations.

## What was checked

* dimension6.csv — all_d6.py independently enumerates dimension-six field
  multisets without derivatives. It prunes by charge, triality and doublet
  parity. For each factor it calls the ordered QFTGen singlet solver.
  Auxiliary SU(2) factors implement the two complexified Lorentz spin
  representations. Spinors transform as doublets and chiral field strengths
  as triplets. The adapter traces simultaneous permutations, multiplying
  by fermion signs and three per fermion flavor cycle. It compares the
  full dictionary, including absence of extra nonzero types, to the files
  in d6. There are 64 nonzero field contents with 2,962 operators.
* derivatives.csv — derivatives.py covers the two four-point kinematic
  families present in the reference. For opposite-chirality fermions plus
  two scalars, massless EOM and total momentum conservation leave one
  insertion antisymmetric under scalar exchange. For four scalars the
  Mandelstam variables span the permutation representation of three
  pairings modulo s+t+u=0. QFTGen supplies the internal invariant spaces.
  These 8 comparisons give 81 + 2 operators. This is a restricted analytic
  adapter, not general EOM/IBP reduction or a completeness proof for derivative
  families. With the previous 64 types, all 72 published counts agree.
* results.csv — validate.py tests the exact gauge coefficient arrays for
  18 one-dimensional invariant spaces across dimensions 5 through 8.
  It reads the SU(2) epsilon contractions and permutation matrices, uses
  epsilon to identify conjugate doublets, and uses the SU(3) exterior-square
  identity to reduce the unique triplet-antitriplet contraction to a delta.
  The two-spinor factor is the unique antisymmetric bilinear. It checks
  support and proportionality over all 134 flavor assignments using solve.
  The last column gives the relative normalization for the last assignment
  after the basis conversion. Overall signs or factors are conventional.
  This test overlaps the dimension-six counts. Do not add them together.
* four.py separately checks the flavor symmetry multiplicities for four
  all-left four-fermion files, including LQQQ. The output is in run.log.
* dress.py is indirect. For both production compiler modes it multiplies
  each of the 27 Yukawas and the Higgs quartic by H-dagger H and the
  quadratic by its square, symmetrizes and checks the resulting tensors
  against dimension-six output. It does not independently check the
  renormalizable coupling values, signs, factorials, kinetic terms or UFOs.

The adapters do not extend the QFTGen CLI. This comparison does not certify
all higher-dimensional Wilson coefficients, all operator tensors, non-SM
models, SO/Spin or exceptional-group representations.

## Provenance

https://gitlab.com/auto_eft/eft-bases/-/tree/a0b39bf5b6429347f5c330348ea04a647065db94/all-left_sm-eft

The d6 directory is the upstream 6/basis tree. four contains copies of its
4/4psi files. reference contains selected YAMLs with their original relative
paths in the all-left_sm-eft tree. The upstream MIT license in reference/LICENSE
applies to the AutoEFT files throughout this archive.

AutoEFT methodology and conventions
https://arxiv.org/abs/2309.15783

For the separate nine-model comparison generated locally with AutoEFT 1.0.1,
see the [extended validation guide](../../doc/validation.md).
