# Review validation, MadGraph tests and timings

[Documentation](README.md) · Run commands from the repository root.

## Randomized MadGraph validation in 0.7.9

The [runner](../validation/amplitudes/randomized.py) generates small
unbroken models, or reads your own specifications. For every model it
compiles the Lagrangian, exports a component UFO and builds fresh MadGraph
standalone C++ code. Run from a source checkout with QFTGen installed,
NumPy, GNU Make, a C++ compiler and a working MadGraph installation.
This optional runner lives in the repository's validation directory.

### Run and replay

```bash
python -m pip install numpy
MG5=/path/to/MG5_aMC/bin/mg5_aMC
python -m validation.amplitudes.randomized "$MG5" --seed 79 --models 6 --channels 4 --points 3 --report outputs/random.json
python -m validation.amplitudes.randomized "$MG5" --replay outputs/random.json --case 1 --report outputs/replay.json
```

Choose a new report path each time. The runner replaces its own checkpoint
after each model. The JSON contains each specification, zero restrictions,
UFO leg order, parameter cards, physical momenta, results and errors.
Case indices start at zero. Replay regenerates the UFO and C++ using
the saved legs, cards and momenta. Omit `--case` to replay the whole report.
For a failure before point generation, replay retries model preparation
with the saved seed. Use the same software versions to reproduce a run.

### Test a YAML model or sample a dataset

```bash
python -m validation.amplitudes.randomized "$MG5" --spec examples/spin_scattering.yaml --channels 3 --points 2 --report outputs/yaml.json
python -m validation.amplitudes.randomized "$MG5" --database models.sqlite --models 10 --seed 79 --channels 2 --points 3 --report outputs/sample.json
```

The SQLite sampler opens the database read-only and selects model IDs
without replacement. It recompiles only the selected specifications
with the current checkout. It does not check the integrity of stored
Lagrangian or UFO blobs. Each case records its source `model_id`.
Use a small sample first. A large multiplet can make vertex enumeration,
symbolic squaring and C++ compilation expensive. The runner processes
one model at a time and removes temporary build products.

### What gets checked

- The default generator cycles through U(1), SO, SU, two U(1) factors,
  USp(4) and SU × U(1). It varies ranks where applicable, representations,
  charges and field choices within these templates. It imposes no
  phenomenology or anomaly filters.
- The runner enumerates contact vertices and pairs of cubic vertices
  joined through conjugate particles. It crosses them into candidate
  two-body scattering processes, then samples without replacement across
  spin categories. The channel count is an upper bound. An allowed
  diagram can still cancel in the total amplitude.
- Each point uses a randomized parameter card with positive masses and
  on-shell momenta above threshold. The symbolic result includes initial
  spin averages and the identical-final factor. Component indices are
  fixed. For fermion channels both spinor bases must give identical
  symbolic contributions before comparison to MadGraph.
- The numerical test uses relative tolerance $10^{-8}$ and absolute
  tolerance $10^{-12}$. Exact zero on both sides is counted separately.
  Mismatches retain the weighted expression. Model, channel and point
  errors and unrun points are reported separately. Any failure or a run
  with no nonzero passes returns a nonzero exit code.

### Recorded run

[Seed 79 results](../validation/amplitudes/randomized_results.json) cover
U(1), SO(4), SU(3), U(1) × U(1), USp(4) and SU(3) × U(1) with
MadGraph 3.8.1. Of 72 points across 24 channels, 63 agreed at nonzero
values and nine were zero in both engines. The largest relative
difference at a nonzero point was $7.67\times10^{-15}$ or less.
There were no mismatches or execution errors.

This checks the two amplitude calculations using a shared vertex source.
A missing interaction in both the UFO and the symbolic rules could pass
undetected. Sampling these models cannot establish correctness for an
entire dataset. See the independent vertex checks below.

## Independent vertices and amplitudes in 0.7.4

The [recorded run](../validation/amplitudes/results.json) compared two fresh
UFO packages with independently written tree-level expressions. All 35
symbolic coupling coefficients across 21 vertices agreed. MadGraph 3.8.1
standalone C++ agreed at all 81 numerical points. The largest relative
difference was about 1.92 × 10⁻¹⁵.

### Reproduce the checks

Run from the repository root with QFTGen installed. NumPy is an optional
validation dependency. The first command after installation replays the
stored numbers and checks fresh vertex exports. The second regenerates the
amplitudes and requires MadGraph, GNU Make and a C++ compiler.

```bash
python -m pip install numpy
python -m unittest discover -s tests -p test_amplitudes.py -v
python -m validation.amplitudes /path/to/MG5_aMC/bin/mg5_aMC --report amplitudes.json
```

The [benchmark models](../validation/amplitudes/models.py) use a real
singlet S in each theory. The U(1) model has a charge-one Dirac fermion D
and a charge-three complex scalar H. The SO(3) model has a Majorana vector
multiplet N. Both theories are unbroken. The exporter sets singlet tadpoles
to zero with the diagonal option. The masses are positive and widths vanish.

| Report label | Process | Sensitive to |
|---|---|---|
| DD_SS | D and anti-D → S S | Chiral Yukawa and scalar exchange |
| DD_VV | D and anti-D → V V | Abelian fermion charge |
| HH_SS | H and anti-H → S S | Portal contact and exchange interference |
| HH_VV | H and anti-H → V V | Charged scalar exchange and seagull |
| NN_SS | N₁ N₁ → S S | Majorana Yukawa normalization |
| NN_NN | N₁ N₁ → N₁ N₁ | Relative signs of s, t and u exchange |
| NN_VV | N₁ N₁ → V₁ V₁ | Off-diagonal Majorana gauge coupling |
| VV_WW | V₁ V₁ → V₂ V₂ | Non-Abelian cubic and quartic gauge terms |
| SS_SS | S S → S S | Scalar factorials and interference |

The [vertex check](../validation/amplitudes/vertices.py) differentiates
explicit scalar potentials and uses hand-derived gauge and Yukawa rules.
It compares the new UFO's particle lists, Lorentz labels and symbolic
coupling expressions. The [numerical reference](../validation/amplitudes/reference.py)
uses explicit Dirac spinors, charge conjugation and transverse polarizations.
It does not read QFTGen vertex tables or MadGraph wavefunctions.

The [runner](../validation/amplitudes/__main__.py) sends the same on-shell
momenta to the reference and the [C++ driver](../validation/amplitudes/driver.cpp).
The three (energy in GeV, cosine of scattering angle) pairs are (490, −0.64),
(760, 0.17) and (1100, 0.81). Three parameter cards exercise real, complex
and purely imaginary Yukawas. Each result is spin averaged with a factor
of 1/2 for identical final particles. No sum over gauge components is implied.
The tolerances are 10⁻⁹ relative and 10⁻¹³ absolute.

These benchmarks test selected component UFOs. They do not establish
general amplitude equivalence, validate all possible Lorentz structures,
or cover loops, broken phases or native colour. No independent external
Lagrangian-to-vertex generator is used in this suite.

See [operator basis conversion](basis.md) for the exact 0.7.3.1 maps and normalization conventions.

## Extended AutoEFT comparison in 0.7.3

From a source checkout, run the nine models against the [archived AutoEFT
outputs](../validation/autoeft/extended/raw). This step uses the standard
QFTGen dependencies.

```bash
python -m validation.autoeft.extended --report comparison.json
```

QFTGen and AutoEFT 1.0.1 agreed on all 18 model and dimension combinations.
The [report](../validation/autoeft/extended/results.json) compares 60 distinct
field contents within these models, including conjugate orientations. It
counts 10 scalar cubics and 285 quartics and Yukawa operators across the suite.

| Model | Dimension 3 | Dimension 4 |
|---|---:|---:|
| Three U(1) factors, two Dirac flavours and one Majorana field | 2 | 21 |
| SU(3) triplet scalar and three triplet Weyl flavours | 0 | 19 |
| Two SU(2) doublets with U(1) charge | 0 | 10 |
| Two real singlets and three Majorana singlets | 4 | 29 |
| SU(2) × SU(2) bifundamental and two fermion families per factor | 0 | 22 |
| SU(2) scalar and fermion quartets with a singlet | 2 | 10 |
| Four SU(4) fundamental scalars | 0 | 138 |
| SU(5) with two copies of 10 and conjugate 5 fermions, plus a 5 scalar | 0 | 15 |
| SU(2) real triplet, singlet and three Weyl doublets | 2 | 21 |

The [QFTGen inputs](../validation/autoeft/extended/qftgen.yml) and
[AutoEFT inputs](../validation/autoeft/extended/models) are written separately.
The comparison groups QFTGen's explicit flavour slots by species and adds a
conjugate orientation only when the compiler requests it. A Majorana field
maps to one left Weyl field. A Dirac field maps to DL and DRc. The comparison
checks every field multiset, including unexpected or missing entries. For
example, two identical SU(2) Weyl doublets from three generations give three
antisymmetric flavour pairs with a singlet and six symmetric pairs with a triplet.

These are operator counts before field redefinitions. We restrict the test
to scalar cubics, scalar quartics and Yukawa interactions. AutoEFT's family
enumeration starts at three fields, so masses, tadpoles and kinetic terms
are outside this comparison. The test covers SU(N), U(1) and singlets.
It does not compare contraction coefficients, UFO vertices or physical rates.

### Rebuild with AutoEFT

Use a separate environment with SageMath, AutoEFT 1.0.1 and FORM on PATH
(or set AUTOEFT_PATH to the directory containing the FORM executable).
Run the first command with that environment's Python, then the second
with QFTGen's Python. The destination directory must be new.

```bash
python -m validation.autoeft.extended.generate fresh-autoeft
python -m validation.autoeft.extended --reference fresh-autoeft --report fresh.json
```

The recorded run used Python 3.13, SageMath 10.10 and FORM reporting 5.0.
The [generator](../validation/autoeft/extended/generate.py) copies AutoEFT
into a temporary directory. In that copy it converts two Sage permutation
signs to Python integers before multiplication with Python fractions.
Without these casts, Python raised a TypeError during Lorentz reduction.
The script checks the resulting source hash and leaves the installed
package untouched. A second generation reproduced all 78 archived YAML
files byte for byte. The earlier SM comparison uses separate upstream
[AutoEFT 1.0.0 outputs](../validation/autoeft/README.md).

## PyLie contraction comparison in 0.7.2

Run the following command from a source checkout after installing QFTGen.

```bash
python -m validation.pylie --report comparison.json
```

The [validator](../validation/pylie/__main__.py) uses the [archived PyLie matrices
and contractions](../validation/pylie/reference.json) and the [SageMath counts](../validation/sagemath/reference.json).
This takes several minutes and requires neither external package. It reports
ordered and symmetrized ranks for each of the 71 channels. A nonzero exit
status indicates a failed comparison or an input or alignment error.

The 0.7.2 run passed all 142 comparisons. Across these cases, 89 ordered
singlets yielded 42 independent contractions after projection. For example,
the SU(3) adjoint fourth power has eight ordered singlets and one symmetric
singlet. The SU(2) septet fourth power has seven and two respectively.
See the [per-channel rank report](../validation/pylie/results.json).

### How the comparison works

1. Use the same [representations and field combinations](../validation/sagemath/cases.py)
   as the SageMath suite. PyLie uses reversed G₂ labels. Spinor representations
   use PyLie's orthogonal Lie algebra with the spinorial Dynkin labels.
2. [Align the generators](../validation/pylie/alignment.py) using a fixed defining
   representation basis for each family. Express QFTGen's anti-Hermitian
   generators in the PyLie basis. Solve the linear intertwining equations in
   each higher representation and verify every generator equation exactly.
   No contraction coefficients enter this step.
3. Pull each PyLie multilinear form back to QFTGen coordinates. For the five
   product cases, take outer products of single-factor tensors, then exchange
   all indices of each repeated field together.
4. Compute the exact ranks of the QFTGen basis, the PyLie basis and their union.
   Each must equal the SageMath singlet multiplicity. Repeat after averaging
   over identical scalar slots. Projected PyLie vectors may become dependent
   or vanish. The QFTGen result must already be an independent basis.

This comparison allows arbitrary nonzero rescalings and changes of basis
inside each invariant space. It does not fix a preferred normalization,
validate a particular coupling convention or check Lorentz or UFO vertices.
The checks use the invariant solver with explicit scalar slots.

### Regenerating the PyLie archive

The source is [PyLie in PyR@TE](https://github.com/LSartore/pyrate/tree/04b219c2016f3fc4f2371d72607edc26a7e06364/src/PyLie).
The [generator](../validation/pylie/generate.py) checks the source hashes for
`PyLie.py` and `Math.py`. The archive was generated using Python 3.12,
NumPy 2.3.5 and SymPy 1.14.0. Use a separate environment for regeneration
if your installed versions differ.

```bash
git clone https://github.com/LSartore/pyrate.git ../pyrate
git -C ../pyrate checkout 04b219c2016f3fc4f2371d72607edc26a7e06364
python -m pip install numpy==2.3.5 sympy==1.14.0
python -m validation.pylie.generate ../pyrate fresh.json
python -m validation.pylie --reference fresh.json --report comparison.json
```

PyLie supplies ordered invariants with its optional symmetrization disabled.
The generator divides each vector by its first nonzero coefficient to remove
a common normalization factor. The archived sparse indices are zero-based.

## SageMath cross-check in 0.7.1

SageMath 10.10 and QFTGen 0.7.1 agreed on all 29 representation dimensions
and reality classifications. They also agreed on all 71 channels, including
five product-group cases, before and after projection. The validator tried
each representation as a single real scalar and as a single Majorana field.
All 58 declarations were accepted or rejected consistently with the indicator.
For accepted fields it also checked the dimension and reality of the generators.

| Scalar slots | Ordered singlets | Identical-slot projection |
|---|---:|---:|
| SU(2) septet, fourth power | 7 | 2 |
| SU(3) adjoint, fourth power | 8 | 1 |
| Spin(10) 16 × 16 × 10 | 1 | 1 |
| G₂ 7 × 7 × 14 | 1 | 0 |
| SU(2) × SO(5) (2,5), second power | 1 | 0 |
| SU(2) × USp(4) (2,4), second power | 1 | 1 |

From the repository root, recompute the QFTGen side against the
[archived SageMath output](../validation/sagemath/reference.json).

```bash
python -m validation.sagemath --report comparison.json
```

This command uses the standard QFTGen dependencies. A mismatch or missing
case produces a nonzero exit status. The comparison can take several minutes
because it constructs explicit generators and solves for invariant tensors.

To regenerate the reference independently, run the first command with
SageMath and the second with QFTGen. If Sage is installed as a Python
library, replace `sage -python` with that environment's Python interpreter.

```bash
sage -python -m validation.sagemath.generate fresh.json
python -m validation.sagemath --reference fresh.json --report comparison.json
```

Both programs read the [case definitions](../validation/sagemath/cases.py).
The [Sage program](../validation/sagemath/generate.py) imports no QFTGen code.
It uses Weyl characters in Dynkin coordinates. The [QFTGen program](../validation/sagemath/__main__.py)
constructs matrices and solves the invariance equations. Each representation
row stores the dimension and Frobenius–Schur indicator. QFTGen infers the
indicator from the number of symmetric singlets minus the number of
antisymmetric singlets in the tensor square of the irreducible representation.
The values +1, 0 and −1 denote real, complex and pseudoreal representations.

Each channel row records two singlet multiplicities. The first treats all
slots as distinguishable. The second symmetrizes all occurrences of each
identical scalar. In a product group, two alternating contractions can combine
to survive the simultaneous exchange of both index sets. For example, a
single SU(2) doublet has no symmetric singlet bilinear, while a (2,2) of
SU(2) × SU(2) has one.

These are selected representation and multiplicity checks. They do not
compare coefficient arrays, classify theories up to field redefinitions,
or test the UFO exporter.

## Independent checks in 0.7.0

Run these commands from a source checkout after installing QFTGen.

```bash
python -m validation.physics --seed 700 --random 100 --report results.json
python -m validation.physics --model examples/fermions.yaml
python -m unittest discover -s tests -v
```

The [recorded run](../validation/physics/seed700.json) passed 10 fixed cases and
100 seeded random cases. Of 3,531 candidate field combinations, 2,152 were
forbidden. The other 1,379 combinations gave 1,436 independent operators,
including 241 fermion masses and Yukawa interactions. Each operator counts
once across the two tensor formats. A required Hermitian conjugate is included
in the same operator. These counts precede field redefinitions.

The [reference counter](../validation/physics/characters.py) reads field declarations
directly. It builds characters from weight lists, takes symmetric powers for
identical slots, and extracts the constant term after multiplication by the
Weyl denominator in its product form. The two left Weyl fields have a symmetric
internal contraction because the Lorentz epsilon and Grassmann interchange
each contribute a minus sign. Discrete charges are reduced modulo the group
order. The counter uses no QFTGen generators or invariant solver.

The [tensor checks](../validation/physics/checks.py) expand each emitted operator,
apply each continuous generator to every leg, and test the sum for zero.
They check exchange symmetry, Hermiticity of self-conjugate scalar tensors,
conjugation flags, dimensions, factorials, spinor labels and the chiral
matrix identity relating the two conventions. For each field combination,
each basis and the union of both bases must have the predicted rank.
The generator action uses QFTGen's matrices. These checks do not establish
all representation conventions or equivalence of complete amplitudes.

The fixed suite includes repeated SU(2) factors and multiplets, higher SU(2)
representations, an SU(3) adjoint, a G₂ fundamental, chiral Abelian charges,
and gauge singlets. The random sampler uses two to four fields, optionally
adding a U(1) factor or a cyclic group of order two or three. Repeated draws
are possible. This is a bounded regression sample.

Use small models that fit expanded mode. The counter covers U(1), cyclic
charges, SU(N), SO(N) for N ≥ 3, USp(2n) for 2n ≥ 4, and G₂ with named
singlet, defining, conjugate and adjoint representations. Dynkin input is
limited to SU(2). Unsupported input, size limits and disagreements produce
a nonzero exit status. The report includes the input specification for
each failure. Save its `spec` object as JSON to rerun it with `--model`.

### Optional Majorana UFO checks

```bash
python -m validation.physics.madgraph /path/to/MG5_aMC/bin/mg5_aMC
```

MadGraph 3.8.1 passed three Ward checks and one permutation check for an
SO(3) Majorana triplet N and a real scalar singlet S. The script exports
a fresh UFO with diagonal restrictions, including a zero singlet tadpole.
It checks two gauge-boson fusion channels into Majorana pairs, associated
scalar production from a gauge boson and N, and permutations of NN → SS.
These are selected tree-level checks. MadGraph samples phase-space points,
so numerical residuals can vary.

## Earlier benchmarks

MadGraph 3.8.1 passed six check brs tests, three per example. These are
tree-level Ward tests. They do not check every vertex. The triplet model
sets its singlet tadpole to zero in the UFO. The triplet example shrank
from 189 to 15 vertex records, the adjoint example from 333 to 8. The
commands below generate fresh benchmark databases.

    python3 bench61.py 10000 2 my_timings
    python3 bench61.py 1000 2 my_factor_timings factorized

Use fresh output directories. Each invocation generates two databases
using seed 12345, cold then shared disk cache, and compares all rows.
The production configuration defers UFO generation and omits anomaly
checks. The 10,000 accepted models had distinct structural fingerprints,
95,115 operators in total and 21,905,408 SQLite bytes. Generation took
57.58 s and 68.33 s with two workers in this environment. All 10,000 used
expanded tensors in auto mode. On the first 1,000 models, forced factorized
mode and auto agreed on every fingerprint, operator and parameter count.
This small-model workload does not predict large multiplet performance.
Cold and warm timings are individual observations under variable load.
The benchmark is not a claim of physical inequivalence after field redefinitions.

## Scope of the dictionary tests

Source: https://arxiv.org/abs/1711.10391, Tables 1 and 2. File coverage32.csv
contains single-multiplet results, with timing in seconds, including gauge
groups but no SM matter. The published list contains 19 scalars and 13
fermions. Review1, Review2, Review4 and ReviewTriplet are extra assignments
using the alternate hypercharges supplied in the review, keeping the 6.
They are not additional entries of the published dictionary. The PhiOctet
file is the (8,2,1/2) scalar. Neutral Dirac declarations allow additional
Majorana masses in the absence of a fermion-number symmetry.

With Q a colour fundamental, a sextet is [2,0] and its conjugate [0,2].
Conjugating a multiplet reverses both the hypercharge and the colour
representation. Check tests/test_higher.py for explicit SM coupling tests.
These tests do not establish matching to SMEFT Wilson coefficients.

## MadGraph tests

The engine has been tested with selected unbroken component processes in
MadGraph 3.8.1. See validation/ for the benchmark tables and reproduction
scripts. No universal compatibility guarantee is implied. MadGraph and
gfortran are separate programs and are not dependencies of the compiler.
Use a fresh output directory with
an identifier such as MyQED. Each UFO is self-contained and uses only the
Python standard library. The symbolic compiler always retains the full
mass terms, tadpoles and kinetic mixing in the JSON and TeX. --diagonal
applies to the UFO only.

    qftgen examples/sm1.yaml --ufo OneGen -o unbroken.json
    qftgen benchmarks/12_product.yaml --diagonal --ufo FiveFactors -o product.json
    python3 -c "import FiveFactors as m; print(len(m.all_vertices))"

For an optional local check with a separately installed MadGraph5_aMC:

    python3 check_mg5.py /absolute/path/to/bin/mg5_aMC

This script invokes MadGraph to import a temporary QED portal model and
generate standalone matrix code for fermion-antifermion annihilation into
two gauge bosons. It checks for the matrix source file. It evaluates
the matrix element at one point. Use trusted local software and model files.
