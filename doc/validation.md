# Review validation, MadGraph tests and timings

[Documentation](README.md) · Run commands from the repository root.

## Validation and timing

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
