# QFTGen 0.6.1

QFTGen turns a YAML specification of symmetries and fields into a symbolic
four-dimensional renormalizable Lagrangian in the unbroken phase. It includes
two- and four-component fermion expressions, exact invariant contractions,
tree-level UFO export and reproducible SQLite dataset generation.

## Quick start

Use Python 3.10 or later. Run from the repository root.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
qftgen --version
mkdir -p outputs
qftgen examples/portal.yaml --build --tex outputs/portal.tex -o outputs/portal.json
python -m unittest discover -s tests -v
python validation/autoeft/run.py
```

The AutoEFT comparison uses the [archived reference files](validation/autoeft/README.md)
and the checked-out compiler. The counting adapters are validation tools only.
The upstream MIT license in that directory applies to the reference data.
MadGraph, a TeX installation and SageMath are optional for the quick start.

## Repository layout

- [qftgen](qftgen) contains the Python library and command line interface.
- [examples](examples) includes the [12-field model](examples/repeated.yaml).
- [configs](configs) defines the database search spaces. Run
  `python bench61.py 10000 2 my_timings` to recreate the 10,000-model pilot.
- [benchmarks](benchmarks) and [dictionary32](dictionary32) contain model fixtures.
- [tests](tests) contains the Python regression suite.
- [validation](validation) includes checks, reference data and timing summaries.
  In [timing](validation/timing), timings10k and timings61 use auto mode
  on 10,000 and 1,000 models respectively. timingFactor forces factorization
  for the same 1,000-model sample.

The first ten commits import archived source releases. Each tag identifies
a recovered release snapshot. Commit timestamps reflect the import. The
main branch adds the validation suite and repository setup. Generated
databases, wheels, UFO packages and downloaded software are excluded.
Run `git tag --list` to inspect available versions.

## Optional native SU(3) color export

In each command the value of --color
is the name of one SU(3) gauge factor in the YAML file.

    qftgen examples/native.yaml --ufo MyTriplets --color C --diagonal -o triplets.json
    qftgen examples/native_octet.yaml --ufo MyOctets --color C -o octets.json
    python3 check_color.py /path/to/MG5_aMC/bin/mg5_aMC

Python users can pass color="C" to export_ufo. The database config accepts
a top-level color key for UFO generation, and extract --ufo accepts --color.
Use the same factor name in every family using that setting.
The default remains component export. Other gauge factors are expanded.
The recognized bases are singlets, defining triplets, conjugate triplets
and the real adjoint. Triplet fermions require vectorlike conserved Dirac
flow. Unsupported color structures or failed reconstruction stop the export.
The exporter starts with the existing component vertices. It checks every
color coefficient against an exact basis before emitting compact vertices.
Consequently --max-vertices applies BEFORE compression. This release does
not remove the 12-field model's component bottleneck. Default particle IDs
are synthetic. This does not assign PDFs or SM shower settings.
The UFO T generators have trace normalization 1/2. With the package's
trace-one anti-Hermitian basis A the external triplet-first tensor is
T = -i transpose(A)/sqrt(2). The native coupling magnitude is sqrt(2)
times the corresponding g parameter. In manifest.json, component_map
records each original name's packed name and zero-based index. Native term
keys contain the color-table offset and Lorentz name. Individual summand
source tracking is available in the component export.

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

## Factorized compiler and 12-field example

From the repository root, run

    qftgen examples/repeated.yaml --tex model.tex --relations -o model.json
    pdflatex model.tex
    qftgen examples/product.yaml --tensor-format factorized --ufo MyProduct --diagonal -o small.json
    qftgen generate configs/repeated.yaml --db my-test.sqlite
    qftgen extract my-test.sqlite 1 test-output

The first command generates both fermion conventions. The repeated model has
309 independent matter operators and 550 real parameters before field
redefinitions. Its two X fields are independent copies of one real scalar
in the SO(10) vector and SU(3) adjoint. No exchange symmetry is imposed.
The database config renames fields automatically. Its UFO policy is report.
The 12-field example exceeds the default 100000 distinct vertex limit with
scalar interactions alone. Its database row retains the symbolic result and
records the failed export. A direct CLI export writes the symbolic files first
and exits with an error on exceeding the limit. No partial UFO is returned.
The smaller product example was exported and tested with MadGraph. Its
--diagonal flag zeroes one noncanonical mass coefficient in the UFO.

CLI --tensor-format and top-level database config tensor_format accept auto
(default), expanded or factorized. In Python use compile_model(m,
tensor_format="factorized"). Auto selects factorized if multiple factors act
with dimension above one and max(scalar_dim^4,fermion_dim^2*scalar_dim)
exceeds min(10000,limits.components), using the largest field dimensions.
Expanded mode keeps the previous component layout and raw size guard.
Factorized mode applies limits.components to each ordered single-group
tensor and limits.solutions to the ordered product multiplicity. A large
single factor can still be expensive. Single-group ordered kernels use the
dataset disk cache. Exact pivot evaluations give coordinates for averaging
identical slots simultaneously across factors. Additional conjugate points
allow the compiler to form the Hermitian basis without a full expansion.
Equivalent bases can have different normalizations. Keep coefficients
together with the contraction basis used to generate them.

In factorized lagrangian JSON each operator has products instead of tensor.
Sum its [coefficient, list of library IDs] rows. Multiply the referenced
single-group tensors within each row on the same field slots. Split each
field component into group indices in declaration order, last index fastest.
The empty product is one. Missing library entries vanish. The library is
inside lagrangian. Operator prefactors and h.c. are separate.

    import json
    from qftgen import Model, entries, expanded
    m = Model.load("examples/repeated.yaml")
    data = json.load(open("model.json"))["lagrangian"]
    print(entries(m, data, data["operators"][0])[:3])

entries expands one operator. expanded(m,data) converts the full Lagrangian.
Use the latter and --tex-components only for manageable models. The UFO
writer expands one matter tensor at a time and stores the final vertices.
It does not compact the particle multiplets or guarantee that a large export
will fit. --relations includes its own reduction.library. Each row of
block.ordered lists factor IDs for a bare product. P relates these products
to the compiled basis. For explicit contractions up to four slots each
contractions record uses products per independent invariant and references
the top-level contraction_library. Longer explicit queries and the low-level
solve, report and expand_interactions APIs keep their expanded behavior.

Run `python -m unittest discover -s tests -v` to repeat the Python checks. Use a fresh database for this version.

## Generate a database

Python 3.10+ in an activated virtual environment. From the extracted folder:

    python3 -m pip install -e .
    qftgen --version
    qftgen generate configs/production.yaml --plan
    qftgen generate configs/production.yaml --db my.sqlite --count 1000 --workers 4 --seed 12345
    qftgen stats my.sqlite
    qftgen extract my.sqlite 107 my107 --ufo --diagonal
    qftgen generate configs/production.yaml --db my.sqlite --count 200000 --workers 8 --seed 12345 --resume

Use a fresh extraction directory. The old pilot database requires 0.4.0 to resume. Start a fresh DB for 0.6.1.
The target is the total accepted count. A fresh database also works with
--resume. A changed configuration, version or seed is refused for an existing
dataset. Workers and batch size may change. One writer per database, local
storage recommended. Use --batch 128 for 64 workers, since the batch size
bounds concurrency. The default batch is 32 and the default worker count is 1.

Each worker builds a complete symbolic model. The coordinator commits results
in candidate order. A SQLite transaction includes the batch and cursor, so a
crash can lose the current batch but should not duplicate committed rows.
Unrecoverable errors stop the batch. Oversized candidates are recorded in
skipped. A finite space exhausted below target gives exit status 2. Use
--unique to count distinct specifications without running the compiler.
It keeps one digest per unique specification in memory and can take time.

The supplied production space is an example, biased toward fermions and
Abelian factors. It includes a smaller set of pure non-Abelian and gauge-free
models. It is not a uniform sample of physical theories. Select the pools
and generation ranges for your scientific objective before starting a large
run. No phenomenological selection is made. Neither the 200k run nor arbitrary
user-specified spaces have been validated end to end.

## How to specify the search

    qftgen generate configs/small.yaml --db trial.sqlite --workers 2
    qftgen extract trial.sqlite 1 trial1

- families is a concatenation of finite subspaces. Each family has the
  usual gauge_groups and global_symmetries, optional fixed fields and zero
  or more independently selected pools. A family without pools is one model.
  All supported single-model field declarations can be used. Generated
  field names are X0, X1, etc. Reserve these names for fields. Input field
  names are ignored. The same option may appear multiple times and the
  generations key remains available. Top-level limits apply to all families.
- Each pool chooses an unordered multiset with replacement from options.
  choose: [minimum, maximum] includes both endpoints. A family is the
  Cartesian product of its pools. The small example includes a Z2 charge,
  repeated SU(2) factors, G2, and single and multiple fields.
- mode: exhaustive visits the space in canonical enumeration order, with
  optional --count. mode: random requires --count and uses a reproducible
  seeded permutation of the candidate indexes without replacement. This
  is not independent sampling or a proof of statistical uniformity.
- The fingerprint removes names, field order, equivalent generation
  expansion, common representation aliases and permutations of identical
  group factors. The last operation is factorial in the number of repeated
  identical factors. It retains fermion conventions, declared symmetries
  and charge normalization. It does not quotient by Abelian basis changes,
  general conjugations, field redefinitions, or physical dualities. Distinct
  keys may yield equivalent physics or the same allowed interactions.
- anomalies: 'off' is the default. report records perturbative cubic and
  gravitational gauge trace violations, require excludes detected failures.
  The check uses symmetrized traces with anti-Hermitian generators and
  spectator multiplicities. It excludes global and discrete anomalies.
- ufo: 'off' defers UFO export. report embeds a compressed UFO when possible
  and retains symbolic results on handled export errors. require accepts only
  successful Python-checked exports. Set diagonal: true to allow the
  restrictions described below. max_vertices defaults to 100000.
  Eager export costs additional storage and runs an isolated interpreter
  per model. The Python check does not run MadGraph.
- The sibling .qftgen-cache directory holds compressed, checksummed exact
  matrices and tensor bases, with process-local memory reuse. Change it with
  --cache-dir PATH. Removing it between runs only loses acceleration.
  Custom matrices are validated on input. Reuse trusted databases and caches.

## Read the data

Use SQLite directly or the extract command. IDs start at 1. Candidate
indexes start at 0. The run table stores configuration and cursor.
skipped contains candidate, reason and detail. models includes gauge,
fields (multiplets), operators, real_parameters, anomaly, ufo_status,
fingerprint, spec, lagrangian, checks and ufo. The latter is a ZIP blob
or NULL. Extraction writes the stored ZIP if available. --ufo regenerates
a fresh package from the symbolic data and requires its own --diagonal flag
where necessary. JSON retains the contraction data in the selected format.
For full generator matrices or ordered tensors, recompile the extracted
input with --build or --relations.

    import sqlite3, json, zlib
    db = sqlite3.connect("my.sqlite")
    for i, blob in db.execute("SELECT id,lagrangian FROM models WHERE operators >= 10 LIMIT 5"):
        data = json.loads(zlib.decompress(blob))
        print(i, data["counts"], data["operators"][0].get("tensor",data["operators"][0].get("products")))
    db.close()

The pilot and example data are separate from the software release. The
included validation scripts and validation32.csv refer to the earlier v0.3.2
physics tests.

## Higher representations

Use a mapping under the name of the factor in representations. For example:

    representations:
      color: {dynkin: [2, 0]}
      weak: {dynkin: [2]}
      hyper: 1/3

Version 0.5 accepts nonnegative integral Dynkin labels for the classical
families. The list length is the rank. N denotes the vector dimension.

| group | labels | example |
|---|---|---|
| SU(N) | A, N-1 entries | SU(3) [2,2] is 27 |
| SO(2r+1), Spin(2r+1) | B, last node short | Spin(5) [0,1] is 4 |
| USp(2r) | C, last node long | USp(4) [0,1] is 5 |
| SO(2r), Spin(2r) | D, spinor nodes last | Spin(10) [0,0,0,0,2] is 126 |

For SO (N >= 3), the last B label or sum of the two spin labels in D
must be even. Use Spin for spinors. For Spin(4) the vector is [1,1].
SU(2) labels are twice the spin. G2 continues to use named representations.

The general solver uses Weyl dimensions and generates lowering states level
by level. Exact Gram factorization removes dependent vectors. Commutators
generate the higher roots, which are projected into QFTGen's defining
generator convention. Existing optimized constructors keep their bases.
For real scalars and Majorana fields the engine transports conjugation
through lowering operators and builds an orthonormal fixed basis when needed.
Complex and pseudoreal factors are rejected individually, even for products
of two pseudoreal factors. Equivalent representations in different field
types can use different component bases.

Try `qftgen examples/usp5.yaml --build --ufo SymplecticFive -o usp5.json`.

For GUT models, begin with explicit contractions. A 120-dimensional scalar
would have 207,360,000 ordered quartic components before symmetry reduction.
A representation can be constructed even when full enumeration is infeasible.
Large weights and high multiplicities have not been exhaustively tested.

The default Dynkin dimension guard is configurable per model with
`limits: {representation: 512}`. This does not change generator or
tensor component limits. Dense matrix and contraction costs can be high.

    qftgen examples/real5.yaml --build --ufo RealFive -o five.json
    qftgen examples/spin10.yaml -o spin.json

For a septet replace [4] with [6] in real5.yaml. For the six use N 4
and [0,1,0]. MadGraph imported RealFive with eight particles and generated
three diagrams for `generate v1 v1 > s4 s4`.
Older benchmark and pilot files document earlier runs.

The occupation basis orders symmetric products by sorted lexicographic
index tuples, with unit norms. An off-diagonal matrix unit moves one
occupation j to i with factor sqrt(n_j (n_i + 1)). Exterior powers use
strictly increasing indices and the sign of the sorting permutation.
Generators retain the normalization of the fundamental Lie basis. The
higher representation trace index consequently changes.

Custom matrix strings now support decimal and rational numbers, I, unary
signs, + - * /, parentheses and sqrt of a nonnegative rational. Parsing
uses a restricted AST. Complex pairs [real, imaginary] still work.
See examples/custom_doublet.yaml for the required basis ordering.

The expanded solver first removes coefficients forced to zero. On products with
more than 1000 raw tensor components and multiple nontrivial factors, it
computes ordered singlets per factor, takes tensor products and projects
identical slots simultaneously. A 128-entry in-process cache holds factor
bases. This can change tensor coordinates relative to earlier releases.
Use the tensors in each export. The 10000 default raw-component limit is
unchanged. Dictionary examples explicitly allow 110000. Dense intermediate
objects still make large representations expensive.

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

## Physics scope of the UFO

- By default, gauge and matter multiplets are expanded into components. All color
  attributes equal 1 and the UFO electric charge metadata is 0 because
  there is no distinguished electromagnetic factor. Charges enter the
  generator matrices and the couplings. No automatic color averages or
  sums over multiplet components. No native QCD or parton-shower treatment.
- The unbroken kinetic terms use anti-Hermitian generators and incoming
  momenta. With R the generator, the vector-scalar-scalar rule in the order
  (V,phi*,phi) is g R_ij (p2-p3). The seagull coefficient is
  -i g_a g_b {R_a,R_b}_ij. For vectorlike matter the fermion vertex is
  -g R_ij gamma^mu. VVV and VVVV use the explicit structure constants in
  the chosen trace normalization. The NP order is 1 for cubic and 2 for
  quartic vertices, a bookkeeping convention only.
- FFS, FFV, VSS, VVSS, VVV, VVVV, SSS, SSSS are supported. Widths are
  zero. No ghosts, loops, broken-phase rotations or external massive
  vectors. Models without interactions yield an empty vertex list.
- The exporter uses real nonnegative diagonal masses in a chosen phase
  convention. For a canonical scalar mass tensor the mass-squared
  parameter maps to M**2. A canonical fermion mass maps to M. General
  phases are not rotated through the Yukawas. This selects a parameter
  subspace. Mixing matrices are not diagonalized. Without --diagonal
  export stops on terms needing removal. With it, noncanonical quadratic
  tensors, off-diagonal masses, tadpoles and Abelian mixing coefficients
  are fixed to zero. Inspect manifest.json before using a package.
- Charge-conserving Dirac pairs with matching component dimensions remain
  Dirac. Where fermion flow cannot be paired consistently the connected
  fields are represented as separate Majorana embeddings of the left Weyl
  slots. Each uses the left current and its charge-conjugated right current.
  This changes particle labels and may make a Dirac mass an off-diagonal
  term. The manifest lists retained Dirac fields. Chiral and Majorana
  models in particular still need consumer-specific validation.
- manifest.json maps particle labels back to slot components (zero based),
  records each vertex's Lorentz coefficients and contributions by parameter
  or kinetic source, and records the external parameter map. Complex
  interactions use real and im_ external parameters. The QFTGEN card has
  illustrative values only. Keep the symbolic JSON as the source model.
- A guard limits distinct vertex leg lists to 100000 by default. Change
  with --max-vertices. Exact tensor limits apply separately. No constraints
  on anomaly cancellation, vacuum stability or phenomenology are imposed.

## Algebraic operator relations

--relations includes raw ordered invariant tensors for each representative
field multiset, including tensors killed by identical-field statistics.
The JSON reduction.blocks entries give tensor_ids in the Lagrangian and
a matrix P with one row per ordered tensor. Empty rows indicate zero
surviving basis dimension. The program checks the exact reconstruction
and rank. For a given block the conventions are

    O_ordered = P O_independent
    c_independent = transpose(P) c_ordered

These are bare contractions. Apply prefactors separately, combine complex
conjugates consistently and use complex conjugate coefficients for the
conjugate block. Only one representative of conjugate scalar multisets is
kept. Ordered tensor bases may contain differences of familiar contractions.
The option can be much more expensive than compilation alone.

    import sympy as sp
    from qftgen import Model, compile_model, export_ufo, reduction, reduce_coefficients
    m = Model.load("examples/qed.yaml")
    data = compile_model(m)
    info = export_ufo(m, data, "NewQED", diagonal=True)
    b = reduction(m)["blocks"][0]
    print(reduce_coefficients(b, sp.symbols("c:"+str(len(b["P"])))))

Use freshly computed model objects and their matching compiler results.
The algebraic map does not implement IBP, EOM, general Fierz identities,
field redefinitions or EFT matching.

## Symbolic compiler
The module also runs directly from this folder with the dependencies installed.

    python -m qftgen examples/portal.yaml -o portal.json --tex portal.tex
    python -m qftgen examples/fermions.yaml --build -o fermions.json
    python -m qftgen examples/orthogonal.yaml --ordered

Run pdflatex model.tex if desired. The first example includes one SM generation in the
unbroken phase. The portal model has SO(7) gauge symmetry and global Z2.
The two_doublets example has 14 real scalar parameters before field
redefinitions. Identifiers, signs and basis normalizations are conventions.

## Automatic mode

Omit the contractions key to enumerate interactions. A v0.1 specification
with an explicit contractions list keeps its original query behavior unless
--build or --tex is supplied. Automatic mode includes generators. --ordered
is for explicit contraction queries only. Use separate input and output paths.

    from qftgen import Model, compile_model, expand_interactions, latex
    model = Model.load("examples/portal.yaml")
    data = compile_model(model)
    print(data["counts"])
    print(latex(model, data))
    parts = expand_interactions(model)
    print(parts["quartic"])  # SymPy expression in real scalar components

The CLI places compile_model's result under lagrangian. Kinetic terms use
anti-Hermitian generators and D = partial + g A T. Field strengths use the
same Lie brackets as the adjoint matrices. Independent Abelian gauge factors
include kinetic mixing. Matter is in a canonical kinetic basis, with a
left-handed term per Weyl slot. For a Majorana field the projected kinetic
term agrees with the half-normalized four-component form up to a total
derivative. Global factors impose selection rules and do not enter D.

Operators include linear through quartic scalar terms, Weyl mass bilinears
and Yukawas. Each JSON record is a term of L, including the minus sign.
Multiply prefactor, parameter and the indexed expression, then add the
conjugate of the entire result if add_hc is true. The prefactor divides by
the factorial of the multiplicity of each repeated slot. Tensor entries
carry additional basis-dependent numerical factors. Do not separately
divide sparse sums by a permutation count. Parameter dimensions use mass
units in four spacetime dimensions. real_parameter_count counts real
degrees of freedom including gauge parameters before field redefinitions.
A complex coupling counts twice. No numerical values are drawn.

The algorithm enumerates unordered field multisets in the given field
basis. Scalar conjugate pairs share one complex parameter. Self-conjugate
multisets use exact Hermitian projection with independent real coefficients.
Spinor monomials always appear with h.c. Generations are separate slots.
Completeness refers to polynomial, non-derivative matter terms through
dimension four for the declared linear symmetries and supported fields,
within resource limits. A limit error aborts compilation. Vacuum constants,
topological terms, gauge fixing, ghosts, spontaneous breaking, imposed CP
and noncanonical kinetic parameters are outside this scope.

expand_interactions returns the non-derivative parts of L by class,
expanding internal indices. B(a,b) is a commuting SymPy symbol for the
symmetric Grassmann-even contraction a^T epsilon b. Its conjugate denotes
the dagger of the entire pair. This is not a general Grassmann algebra.
Use the indexed JSON for spinor order and explicit spin matrices.

## Explicit queries and v0.1 examples

    from qftgen import Model, solve, report
    m = Model.load("examples/orthogonal.yaml")
    basis = solve(m, ["phi","phi","chi","chi"])
    assert len(basis) == 2
    print(basis[0])  # component tuple -> exact SymPy coefficient

## Input

The examples directory contains runnable specifications. Selected output counts
are [1,1,1,1,0] for fermions, [2,1] for orthogonal, [1,1,0] for exceptional
and [1,1,0] for product.

- model is a label. Group and field names must be distinct ASCII identifiers
  starting with a letter. Quote identifiers like "Y", "On" or "No" if needed
  to avoid implicit YAML conversions.
- gauge_groups and global_symmetries accept SU, SO, USp with integer N
  (even for USp), G2 and U1. Global Z requires N and additive integer charges.
  Only gauge factors produce gauge-boson metadata. Continuous factors use the
  same selection rules in both lists.
- fields have name, type, optional generations, representations and charges.
  Under representations specify each continuous factor by name. Use rational
  charges such as -2/3 for U1 and singlet, fundamental (alias vector), anti
  or adjoint otherwise. Omitted factors act trivially. Under charges give Z
  assignments. Multiple generations use distinct labels, e.g. "Q[1].L".
- real_scalar and majorana require a manifestly real generator basis and
  self-conjugate discrete charges. complex_scalar H supplies H and H*.
  No basis change for equivalent real representations is inferred.
- contractions lists explicit slot lists. Request H* explicitly for its
  conjugate. A zero count is a valid result. Only internal indices are
  attached to matter fields. Gauge fields are not contraction slots.
- Optional limits map defaults to generators=80 per factor, components=10000
  per ordered tensor (per factor in factorized mode), solutions=500 per solver space. Raise cautiously.
  These bounds do not guarantee a particular runtime or memory footprint.
  This release targets small exact calculations.

## Spinor conventions

Four-dimensional chiral gamma basis, metric (+---), C = i gamma^2 gamma^0.
The two-component contraction is x^T epsilon y with epsilon_12 = +1.
For X and Y with left components x and y this is X^T C P_L Y,
equivalently bar(X^c) P_L Y. Output contains the two spin matrices,
two readable templates and a common internal tensor basis. The matrices
multiply the unbarred spinors. The explicit query templates are individual chiral terms,
without an implied coupling, mass prefactor or automatic h.c.

- weyl defaults to chirality L. A right-handed weyl r has the left slot
  r.Rc in the conjugate representation. Four-component references to a
  standalone Weyl field use a chiral embedding with the other half zero.
- dirac D supplies D.L and D.Rc. The latter denotes the left component of
  the charge-conjugated spinor. D.Rc followed by D.L gives bar(D) P_L D.
  By default both physical chiralities have the same assignments. Optional
  right_representations and right_charges each replace the corresponding
  full map for the physical right chirality before conjugation. When the
  chiral dimensions differ, D is shorthand for separate chiral multiplets,
  not a common massive Dirac eigenstate.
- majorana N supplies one slot N with N^c=N. A single bilinear of two
  anticommuting left spinors is symmetric under exchange including the
  epsilon contraction. Thus two identical Weyl slots require symmetric
  internal coefficients. Different generation labels are distinct.
- Physical mode handles scalar products and one Lorentz scalar spinor
  pair with any scalar spectators. Vector currents, derivatives, four-fermion
  Lorentz bases and general Fierz reduction are outside this release.

## Tensor conventions and implementation

A basis element is a list of [indices, coefficient] rows with zero-based
indices in the requested slot order. All omitted entries vanish. Coefficients
are exact strings in SymPy notation. Sum over every component in every slot,
including all permutations present. No factorials or normalization factors
are implicit. The basis is independent but generally not orthonormal. Tensor
products use the declared continuous group order (gauge then global), last
factor changing fastest. Generator output is factorized, each sparse matrix
containing [row,column,value] triples. Generators are anti-Hermitian with
-tr(Ta Tb)=delta_ab in the built-in non-Abelian defining representation.
U1 acts by -i q. The adjoint column b of generator a encodes [Ta,Tb].

The G2 implementation stabilizes a real octonionic three-form in so(7).
For each generator the solver sets the infinitesimal variation of the
contracted product to zero. It identifies permutations of repeated slots
before a sparse exact row reduction over an algebraic extension. The projection
exchanges complete multiplet indices across factors. This preserves invariants
such as the product of two antisymmetric symplectic forms. Discrete singlets
are checked separately. For connected groups this computes Lie algebra
singlets assuming the supplied representations descend to the group.

Advanced input can replace a representation with a mapping containing
matrices, a list of generator matrices in the exact built-in basis. Entries
are exact scalars or pairs [real, imaginary] of exact real scalars. The package checks
anti-Hermiticity and Lie brackets, not global topology or charge lattices.
It does not accept arbitrary new Lie algebras or exceptional Dynkin labels.

## Compact LaTeX for expanded tensors

    python -m qftgen examples/mixed_gauge.yaml --tex MixedGauge.tex -o model.json
    pdflatex MixedGauge.tex

The PDF uses Greek field names (Psi, Phi, Chi) and indexed couplings.
The prefixes mass2, mass, quartic, mix map respectively to squared mu,
m, lambda and xi. Keep distinct symbol names when naming fields.
Contractions default to identity tensors, verified delta/epsilon expressions
for supported doublet-first quartics, or a size summary with the tensor ID.
JSON keeps every nonzero entry. Add --tex-components to append all component tables.
An existing database must be resumed with its original package version.
