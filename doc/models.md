# Define fields, symmetries and higher representations

[Documentation](README.md) · Run commands from the repository root.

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
