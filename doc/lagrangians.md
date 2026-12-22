# Generate Lagrangians and LaTeX in both spinor conventions

[Documentation](README.md) · Run commands from the repository root.

## Symbolic compiler
The module also runs directly from the repository root with the dependencies installed.

    python -m qftgen examples/portal.yaml -o portal.json --tex portal.tex
    python -m qftgen examples/fermions.yaml --build -o fermions.json
    python -m qftgen examples/orthogonal.yaml --ordered

Run `pdflatex portal.tex` to typeset the first example. The portal model has SO(7) gauge symmetry and global Z2.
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
