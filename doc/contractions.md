# Inspect invariant tensors, operator relations and the 12-field example

[Documentation](README.md) · Run commands from the repository root.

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
