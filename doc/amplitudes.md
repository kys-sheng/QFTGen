# Symbolic scalar tree amplitudes

[Documentation](README.md) · Run from the repository root with QFTGen 0.7.5.

## Generate a decay or scattering amplitude

The [example](../examples/scattering.yaml) contains a real scalar S and a
charge-three complex scalar H under U(1). Start with a single channel.

```bash
qftgen amplitude examples/scattering.yaml --process "H H~ > S S" --diagonal --squared --tex scattering.tex -o scattering.json
qftgen amplitude examples/scattering.yaml --process "S > H H~" --diagonal --squared
```

The example permits a singlet tadpole. Here `--diagonal` sets it to zero.
As in component UFO export, the flag also drops off-diagonal or
noncanonical quadratic tensors and Abelian kinetic mixing if present.
It does not perform mass diagonalization. Inspect `set_to_zero` in the
output. If any restrictions are needed the command requires this flag.

The first channel contains a contact interaction, an s-channel singlet and
two charged exchanges. Write a for `cubic_1`, b for `cubic_2` and c for
`quartic_2`. In the convention where diagrams sum to $i\mathcal M$,

$$
\mathcal M = -c - \frac{ab}{s-m_S^2}
-\frac{a^2}{t-m_H^2}-\frac{a^2}{u-m_H^2}.
$$

The example uses `Mmass2_1` for the **mass** of H and `Mmass2_2` for
the mass of S. The decay amplitude is $-a$. The command returns a symbolic
expression even when a decay is closed at the default masses. To evaluate
this decay with nonzero phase space choose $m_S>2m_H$.

### Reading the output

- Quote the process so your shell passes the greater-than sign literally.
  Use `H~` or `H*` for the antiparticle. Use a zero-based flattened index
  after a colon for multiplets and one-based generation labels, e.g.
  `phi:0` or `H[2]:1~`. Run `--list-scalars` to see valid names.
- `diagrams` records each contact or exchange contribution, channel, internal
  particle and denominator. For charged mediators the label is the field
  incoming to the vertex containing external leg 1. The other end uses
  its conjugate. A forbidden channel has an empty list and zero amplitude.
- `--squared` adds the unweighted squared amplitude and all pairwise
  interference terms $2\operatorname{Re}(\mathcal M_i\mathcal M_j^*)$.
  Diagram numbers start at one. Multiply by `final_state_factor` separately
  when appropriate. There is no flux, phase-space integral or gauge sum.
- `--simplify` asks SymPy to factor the total and squared expressions.
  It can be expensive. The three Mandelstam variables are kept explicit.
  For incoming 1, 2 and outgoing 3, 4, use $s=(p_1+p_2)^2$,
  $t=(p_1-p_3)^2$ and $u=(p_1-p_4)^2$ with metric (+---).
- Compile the optional standalone TeX with `pdflatex scattering.tex`.
  It uses amsmath, graphicx and calc.

## Work with a database

```bash
qftgen amplitude models.sqlite --model 12345 --list-scalars
qftgen amplitude models.sqlite --model 12345 --all-2to2 --diagonal --squared -o channels.json
```

The command opens SQLite read-only and selects one stored specification
and compiled Lagrangian by ID. Use the same version as the dataset for
reproducible conventions. Use `--process` with that row's field labels
instead of `--all-2to2` to calculate one channel. The latter enumerates
connected scalar processes from the allowed vertices, collapsing external
permutations within each side while retaining reverse reactions. No cuts
are made on thresholds or cancellations. The defaults are 1,000 channels
for enumeration and 100,000 vertex records, configurable via
`--max-processes` and `--max-vertices`.

Dataset generation never requests amplitudes. An amplitude cache miss
builds the scalar vertices for the selected model, then joins only the
requested channels. Large multiplets can still be expensive. Results are
cached per request in `.qftgen-cache/amplitudes`, separately from the
dataset. The key includes the specification, stored Lagrangian if present,
QFTGen and SymPy versions, process selection and computation options.
`cache` reports `miss`, `hit` or `off`. Use `--cache-dir PATH` to relocate
the cache or `--no-cache` to bypass it. Numerical substitutions do not
require generating a new symbolic expression.

## Python API

```python
from qftgen import Model, ScalarTrees

trees = ScalarTrees(Model.load("examples/scattering.yaml"), diagonal=True)
amp = trees.amplitude("H H~ > S S")
print(amp.total, amp.squared, amp.symmetry_factor)
print(list(amp.interference()))
values = dict(trees.defaults, s=250000, t=-105000, u=-105000)
print(amp.squared.subs({x: values[x.name] for x in amp.squared.free_symbols}))
```

The example above uses equal default masses of 100 and a right-angle
scattering configuration. The API also accepts a matching compiled model
as the second argument to `ScalarTrees`. The CLI cache is separate from
the in-memory API.

## Validation and scope

[MadGraph results](../validation/amplitudes/scalar_results.json) cover one
decay and four scattering channels at 26 points with two parameter cards.
The reference comparison includes identical-particle factors. To regenerate
with NumPy, MadGraph, Make and a C++ compiler, run

```bash
python -m validation.amplitudes.scalar /path/to/MG5_aMC/bin/mg5_aMC --report scalar-check.json
```

This implementation treats on-shell external scalars in the unbroken
component basis, with scalar and massless vector exchange in Feynman gauge,
zero widths and real masses. Avoid propagator poles. External fermions,
external vectors, loops, broken-phase mixing and diagram drawings are
outside this version.
