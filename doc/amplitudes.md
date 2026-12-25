# Symbolic scalar, fermion and gauge tree amplitudes

[Documentation](README.md) · Run from the repository root with QFTGen 0.7.9.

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
builds the required vertex classes for the selected model, then joins only the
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

The scalar engine treats on-shell external scalars in the unbroken
component basis, with scalar and massless vector exchange in Feynman gauge,
zero widths and real masses. Avoid propagator poles.

## Fermionic processes

Choose a process with two or four external fermions. Any remaining legs
must be scalars. Both decays and scattering use the component UFO field
assignments. The following example permits a Dirac mass and a complex Yukawa
coupling to S.

```bash
qftgen amplitude examples/spin_scattering.yaml --list-particles
qftgen amplitude examples/spin_scattering.yaml --diagonal --process 'D D~ > S S' --spinor both --tex ferm.tex -o ferm.json
qftgen amplitude examples/spin_scattering.yaml --diagonal --process 'D D > D D' --spinor four
qftgen amplitude examples/spin_scattering.yaml --diagonal --process 'S > D D~' --spinor two
```

With `both`, JSON contains two entries for the same process, each with a
`spinor_basis`, diagrams and a total amplitude. The TeX shows each term
separately. SQLite input works with the same `--model` option as above.

```python
from qftgen import FermionTrees, Model

trees = FermionTrees(Model.load("examples/spin_scattering.yaml"), diagonal=True)
for basis in ("four", "two"):
    amp = trees.amplitude("D D~ > S S", basis=basis)
    for d in amp.diagrams:
        print(d.channel, d.mediator, d.value)
    print(amp.total)
```

### Spinors and signs

- Leg numbers follow the process from left to right, starting at 1.
  Use $k_i=p_i$ for incoming and $k_i=-p_i$ for outgoing legs.
  Cross outgoing fields to their conjugates. The external column $w_i$
  is an incoming $u(p_i)$ or outgoing $v(p_i)$ of the field at that vertex.
  An incoming antiparticle uses $u$ of the conjugate field. Overall
  external-state phases depend on this convention.
- Conserved Dirac pairs appear as `D` and `D~`. Unpaired Weyl slots use
  the UFO self-conjugate embedding with chiral couplings. A charged massless
  Weyl slot includes both particle and antiparticle helicities in that
  embedding. Select the corresponding helicity for a definite charge.
  Inspect `--list-particles` for split Dirac slots and multiplet labels.
- Four-component currents are $w_i^T C\Gamma w_j$. The symbols `w1T`,
  `PL`, `PR`, `Id4` and `gamma3` denote a transpose, the two chiral
  projectors, the identity and $\gamma^\mu k_{3\mu}$ respectively.
  `gammaUp` and `gammaDown` share a summed Lorentz index in each diagram.
  A reversed vector current interchanges L and R and gains a minus sign.
  With pairs (12)(34), (13)(24), (14)(23) the Wick signs are +, −, +.
- Two-component output multiplies the chiral blocks in order with
  $w=(x,y)^T$, $C=\mathrm{diag}(\epsilon,-\epsilon)$ and
  $\epsilon=i\sigma^2$. The upper-right and lower-left blocks of
  $\gamma^\mu$ are $\sigma^\mu=(1,\vec\sigma)$ and
  $\bar\sigma^\mu=(1,-\vec\sigma)$. For instance,
  $w_i^T C P_L w_j=x_i^T\epsilon x_j$ and
  $w_i^T C P_R w_j=-y_i^T\epsilon y_j$.
  SymPy keeps these factors noncommuting. Matrix dimensions and
  Lorentz contractions are implicit.
- For `D D~ > S S` the t-channel numerator between the Yukawa matrices
  is $\gamma\cdot(k_2+k_4)+m_D\mathbf 1_4$. The u channel uses
  $k_2+k_3$. The third diagram exchanges S in the s channel.

### Checks and limits

The [fermion benchmarks](../validation/amplitudes/fermion_results.json)
cover 63 scattering points and six decay points. At each point the
[runner](../validation/amplitudes/fermion.py) compares complex amplitudes
between the two bases for every spin assignment. It then compares each
spin-summed result, averaged over incoming spins and weighted for identical
final particles, with MadGraph standalone C++ using the generated UFO.
This tests diagram assembly and relative signs. The UFO shares the vertex
builder, and MadGraph's squared results cannot check an overall phase.
The single charged Weyl benchmark is a tree-level test without anomaly
cancellation.

```bash
python -m validation.amplitudes.fermion /path/to/MG5_aMC/bin/mg5_aMC fermion-check.json
```

The CLI supports symbolic spin sums through `--squared`. Bulk enumeration with `--all-2to2` remains scalar-only.

## External gauge bosons

Use `--vectors` for one or more external massless gauge bosons. For
fermions also select `--spinor two`, `four` or `both`. Each gauge state is a
fixed component of a named gauge factor. For example, `G:0` is the first
generator of the SO(3) factor G. The Abelian factor X has one state, `X`.

```bash
qftgen amplitude examples/vector_scattering.yaml --list-particles
qftgen amplitude examples/vector_scattering.yaml --diagonal --vectors --process 'G:0 G:0 > G:1 G:1' --tex ym.tex -o ym.json
qftgen amplitude examples/vector_scattering.yaml --diagonal --vectors --process 'N:0 N:1 > G:1 G:2' --spinor both --tex pair.tex -o pair.json
qftgen amplitude examples/spin_scattering.yaml --diagonal --vectors --process 'H H~ > X X'
```

The first scattering example includes the four-vector contact term and
two exchange diagrams. The Majorana example includes an s-channel
gauge boson and a t-channel fermion. The scalar example includes a
two-vector contact term and two scalar exchanges.

### Conventions and Ward checks

The expressions use the metric (+---), Feynman gauge for internal
vectors, and on-shell transverse external states. Use signed incoming
momenta $k_i$ as above. Supply the complex conjugate polarization for
outgoing vectors. JSON lists their one-based positions in `vector_legs`.
The symbols `k1dotE3`, `E3dotE4` and `gammaE3` represent
$k_1\cdot\varepsilon_3$, $\varepsilon_3\cdot\varepsilon_4$ and
$\gamma\cdot\varepsilon_3$. Use the same convention for sigma matrices.
Three-point results are formal vertices and can have zero physical phase space.

```python
from qftgen import Model, VectorTrees
from qftgen.vector_trees import dot
from sympy import cancel

trees = VectorTrees(Model.load('examples/spin_scattering.yaml'), diagonal=True)
amp = trees.amplitude('H H~ > X X')
print(amp.total)
_, t, u = amp.diagrams
test = amp.ward(3).subs({
    dot('3','E4'): -dot('1','E4') - dot('2','E4'),
    dot('1','3'): t.denominator/2,
    dot('2','3'): u.denominator/2,
})
assert cancel(test) == 0
```

The method `ward(i)` replaces one polarization by its signed momentum.
The example applies momentum conservation, transversality of leg 4 and
the equal scalar masses. General spinor expressions may also need the
external Dirac equations. The replacement alone does not simplify
these identities automatically.

### Reproduce the checks

```bash
python -m validation.amplitudes.vector /path/to/MG5_aMC/bin/mg5_aMC vector-check.json
```

The [benchmark data](../validation/amplitudes/vector_results.json)
contain six processes at three scattering points for three parameter
cards. The runner compares spin- and polarization-summed squared
amplitudes with MadGraph standalone C++ after initial-state averaging
and identical-final-state factors. Both use the same component UFO
vertex conventions. Gauge components are fixed throughout.

For each vector leg the runner separately substitutes $p_i/E_i$ and
reports the largest absolute amplitude over all remaining spin and
linear polarization choices. This rescaling keeps the test dimensionless
for scattering. The validation momenta lie in the x-z plane. The
[unit tests](../tests/test_vector_trees.py) also remove the scalar
contact term to verify that the exact cancellation then fails.

Massive external vectors,
broken-phase mixing and loops remain outside this version.

## Symbolic spin and polarization sums

Add `--squared` to an individual fermion or vector request. The spin sum
is computed locally in SymPy. Neither NumPy nor MadGraph is needed to
generate it. For example, calculate Dirac annihilation into two gauge
bosons or the decay of a real scalar.

```bash
qftgen amplitude examples/spin_scattering.yaml --process 'D D~ > X X' --vectors --spinor four --diagonal --squared --simplify --tex pair.tex -o pair.json
qftgen amplitude examples/spin_scattering.yaml --process 'S > D D~' --spinor both --diagonal --squared -o decay.json
```

For spinor and vector requests, `--simplify` factors the squared result
and interference terms. It requires `--squared` and can be expensive.
The unsquared amplitude retains its noncommuting factors.

| JSON field | Meaning |
|---|---|
| `squared` | Sum over initial and final spins and physical polarizations |
| `diagrams[i].squared` | Contribution from one diagram squared |
| `interference` | One spin-summed cross term per unordered diagram pair, numbered from 1 |
| `initial_average` | Multiply by this factor to average over incoming states |
| `averaged` | Product of `squared` and `initial_average` |
| `final_state_factor` | Separate factor of 1/2 for identical final particles, otherwise 1 |

For the Dirac example the average is 1/4 and the identical-particle
factor is 1/2. Multiply `averaged` by `final_state_factor` once to obtain
the convention used in the validation tables. No flux or phase-space
integral is included. Each gauge and multiplet component stays fixed.
An unpaired Weyl slot sums the two helicities of its self-conjugate
embedding, including the conjugate state. A beam of definite chirality
or charge may require a different initial-state prescription.

```python
import sympy as sp
from qftgen import Model, VectorTrees

trees = VectorTrees(Model.load('examples/spin_scattering.yaml'), diagonal=True)
amp = trees.amplitude('D D~ > X X')
print(amp.initial_average, amp.symmetry_factor)
print(sp.factor(amp.averaged.subs(sp.Symbol('Mmass_1', real=True), 0)))
for i, j, term in amp.contributions:
    print(i, j, term)
```

With a massless Dirac field, the averaged result reduces to
$2g_X^4(t/u+u/t)$ with $u=-s-t$. The diagonal entries of
`contributions` give individual squares. Off-diagonal entries include the
factor of two and the real part. Their sum with the diagonal entries gives
`amp.squared`. The first access computes and caches the terms on the
amplitude object.

### How the sum works

The [implementation](../qftgen/spinsum.py) opens each fermion chain
at its external spin indices. In the crossed field convention it contracts
each incoming index with $(\gamma\cdot p+m)\gamma^0$ and each outgoing
index with $(\gamma\cdot p-m)\gamma^0$, using physical positive energies.
Closing these indices against the conjugate diagram evaluates spin
traces even when two diagrams pair the same legs differently. The two
spinor bases are evaluated separately.

For massless vectors the code sums two transverse linear polarizations
per leg in the centre-of-mass frame. Individual diagram terms can depend
on the polarization convention. Interpret the full sum as the physical
result for a gauge-invariant amplitude. For scattering, the code eliminates
the frame components and substitutes $u=\sum_i m_i^2-s-t$ in the squared
expressions. Unsquared diagrams retain their channel denominators.
Decays use the massive parent's rest frame. A massless parent has no
such frame and nonzero decay diagrams with that parent cannot be squared.
Avoid propagator poles and use limits at singular kinematic boundaries.

### Validate the symbolic expressions

The [comparison report](../validation/amplitudes/spinsum_results.json)
uses the 69 stored fermion and 54 stored vector MadGraph points. To
replay those results with NumPy installed, run

```bash
python -m validation.amplitudes.spinsum spinsum-check.json
```

The runner compares the exact diagram contributions in both spinor
bases before evaluating the weighted total. It reads the saved MadGraph
values. The fermion and vector commands above regenerate those inputs
with MadGraph. The [analytic tests](../tests/test_spinsum.py) include
the complex Yukawa decay, massless annihilation, Compton scattering and
exchange symmetry for identical Majorana fermions.
