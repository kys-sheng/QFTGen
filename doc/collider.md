# Symbolic collision signatures

[Documentation](README.md) · QFTGen 0.8.7

The collider command lists **tree-level candidates** for a single hard
two-particle scattering. It follows two-body and optional multibody decays and groups the resulting
particles into symbolic signatures. There are no four-vectors, PDFs,
cross sections, branching ratios, detector cuts or simulation steps.
It works without MadGraph.

## Initial states

The default is still a pair of protons. For other collisions use physical
particle names from the projected model. These examples keep decay expansion
off to isolate the hard scattering.

```bash
qftgen collider examples/sm_portal.yaml --initial e- e+ --include-sm --depth 0 --summary
qftgen collider examples/sm_portal.yaml --initial a a --include-sm --depth 0 --summary
qftgen collider examples/sm_portal.yaml --initial chi chi --depth 0 --summary
qftgen collider examples/sm_portal.yaml --beam-a e- --beam-b @p --include-sm --depth 0 --summary
qftgen collider examples/sm_portal.yaml --beam-a e- mu- --beam-b e+ mu+ --include-sm --depth 0 --summary
```

- `--initial A B` selects exactly two incoming particles. Use `a` for a
  photon, `ve` for an electron neutrino, `ve~` for its antiparticle,
  `W+` or `W-` for charged vectors, and explicit component names for
  multiplets. An initial BSM particle counts as an external BSM leg even
  if the entire final state is SM.
- Alternatively, give both `--beam-a` and `--beam-b`. Each takes one or
  more names. `@p` expands to the selected proton constituents. The
  Cartesian product of the two pools is deduplicated under exchange of
  the two incoming particles. A mixed lepton pool also includes mixed
  flavours. Run separate exact pairs to exclude them.
- Use `--include-sm` to retain pure SM channels. Use `--primary` to select
  the outgoing particles before decays. A custom beam does not change
  the SM projection requirements. There is no beam energy, polarization,
  direction, parton luminosity, PDF or beam spectrum in the calculation.
- The Python equivalents are `catalogue(t, initial=['a','a'])` and
  `catalogue(t, beam_a=['e-'], beam_b=['@p'])`. The output retains the
  expanded pools and the selected incoming pairs, including pairs with
  no retained channels. Full production records give separate symbolic
  input and output thresholds. Single-particle production is checked
  against the same symbolic mass ordering used for decays.

### Beam validation

The [MadGraph comparison](../validation/beams_results.json) checks for
tree diagrams in the Higgs portal with a matched interaction fixture.
It covers all 496 unordered two-body finals for each of nine incoming
pairs, including same-sign electrons, electron-quark scattering,
photons, W bosons and BSM annihilation. All 4,464 presence or absence
checks agreed. This tests graph existence only. Reproduce with

```bash
python -m validation.beams /path/to/MG5_aMC beams_results.json
```

## Looking up the fields and parameters behind a signature

Use `--mechanisms` for a full catalogue with a signature index. For
large models, narrow the incoming state, primary particles and depth
first. This option needs individual histories and cannot be combined
with `--summary` or `--compressed`.

```bash
qftgen collider examples/sm_virtual.yaml --initial d 'd~' --primary B B \
  --auto-mediators --max-decay 3 --depth 1 --mechanisms -o trace.json
```

```python
import json
from pathlib import Path
data = json.loads(Path('trace.json').read_text())
entry = data['signature_index']['6j']
print(entry['bsm_fields'], entry['parameter_union'])
i, j = entry['links'][0]
production = data['production'][i]
history = data['histories'][j]
print(production['bsm_produced'], history['bsm_decaying'], history['bsm_final'])
for path in production['mechanisms']:
    print(path['topology'], [data['vertex_index'][k] for k in path['vertices']])
for step in history['mechanisms']:
    for path in step['alternatives']:
        print(step['parent'], [data['vertex_index'][k] for k in path['vertices']])
```

The example has B pair production through S exchange. Links use zero-based
production and history indices. Each production path and each alternative
decay diagram carries a list of vertex IDs, including repeated vertices.
All vertex legs point outwards. Component names retain charge and
conjugation. `bsm_fields` groups them by the projected field name.
Unexpanded BSM legs are tracked separately from stable and invisible legs.

`parameter_union` collects possible compiled parameter labels over all
these paths. Its members need not all be nonzero together. In particular,
a vertex may have several independent contributions. `unlabelled_vertices`
lists vertex IDs without compiler labels, including fixed SM and gauge
interactions. An empty parameter list does not imply a coupling-free
vertex. This index does not infer a minimal independent parameter set,
complex conjugation, exact coupling powers, widths or cancellations.
Mass conditions remain in the production and history records.

## Coupling products and mass labels

Add `--dependencies` to keep distinct products of vertex factors behind
each inclusive signature. It works in full, summary and compressed mode,
including read-only SQLite scans. In Python use `dependencies=True`.

```bash
qftgen collider examples/sm_virtual.yaml --initial d 'd~' --primary B B \
  --auto-mediators --max-decay 3 --depth 1 --compressed --dependencies -o deps.json
```

```python
import json
from pathlib import Path
data = json.loads(Path('deps.json').read_text())
six = data['signature_dependencies']['6j']
print(six['minimal_coupling_sets'])
print(six['alternatives'][0])
print(data['factor_sources']['yukawa_1'])
```

In this example every minimal set contains `yukawa_1`, which multiplies
the operator with slots `d[1].Rc`, `B`, `S*`. There are seven choices for
the second coupling. One production path contributes a factor of
`yukawa_1` and a factor of its complex conjugate. The two three-body
decays each contribute two more vertex factors. After combining the
paths, the six-jet example has 468 distinct products with mass labels.
These are structural candidates. Their count is neither a diagram
multiplicity nor a prediction for a rate.

### Reading a result

- `powers` counts unconjugated factors, including real factors.
  `conjugate_powers` counts complex conjugates. For instance, a power of
  one in each dictionary for the same coupling means its modulus squared.
- `masses` lists the distinct symbolic mass labels on external and internal
  legs of that alternative. Massless legs are omitted. These are names
  from the collider projection. They do not determine the eigenvalues
  of an input mass matrix or the power of a propagator.
- `minimal_coupling_sets` removes repeated factors, identifies a coupling
  with its conjugate, omits the fixed Higgs vacuum insertion `vev`, and
  discards strict supersets. The minimum refers to set inclusion among
  the candidate paths. It does not impose parameter relations, solve
  mass inequalities or prove a nonzero amplitude.
- `factor_sources` maps compiled operator names back to their slots,
  tensor IDs and reality flags. Match these against the symbolic model
  compiled with the same field order. Other entries identify gauge
  inputs or fixed physical labels used by the SM adapter.
- Full output automatically includes the mechanism index. Each
  `vertex_index` entry has `factors`. Each production path and each
  decay alternative has `dependencies`. Use the signature links above
  to inspect the individual stages. Compressed mode retains the distinct
  signature products, without the individual history links.

### Conventions and scope

The compiler uses field slots. A field creates its antiparticle on an
outgoing leg. In the all-outgoing particle convention, the vertex with
the conjugated slot labels carries the original complex coefficient.
The opposite orientation carries its conjugate. If both orientations
collapse to the same particle labels, both are retained as possibilities.

The fixed SM projection uses physical vertex factors. `g_s` and `g_2`
label the colour and weak gauge couplings. `e`, `g_Z` and `g_WWZ` denote
the electromagnetic, neutral-current and WWZ gauge factors. These are
related by electroweak mixing. Charges, weak-angle weights, Clebsch
coefficients and numerical normalizations are stripped. A contact vertex
can supply multiple factors, for example two powers of `g_s` for two
gluons and a coloured scalar pair. Physical SM Yukawas use `y_f`, quark
mixing uses `V_ud` and analogous labels, and `lambda_H` denotes the Higgs
self-coupling. Physical labels need not be independent UV parameters.
The products do not include propagator numerators, widths, interference,
helicity constraints or cancellations.

For a quick SM check run

```bash
qftgen collider examples/sm_portal.yaml --include-sm --initial e- e+ \
  --primary mu- mu+ --depth 0 --dependencies --compressed
```

The three alternatives carry `e` squared, `g_Z` squared and the product
of `y_e` and `y_mu`. The latter appears because light Yukawas are retained.

### Batch scans

```bash
qftgen collider models.sqlite --all-models --compressed --dependencies \
  --initial g g --depth 1 --max-final 4 -o coupling_scan.jsonl
```

Distinct coupling products can grow much faster than inclusive labels.
Start with a narrow selection. The existing `--limit` guard applies to
intermediate products and the total number of distinct signature-product
entries. A failed batch row is marked unavailable. An unlabelled custom
vertex fails dependency analysis rather than being treated as a unit
coupling.

## Compressed symbolic scans

Use `--compressed` to group equivalent branches before combining the
decays of produced particles. This mode implies summary output. For
example, run the full five-daughter leptoquark scan with

```bash
qftgen collider examples/sm_leptoquark.yaml --auto-mediators --compressed -o signatures.json
```

For a database, choose a new output file. The SQLite input is read-only.

```bash
qftgen collider models.sqlite --all-models --auto-mediators --compressed -o signatures.jsonl
```

In Python, pass `compressed=True` to `catalogue`. Ordinary `--summary`
still enumerates histories and gives their exact count. In compressed
mode `history_count` is null. Use `signature_count` for the number of
distinct inclusive labels. Omit both switches to inspect individual
decays, mass conditions, diagrams and interaction parameters.

Compression keeps charge-sensitive inclusive tokens, the number of
invisible particles, the direct or cascade origin, BSM involvement and
the mass ordering relevant to other decay branches. For example, two
neutrinos still consume two slots before being displayed as one MET
label. A branch requiring A heavier than B cannot be paired with one
requiring B heavier than A. The code checks for cycles before discarding
the ordering at the last production leg.

The minimum decay vertex count and the union of possible mediators
are separate aggregates. A reported mediator need not occur in a
shortest chain. Virtual trees are still enumerated per parent. The
`--limit` guard applies to virtual trees, individual compressed state
tables and the final signature set. `peak_branch_states` measures the
largest individual state table, not total memory or the number of
histories. An exceeded limit fails the scan or marks the database row
unavailable.

### Reproducible checks

Run `python -m validation.compression` from the repository root.
The [recorded results](../validation/compression_results.json) compare
all shared summary fields except history count.

| Model and settings | Exhaustive histories | Inclusive signatures | Largest compressed table |
|---|---:|---:|---:|
| Leptoquark, 3 daughters | 23,080 | 1,233 | 826 |
| Virtual portal, R pair, depth 1, 4 daughters | 76,729 | 3,240 | 3,240 |
| Leptoquark, 5 daughters | Exceeded default limit | 39,873 | 37,110 |

The last row is a stress test. The exhaustive run did not complete
under the default limit. These counts describe symbolic tree candidates
and include partially decayed states.

## Automatic mediator discovery

Run a search without naming parents or internal particles.

```bash
qftgen collider examples/sm_leptoquark.yaml --auto-mediators --max-decay 3 --summary
```

The three-particle cap here is intentional. The five-particle setting
exceeded the default 200,000-history limit on this example.

With `--auto-mediators`, each unstable BSM particle reached in a decay
search is eligible as a parent. The search joins projected vertices on
conjugate legs and allows any BSM particle as an internal line. Stable
particles can appear internally. Use `--include-sm-mediators` to allow
SM propagators too. This can add many radiation graphs. Specify
`--virtual-parent` to narrow the parent set or to include an SM parent.
Use manual `--via` in a separate run if you need an explicit allowlist.

The [virtual portal](../examples/sm_virtual.yaml) contains a Majorana
singlet B, a coloured scalar S and a charged scalar R. Start with the
following restricted searches to avoid combining every production
channel. The optional `--primary` filter checks the exact unordered
particle list against actual production paths, including multiplicity.

```bash
qftgen collider examples/sm_virtual.yaml --auto-mediators --primary B B \
  --max-decay 3 --depth 1 --summary
qftgen collider examples/sm_virtual.yaml --auto-mediators --primary R 'R~' \
  --max-decay 4 --depth 1 --summary
```

The first query includes `6j` through virtual S exchange on both legs.
The second includes `6j + l+ + l-` through successive B and S exchange.
The model permits additional interactions and is not an MSSM implementation.

| Option | Scope | Default |
|---|---|---|
| `--max-production` | Maximum hard-scattering multiplicity | 2 |
| `--max-decay` | Maximum final particles descended from one primary, 2 to 5 | 5 |
| `--max-final` | Maximum combined particles before grouping, 2 to 10 | 10 in automatic mode, otherwise 5 |
| `--max-virtual` | Maximum internal lines per multibody decay across all its branches, 1 to 3 | 3 |
| `--depth` | Decay steps on each branch, 0 to 5 | 2 |

In summary output, `via` lists eligible lines and `used_mediators` lists
those actually present in retained histories. `min_decay_vertices` maps
each inclusive signature to the smallest total decay vertex count over
its histories, excluding production. A direct process contributes zero.
In full output, `virtual_trees[].diagrams` follows the order of the trees
and records the mediator list, propagator count and all-outgoing vertex
legs. Each vertex lists the names of compiled interaction parameters
that can contribute. These names do not resolve complex conjugation,
relative coefficients or cancellations. Fixed SM and gauge vertices
without compiler parameter labels have empty lists.

For database scans, start with `--summary`, a small decay budget and the
existing `--limit`. The limit raises an error or marks a batch row
unavailable instead of returning a truncated catalogue. Ordinary `--summary` still
requires enumerating the histories. Use `--compressed` for larger scans.

## Explicit virtual mediators in decays

For example, select Higgs decays through one or two W propagators in
bottom-antibottom production.

```bash
qftgen collider examples/sm_portal.yaml --initial b 'b~' --include-sm \
  --virtual-parent h --via W+ --depth 1 --max-final 4 --summary
```

Look at `virtual_signatures` for candidates such as `W+ + l- + MET` and
`l+ + l- + MET`. Repeat either option to add particles. Both options
include antiparticles. The mediator list restricts all internal lines
of an enabled multibody decay. It does not force each listed species to
appear. Ordinary on-shell decays are retained separately. The default
catalogue is unchanged when both options are absent.

A virtual decay consumes one depth step regardless of the number of
propagators. The total pp final-state budget still applies. In full output,
a history with `virtual_trees` contains one or more multibody decays.
Each maps a parent and its external daughters to alternative rooted trees.
A node is `[particle, children]` and an external leg has no children.
For example, a W line in a three-body Higgs decay is not assigned an
on-shell threshold. Only the external daughters enter the parent mass
condition. A graph may also have a resonant interpretation. These sets
overlap and should never be added as independent rates.

For a single parent independent of production, use the Python API.

```python
from qftgen.collider import standard_model, decay_trees
t = standard_model()
trees = decay_trees(t, 'h', via=['Z'], max_final=4)
print(trees[tuple(sorted(('e+', 'e-', 'mu+', 'mu-')))])
```

The function accepts a projected theory and an exact parent name.
It enumerates trees with three to five external daughters, cubic or
quartic vertices and at least one internal line. Branches may split
independently. Identical label trees are merged, so this is not a
diagram multiplicity counter. Stable external particles may propagate
internally. The symbolic mass ordering cannot resolve every threshold
or hadronization effect. The [ABC-RPV comparison](../validation/abc_rpv.md)
exercises both single and sequential virtual exchanges.

## Examples

```bash
mkdir -p outputs
qftgen collider examples/sm_leptoquark.yaml --depth 1 -o outputs/s1.json
qftgen collider examples/sm_portal.yaml --invisible chi --summary
```

The [leptoquark example](../examples/sm_leptoquark.yaml) uses three SM
generations and a weak-singlet colour antitriplet of hypercharge 1/3.
A discrete baryon charge forbids the diquark interaction. To see the
signatures of gluon-initiated pair production, run

```python
import json
from pathlib import Path
data = json.loads(Path("outputs/s1.json").read_text())
pair = next(p for p in data["production"]
            if p["initial"] == ["g","g"] and p["primary"] == ["S1","S1~"])
for label in sorted({data["histories"][i]["inclusive"] for i in pair["histories"]}):
    print(label)
```

The set includes `2j + l+ + l-`, `2j + l+ + MET`, `2j + l- + MET` and
`2j + MET`. The unexpanded pair and partially decayed states are also
retained. In the [Higgs portal example](../examples/sm_portal.yaml),
`--invisible chi` marks the parity-odd neutral scalar invisible and stable.
A possible Higgs decay to two such particles carries the symbolic
condition `m(h) > m(chi) + m(chi)`.

## Direct three- and four-particle production

Set `--max-production 3` or `--max-production 4` to include additional
hard scattering channels. The default stays at two. Start with a
summary, since saving every tree can take substantially more space.

```bash
qftgen collider examples/sm_portal.yaml --invisible chi --max-production 4 --depth 0 --summary
qftgen collider examples/sm_portal.yaml --invisible chi --max-production 4 --initial u d --depth 0 -o outputs/fusion.json
qftgen collider examples/sm_leptoquark.yaml --max-production 3 --initial u 'u~' --depth 1 --max-final 5 -o outputs/radiation.json
```

The optional `--initial` pair selects one unordered initial
state. Omit it to enumerate the selected beam pools. These options work on SQLite
rows and batches as well. If a batch is large, start with a single
model. Enumeration is exhaustive within the selected multiplicities,
model assumptions and vertex content. The higher multiplicities are
available for symbolic signatures only.

### Reading a signature

With `--invisible chi`, the channel $u\bar u\to g\chi\chi$ yields
`j + MET`. With decays enabled, $u\bar u\to gh$ followed by
$h\to\chi\chi$ also yields `j + MET` when $m_h>2m_\chi$.

- `by_origin.direct` lists signatures obtained with no explicit on-shell
  decay steps. `by_origin.cascade` lists those with at least one such step.
  Both can contain the same label. The combined `signatures` list
  counts it once. Each detailed history also records its `origin`.
- Direct trees allow virtual propagators and include graphs that can
  become resonant. A cascade is a separate factorized history subject
  to mass inequalities. The two lists overlap physically. Do not add
  them as separate rate contributions.
- `primary_counts` groups retained channels by hard multiplicity.
  One channel is one unordered initial pair and one unordered primary
  final state. A primary SM channel may enter only because of a BSM
  decay, so these counts can change with the decay settings.

### Inspecting production trees

A connected tree has a unique path between the incoming particles. The
enumerator walks that path, attaching one outgoing branch at a cubic
vertex or two at a quartic vertex. Each branch can itself split. Equal
outgoing permutations and equivalent path reversals for identical beams
are merged. The graph keys track particle species and connections,
without separating Lorentz or colour tensors or permutations of
identical external momenta.

For three or four primary particles, `trees` replaces the shorter
`paths` description. Each step pairs an internal line pointing towards
the next vertex with a list of emitted branches. An empty line label
ends the path. A nested branch such as `h(chi,chi)` is a Higgs propagator
ending in two chi particles. The tree's `bsm` flag includes both virtual
and external new particles.

| Feature | Graph pattern |
|---|---|
| `ISR` | Incoming parton radiates a photon or gluon while retaining its species |
| `FSR` | An outgoing branch ends in a particle and a radiated photon or gluon of the form p → p + radiation |
| `VBF` | Two quark lines emit electroweak vectors entering a central interaction, leaving outgoing quarks |
| `associated` | Both SM and new particles occur in the primary final state |

These descriptive tags may overlap. They do not define gauge-invariant
subamplitudes, experimental selection criteria or a shower history.

```python
import json
from pathlib import Path
data = json.loads(Path("outputs/fusion.json").read_text())
for channel in data["production"]:
    for tree in channel.get("trees", []):
        if "VBF" in tree["features"]:
            print(channel["initial"], channel["primary"], tree["steps"])
```

### Diagram-presence validation

The [independent MadGraph fixture](../validation/multibody.py) uses the
full SM with the light-quark Yukawas and explicit scalar portal vertices.
The sample covers all 66 incoming pairs and every three- or four-body
final state with an even positive number of chi particles. The model's
parity and tree structure require at least two external chi particles
for a BSM contribution without an explicit decay.

| Hard multiplicity | Combinations | MadGraph selection-rule exclusions | Allowed | Mismatches |
|---|---:|---:|---:|---:|
| 3 | 1,980 | 1,882 | 42 | 0 |
| 4 | 30,756 | 29,454 | 632 | 0 |

Reproduce the [recorded comparison](../validation/multibody_results.json)
using the MadGraph installation directory.

```bash
python -m validation.multibody /path/to/MG5_aMC outputs/multibody-check.json
```

This checks whether any diagram exists. It does not validate tree
multiplicities, feature tags, cancellations or collider rates.

## Selection and output

- The default proton beam contains gluons and u, d, s, c quarks and antiquarks. The
  default `--flavours 5` also includes bottom. Use `--flavours 4` to omit
  bottom from the initial state. Beam order and final permutations
  are deduplicated.
- The default production search uses one cubic vertex for a massive resonance, one quartic
  vertex, or two cubics joined through conjugate legs for a two-particle
  final state. The list stores allowed contact, s, t and u paths with
  mediator labels. These are topology labels, not counts of independent
  diagrams. The threshold is a condition on the partonic energy.
- `--depth 0` keeps production only. The default `--depth 2` allows two
  decay steps per branch. `--max-final 5` limits the total number of
  particles before classification, including each invisible particle.
  Allowed ranges are 0 to 5 steps and 2 to 10 total particles. The primary
  limit must not exceed the final limit. Five-body final states require decays.
- By default retain channels with BSM production, a BSM propagator or
  a BSM decay. Add `--include-sm` to retain the remaining SM channels.
  `production_class` refers only to the primary scattering. `SM_ONLY`
  can feed a BSM decay. `SM_MODIFIED` has SM and BSM paths,
  `BSM_INDUCED` has SM external states and only BSM paths, and
  `BSM_EXTERNAL` has at least one external new particle.
- Each production record references zero-based entries in `histories`.
  Each history stores final particles, a multiset of decay tuples
  (parent followed by all external daughters), mass conditions and two signature
  resolutions. Histories that differ only by assignment of identical
  particles are merged. Conditions for different histories are alternatives.
- `j` covers u, d, s, c and gluons. `b` includes b and anti-b.
  `flavour` distinguishes electrons and muons, while `inclusive` groups
  them as `l+` and `l-`. Tau and top labels stay separate. `a` is the
  photon, shown as `gamma` in signatures. A tilde denotes conjugation.
- Neutrinos and declared invisible particles yield one `MET` label.
  This records invisible content only. `invisible_only: true` has no
  visible recoil at this order. A nonzero measured imbalance is not implied.
  Repeat `--invisible NAME` or `--stable NAME` to select additional BSM
  particles and their antiparticles. Stability alone keeps a visible label.
- `--summary` gives the sorted unique inclusive labels and their
  `signature_id`, a hash of the list. Compare only under the same settings
  and naming scheme. Unresolved BSM labels are name-sensitive.
  `structural_id` identifies the field and symmetry specification.
  The two identifiers address different equivalences.

## Batch processing

```bash
qftgen generate configs/sm_scalars.yaml --db outputs/pp.sqlite
qftgen collider outputs/pp.sqlite --model 2 --depth 1 --summary
qftgen collider outputs/pp.sqlite --all-models --depth 1 --summary -o outputs/pp.jsonl
```

The [example space](../configs/sm_scalars.yaml) contains four SM extensions.
SQLite input is read-only. Batch output requires a fresh path and writes
one JSON object per row. Unsupported specifications return `unavailable`
with a reason. An empty signature set in a supported model is a distinct
result. Named stability and invisibility choices apply to every selected
row. Use single-row mode if these names vary. The default history limit
is 200,000 per model. Lower the depth or multiplicity for costly models.

## Electroweak multiplets

The [mixed example](../examples/sm_multiplets.yaml) contains a Majorana
triplet N, a vector-like Dirac doublet D and a real scalar triplet T.
The discrete charges forbid mixing with SM particles. Use the first
command to inspect component labels before choosing invisible states.

```bash
qftgen collider examples/sm_multiplets.yaml --depth 0 --summary
qftgen collider examples/sm_multiplets.yaml --invisible N:0 --invisible D:0 --summary
qftgen collider examples/sm_doublet_lq.yaml --depth 1 -o outputs/doublet.json
```

The `components` mapping gives the parent field, type, electric charge,
conjugate label, colour representation and symbolic mass label. Singlets
retain their original names. For a multiplet the suffix is the charge
of the original component. A trailing tilde conjugates the entire label.

| Label | Electric charge | Conjugate |
|---|---:|---|
| `N:0` | 0 | `N:0` |
| `N:+1` | 1 | `N:-1` |
| `D:0` | 0 | `D:0~` |
| `D:-1~` | 1 | `D:-1` |
| `R:+5/3~` | −5/3 | `R:+5/3` |

For the [doublet leptoquark](../examples/sm_doublet_lq.yaml) the
hypercharge is 7/6. The upper component can decay to an up quark
and a positron. The lower component can decay to a down quark and
a positron or to an up quark and an antineutrino. Mass inequalities
apply to each channel separately.

QFTGen diagonalizes the third weak generator using the package's
anti-Hermitian normalization and computes $Q=T_3+Y$. It rotates the
compiled tensors into that basis and combines terms before collapsing
colour. Gauge interactions include adjacent weak weights connected by
a charged current and scalar contact terms with two gauge bosons.
Charged components of self-conjugate multiplets occur as conjugate
pairs. Only the neutral component of a Majorana multiplet is itself
a Majorana particle.

The catalogue uses one mass label per unmixed vector-like, Majorana
or real scalar multiplet. This prevents a fictitious on-shell W decay
between degenerate components. Loop splittings are absent. Complex scalar components may have independent symbolic mass
labels. The inequalities do not enforce a particular scalar potential.

### Independent topology check

From the repository root with MadGraph 3.8.1 installed, pass the
MadGraph package directory to the validation script.

```bash
python -m validation.collider /path/to/MG5_aMC outputs/graph-check.json
```

The [recorded run](../validation/collider_results.json) compares all 66
unordered parton pairs with all 55 unordered pairs of new particle
labels in the mixed example. MadGraph discarded 3,378 combinations
by electric charge or fermion parity. Of the remaining 252, 61 had
diagrams and 191 did not. QFTGen agreed in all 3,630 cases.

The [fixture](../validation/collider.py) augments MadGraph's full SM
in memory with independently listed three-point interactions needed
for these channels, including light-quark Yukawas retained by QFTGen.
This checks graph existence only. It does not test coupling values,
matrix elements, a broken-phase UFO export or the decay catalogue.

## Physics assumptions

The adapter identifies the three-generation SM by representations,
hypercharges and chiralities. It assumes one Higgs doublet, the usual
electroweak vacuum, generic nonzero quark mixing, diagonal charged-lepton
Yukawas, three massless neutrinos and no new vacuum expectation values.
Light charged-fermion Yukawas are retained. The physical SM vertex list
is fixed. BSM matter vertices come from the compiled contractions after
selecting the neutral Higgs component and including its vacuum insertion.
Colour labels are collapsed. Indices of each fermion species follow input order.

The adapter accepts multiple real and complex scalars, vector-like
Dirac fermions and Majorana multiplets in irreducible weak representations
within the compiler's size limits. Supported colour assignments are
singlets, fundamentals, antifundamentals and adjoints, subject to the
reality conditions of each field. Additional discrete symmetries can
restrict the couplings. The SM Higgs must be the unique doublet with
its gauge assignments and zero discrete charges. A second such doublet
needs a distinguishing discrete charge.

Extra gauge factors, non-vector-like Dirac assignments, vacuum tadpoles,
incomplete SM Yukawa sectors and unresolved bilinears are rejected.
For instance, a Higgs portal that splits a complex neutral field into
two real mass eigenstates requires a separate diagonalization. No
broken-phase UFO or general vacuum solver is introduced by this adapter.

By default only t, W, Z and h are expanded among SM parents. The SM reference
excludes closed on-shell channels such as h to two W bosons and Z to
two W bosons. Every decay requires a strict mass inequality. The
consistency check rejects cycles across both branches, with antiparticles
sharing masses and a fixed ordering for SM masses. This is a symbolic
ordering test. It does not solve all inequalities for measured masses,
enforce coupling-dependent mass relations, or simulate off-shell decays.

An allowed vertex path can vanish after colour, spin or diagram
cancellations. The catalogue does not prove a nonzero amplitude.
In particular, direct loop-induced gluon fusion to a Higgs is absent.
