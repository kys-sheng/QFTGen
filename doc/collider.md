# Symbolic proton collision signatures

[Documentation](README.md) · QFTGen 0.8.1

The collider command lists **tree-level candidates** for a single hard
partonic scattering. It follows two-body decays and groups the resulting
particles into symbolic signatures. There are no four-vectors, PDFs,
cross sections, branching ratios, detector cuts or simulation steps.
It works without MadGraph.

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

## Selection and output

- The beam contains gluons and u, d, s, c quarks and antiquarks. The
  default `--flavours 5` also includes bottom. Use `--flavours 4` to omit
  bottom from the initial state. Beam order and final permutations
  are deduplicated.
- Production uses one cubic vertex for a massive resonance, one quartic
  vertex, or two cubics joined through conjugate legs for a two-particle
  final state. The list stores allowed contact, s, t and u paths with
  mediator labels. These are topology labels, not counts of independent
  diagrams. The threshold is a condition on the partonic energy.
- `--depth 0` keeps production only. The default `--depth 2` allows two
  decay steps per branch. `--max-final 5` limits the total number of
  particles before classification, including each invisible particle.
  Allowed ranges are 0 to 5 steps and 2 to 5 particles. Direct hard
  production with three or more outgoing particles is outside this version.
- By default retain channels with BSM production, a BSM propagator or
  a BSM decay. Add `--include-sm` to retain the remaining SM channels.
  `production_class` refers only to the primary scattering. `SM_ONLY`
  can feed a BSM decay. `SM_MODIFIED` has SM and BSM paths,
  `BSM_INDUCED` has SM external states and only BSM paths, and
  `BSM_EXTERNAL` has at least one external new particle.
- Each production record references zero-based entries in `histories`.
  Each history stores final particles, a multiset of decay triples
  (parent, daughter, daughter), mass conditions and two signature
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
between degenerate components. Loop splittings and off-shell decays are
absent. Complex scalar components may have independent symbolic mass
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

Only t, W, Z and h are expanded among SM parents. The SM reference
excludes closed on-shell channels such as h to two W bosons and Z to
two W bosons. Every decay requires a strict mass inequality. The
consistency check rejects cycles across both branches, with antiparticles
sharing masses and a fixed ordering for SM masses. This is a symbolic
ordering test. It does not solve all inequalities for measured masses,
enforce coupling-dependent mass relations, or simulate off-shell decays.

An allowed vertex path can vanish after colour, spin or diagram
cancellations. The catalogue does not prove a nonzero amplitude.
In particular, direct loop-induced gluon fusion to a Higgs is absent.
