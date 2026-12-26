# Symbolic proton collision signatures

[Documentation](README.md) · QFTGen 0.8.0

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

## Physics assumptions

The adapter identifies the three-generation SM by representations,
hypercharges and chiralities. It assumes one Higgs doublet, the usual
electroweak vacuum, generic nonzero quark mixing, diagonal charged-lepton
Yukawas, three massless neutrinos and no new vacuum expectation values.
Light charged-fermion Yukawas are retained. The physical SM vertex list
is fixed. BSM matter vertices come from the compiled contractions after
selecting the neutral Higgs component and including its vacuum insertion.
Scalar gauge vertices follow from colour and hypercharge. Colour labels
are collapsed. Indices of each fermion species follow input order.

The supported extensions are weak-singlet real or complex scalars in
colour singlet, fundamental, antifundamental or adjoint representations.
Discrete global symmetries can restrict the interactions. Extra gauge
factors, unresolved scalar mixing, singlet tadpoles and incomplete SM
Yukawa sectors are rejected. This projection does not change the
unbroken UFO exporter.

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
