# QFTGen documentation

[Project overview](../README.md)

- [Define fields, symmetries and higher representations](models.md)
- [Generate Lagrangians and LaTeX in both spinor conventions](lagrangians.md)
- [Enumerate symbolic proton collision signatures](collider.md)
- [Calculate symbolic scalar, fermion and gauge amplitudes](amplitudes.md)
- [Inspect invariant tensors, operator relations and the 12-field example](contractions.md)
- [Convert operator bases and coefficients](basis.md)
- [Generate and query SQLite datasets](database.md)
- [Export UFO models and check the physics limitations](ufo.md)
- [Review validation, MadGraph tests and timings](validation.md)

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

The AutoEFT comparison uses the [archived reference files](../validation/autoeft/README.md)
and the checked-out compiler. The counting adapters are validation tools only.
The upstream MIT license in that directory applies to the reference data.
MadGraph, a TeX installation and SageMath are optional for the quick start.

## Repository layout

- [qftgen](../qftgen) contains the Python library and command line interface.
- [examples](../examples) includes the [12-field model](../examples/repeated.yaml).
- [configs](../configs) defines the database search spaces. Run
  `python bench61.py 10000 2 my_timings` to recreate the 10,000-model pilot.
- [benchmarks](../benchmarks) and [dictionary32](../dictionary32) contain model fixtures.
- [tests](../tests) contains the Python regression suite.
- [validation](../validation) includes checks, reference data and timing summaries.
  In [timing](../validation/timing), timings10k and timings61 use auto mode
  on 10,000 and 1,000 models respectively. timingFactor forces factorization
  for the same 1,000-model sample.
- [doc](.) contains these guides.

Generated databases, wheels, UFO packages and downloaded software are excluded from the repository.
