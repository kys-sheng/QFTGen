# QFTGen 0.8.0

> [!IMPORTANT]
> **Please contact me at yongsheng.koay@physics.uu.se before using QFTGen.**
> Happy to discuss, collaborate and build further together.
>
> The code is experimental and has not yet been validated by a human. It was built
> by a few LLMs via guided prompting, with prompted validation tasks that were also
> built by LLMs.
>
> Shared for viewing only until further notice.

QFTGen turns a YAML specification of symmetries and fields into a symbolic
four-dimensional renormalizable Lagrangian in the unbroken phase. It includes
two- and four-component fermion expressions, exact invariant contractions,
tree-level UFO export, symbolic amplitudes with spin sums and reproducible SQLite datasets.

## How QFTGen was built

Large language models (LLMs) played a central role in development. Under human
direction, OpenAI Codex wrote the code, tests and documentation. Claude reviewed
an earlier version. **QFTGen runs entirely through Python scripts.** Model
generation uses symbolic algebra and requires no LLM, API key or hosted service.

Check the [validation results and limitations](doc/validation.md) and independently
verify the physics before using generated models in research.

## Quick start

From the repository root with Python 3.10 or later, build the [SO(7) portal model](examples/portal.yaml).

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
mkdir -p outputs
qftgen examples/portal.yaml --build --tex outputs/portal.tex -o outputs/portal.json
```

The Lagrangian is in `outputs/portal.tex`. In `outputs/portal.json`, look under
`lagrangian.operators` for the eight operators and their contraction tensors.

## [Documentation](doc/README.md)

- [Define fields, symmetries and higher representations](doc/models.md)
- [Generate Lagrangians and LaTeX in both spinor conventions](doc/lagrangians.md)
- [Enumerate symbolic proton collision signatures](doc/collider.md)
- [Calculate symbolic scalar, fermion and gauge amplitudes](doc/amplitudes.md)
- [Inspect invariant tensors, operator relations and the 12-field example](doc/contractions.md)
- [Convert operator bases and coefficients](doc/basis.md)
- [Generate and query SQLite datasets](doc/database.md)
- [Export UFO models and check the physics limitations](doc/ufo.md)
- [Review validation, MadGraph tests and timings](doc/validation.md)
