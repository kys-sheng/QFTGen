# Independent sanity checks

These scripts only read QFTGen output. Install QFTGen and NumPy, then run from
the repository root. A nonzero exit status means a failure (`duplicates.py`
only reports counts). Set `OPENBLAS_NUM_THREADS=1` when running several at once.

```bash
mkdir -p outputs
qftgen generate validation/independent/sm_plus_fields.yaml --db outputs/sm.sqlite --count 60 --workers 2 --seed 7
python validation/independent/ufocheck.py outputs/sm.sqlite
python validation/independent/match.py outputs/sm.sqlite
python validation/independent/haar.py outputs/sm.sqlite
python validation/independent/equiv.py
python validation/independent/duplicates.py outputs/sm.sqlite
bash validation/independent/resume.sh outputs/resume
```

| script | question |
|---|---|
| `ufocheck.py` | Do the UFO vertices alone define a gauge-invariant theory? Rebuilds generators, structure constants, Yukawas and potential. Also corrupts one coupling in every fourth model and requires detection. Accepts databases or UFO folders. |
| `match.py` | Does each stored UFO agree with its symbolic Lagrangian and field content, with every dropped term recorded? |
| `haar.py` | Do operator counts match numerical Weyl integration written without QFTGen? Named representations only. |
| `equiv.py` | Do equivalent theories, such as SU(4) and Spin(6), have equal real parameter counts? |
| `duplicates.py` | How many stored theories agree up to U(1) sign or rescaling? Skips models with SU(N > 2), so it reports nothing useful for the SM space. |
| `resume.sh` | Is an interrupted and resumed database identical to an uninterrupted one? |

`sm_plus_fields.yaml` is one Standard Model generation plus one or two fields.

These checks use one random set of couplings per model and a tolerance of
about 1e-8. They do not check the overall normalization of gauge couplings
(QFTGen uses trace-one generators), global anomalies, MadGraph amplitudes,
native color exports or whether a model is phenomenologically viable.
