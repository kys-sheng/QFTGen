"""Recompute the QFTGen side of the SageMath comparison."""
import argparse
import json
from pathlib import Path

from qftgen import Model, __version__, solve
from .cases import PRODUCTS, QUERIES, REPS


def model(names, field_type="complex_scalar"):
    family, n, _, _ = REPS[names[0]]
    group = dict(name='G', group=family)
    if n is not None:
        group['N'] = n
    fields = []
    for name in dict.fromkeys(names):
        kind, size, _, labels = REPS[name]
        if (kind, size) != (family, n):
            raise ValueError(f'Inconsistent groups for {names}')
        if kind == 'G2':
            rep = {(1, 0): 'fundamental', (0, 1): 'adjoint'}[tuple(labels)]
        else:
            rep = dict(dynkin=labels)
        fields.append(dict(name=name, type=field_type, representations={'G': rep}))
    return Model(dict(gauge_groups=[group], fields=fields))


def calculate():
    reps, channels = {}, {}
    for names in QUERIES:
        m = model(names)
        ordered = len(solve(m, names, ordered=True))
        symmetric = len(solve(m, names))
        channels[' '.join(names)] = [ordered, symmetric]
        if len(names) == 2 and names[0] == names[1]:
            key = names[0]
            # For an irreducible R, the FS indicator equals the symmetric
            # singlet count minus the alternating singlet count in R x R.
            reps[key] = [m.slots[key].dimension, 2*symmetric - ordered]
    for label, (pair, extra) in PRODUCTS.items():
        groups = [dict(name=g, group=REPS[k][0], N=REPS[k][1])
                  for g, k in zip('AB', pair)]
        fields = []
        for slot, keys in [('X', pair), ('Y', extra)]:
            if keys:
                reps_by_group = {g: dict(dynkin=REPS[k][3]) for g, k in zip('AB', keys)}
                fields.append(dict(name=slot, type='complex_scalar', representations=reps_by_group))
        m = Model(dict(gauge_groups=groups, fields=fields))
        names = ['X', 'X'] + (['Y'] if extra else [])
        channels[label] = [len(solve(m, names, ordered=True)), len(solve(m, names))]
    return dict(representations=reps, channels=channels)


def compare(actual, reference):
    errors = []
    for section in ('representations', 'channels'):
        got, want = actual[section], reference[section]
        for key in sorted(set(got) | set(want)):
            if key not in got or key not in want or got[key] != want[key]:
                errors.append(f'{section} {key}: QFTGen {got.get(key)}, Sage {want.get(key)}')
    return errors


def check_declarations(reference):
    """Test one unpaired field. Never count unrelated construction errors as rejection."""
    errors = []
    rejected = {'Highest weight is complex': 0, 'Pseudoreal weight requires a paired field': -1}
    for key in REPS:
        if key not in reference['representations']:
            continue  # compare() already reports missing keys
        dimension, indicator = reference['representations'][key]
        for kind in ('real_scalar', 'majorana'):
            try:
                slot = model([key], kind).slots[key]
            except ValueError as exc:
                if str(exc) not in rejected:
                    raise
                observed = rejected[str(exc)]
            else:
                observed = 1
                if slot.dimension != dimension or any(a.conjugate() != a for a in slot.blocks[0]):
                    errors.append(f'{key} {kind}: invalid real basis')
            if observed != indicator:
                errors.append(f'{key} {kind}: QFTGen {observed}, Sage {indicator}')
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, default=Path(__file__).with_name('reference.json'))
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    ref = json.loads(args.reference.read_text())
    actual = calculate()
    errors = compare(actual, ref) + check_declarations(ref)
    summary = dict(qftgen=__version__, sage=ref['sage'], representations=len(REPS),
                   channels=len(QUERIES)+len(PRODUCTS),
                   declarations=2*len(REPS.keys() & ref["representations"].keys()),
                   mismatches=len(errors))
    if args.report:
        args.report.write_text(json.dumps(dict(summary=summary, errors=errors, **actual),
                                          indent=2)+'\n')
    print(json.dumps(summary))
    for error in errors:
        print(error)
    return int(bool(errors))


if __name__ == '__main__':
    raise SystemExit(main())
