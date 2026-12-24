"""Compare complete cubic, Yukawa and quartic field-content dictionaries."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

import yaml
from qftgen import Model, __version__, compile_model

HERE = Path(__file__).resolve().parent


def content(labels):
    return ' '.join(sorted(labels))


def reference(folder):
    stats = yaml.safe_load((folder/'stats.yml').read_text())
    rows = {}
    for path in sorted(folder.glob('*.yml')):
        if path.name == 'stats.yml':
            continue
        data = yaml.safe_load(path.read_text())
        if data['version'] != '1.0.1':
            raise ValueError(f'Unexpected AutoEFT version in {path}')
        labels = list(Counter(data['type'][0]).elements())
        key = content(labels)
        if key in rows or len(labels) not in (3, 4):
            raise ValueError(f'Unexpected or duplicate field content in {path}')
        rows[key] = data['n_operators']
    if (len(rows),sum(rows.values())) != (stats['n_types'],stats['n_operators']):
        raise ValueError(f'Incomplete AutoEFT archive in {folder}')
    return rows


def label(model, name, hc):
    # AutoEFT uses '+' for the conjugate, including right-handed spinors.
    # A Dirac field is entered there as two independent left-handed fields.
    source = model.slots[name].source
    if source == 'real_scalar':
        hc = False
    if name.endswith('*'):
        hc = not hc
        name = name[:-1]
    name = re.sub(r'\[\d+\]', '', name)
    if source == 'dirac':
        name = name.replace('.', '')
    return name + ('+' if hc else '')


def compiled(spec):
    model = Model(spec)
    result = {3: Counter(), 4: Counter()}
    for op in compile_model(model)['operators']:
        if op['kind'] not in ('cubic', 'quartic', 'yukawa'):
            continue
        for hc in ([False, True] if op['add_hc'] else [False]):
            key = content(label(model,k,hc) for k in op['slots'])
            result[op['dimension']][key] += 1
    return result


def compare(actual, expected):
    return {key: {'qftgen': actual.get(key,0), 'autoeft': expected.get(key,0)}
            for key in sorted(actual.keys() | expected.keys())
            if actual.get(key,0) != expected.get(key,0)}


def validate(root):
    specs = yaml.safe_load((HERE/'qftgen.yml').read_text())
    models = {p.stem for p in (HERE/'models').glob('*.yml')}
    if set(specs) != models or {p.name for p in root.iterdir() if p.is_dir()} != models:
        raise ValueError('Model inventory mismatch')
    rows = {}
    for name in sorted(specs):
        counts = compiled(specs[name])
        for dim in (3,4):
            expected = reference(root/name/str(dim))
            actual = counts[dim]
            rows[f'{name}/d{dim}'] = dict(autoeft=expected, qftgen=dict(sorted(actual.items())),
                                         differences=compare(actual,expected))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, default=HERE/'raw')
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    rows = validate(args.reference)
    summary = dict(qftgen=__version__, autoeft='1.0.1', models=len(rows)//2,
                   comparisons=len(rows), field_contents=sum(len(r['autoeft']) for r in rows.values()),
                   operators=sum(sum(r['autoeft'].values()) for r in rows.values()),
                   mismatches=sum(len(r['differences']) for r in rows.values()))
    print(json.dumps(summary))
    for key, row in rows.items():
        if row['differences']:
            print(key, row['differences'])
    if args.report:
        args.report.write_text(json.dumps(dict(summary=summary,results=rows),indent=2)+'\n')
    return int(bool(summary['mismatches']))


if __name__ == '__main__':
    raise SystemExit(main())
