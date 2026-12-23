"""Exact comparison of PyLie and QFTGen contraction spaces."""
import argparse
from collections import defaultdict
from itertools import permutations, product
import json
from pathlib import Path

import sympy as s
from qftgen import Model, __version__, solve
from ..sagemath.__main__ import model
from .alignment import align, scalar
from .cases import COMMIT, LABELS, PRODUCTS, QUERIES, factors, inputs

HERE = Path(__file__).parent


def transport(tensor, maps):
    """For x_P = U x_Q, pull back the multilinear form on each leg by U."""
    rows = []
    for u in maps:
        r = defaultdict(list)
        for (i,j), x in u.todok().items():
            r[i].append((j,x))
        rows.append(r)
    result = defaultdict(int)
    seen = set()
    for idx, value in tensor:
        if (len(idx) != len(rows) or tuple(idx) in seen or
                any(i not in r for i,r in zip(idx,rows))):
            raise ValueError(f'bad PyLie component {idx}')
        seen.add(tuple(idx))
        for selection in product(*(r[i] for i,r in zip(idx,rows))):
            indices, coefficients = zip(*selection)
            result[indices] += scalar(value)*s.prod(coefficients)
    return {i:v for i,x in result.items() if (v := s.expand(x))}


def project(tensor, names):
    """Average over simultaneous permutations of identical field slots."""
    perms = [p for p in permutations(range(len(names)))
             if all(names[j]==names[i] for i,j in enumerate(p))]
    out = defaultdict(int)
    for idx, x in tensor.items():
        for p in perms:
            out[tuple(idx[i] for i in p)] += x
    return {i:v for i,x in out.items() if (v := s.expand(x/len(perms)))}


def rank(rows):
    if not rows:
        return 0
    indices = sorted(set().union(*rows))
    if not indices:
        return 0
    matrix = s.Matrix([[row.get(i,0) for i in indices] for row in rows])
    return len(matrix.to_DM(extension=True).rref()[1])


def compare(qft, external, expected, ordered):
    # Projected PyLie vectors may vanish or coincide. QFTGen returns a basis.
    ranks = [rank(qft), rank(external), rank(qft+external)]
    ok = (ranks == [expected]*3 and len(qft)==expected and
          (not ordered or len(external)==expected))
    return dict(expected=expected, qftgen=ranks[0], pylie=ranks[1], union=ranks[2], ok=ok)


def paired(pair, extra, bases):
    a,b = factors(pair, extra)
    groups = [dict(name=g, group=LABELS[k][0], N=LABELS[k][1])
              for g,k in zip('AB', pair)]
    names = ('X','X','Y') if extra else ('X','X')
    fields = []
    for slot, reps in [('X',pair), ('Y',extra)]:
        if reps:
            fields.append(dict(name=slot, type='complex_scalar', representations={
                g:dict(dynkin=LABELS[k][3]) for g,k in zip('AB',reps)}))
    m = Model(dict(gauge_groups=groups, fields=fields))
    strides = [m.slots[k].dims[1] for k in names]
    tensors = []
    for left,right in product(bases[a], bases[b]):
        tensors.append({tuple(i*d+j for i,d,j in zip(x,strides,y)):v*w
                        for x,v in left.items() for y,w in right.items()})
    return m, names, tensors


def validate(data, sage):
    if data['pyrate'] != COMMIT:
        raise ValueError('unexpected PyR@TE revision')
    if set(data['tensors']) != {' '.join(k) for k in inputs()}:
        raise ValueError('PyLie channel inventory mismatch')
    maps = align(data['matrices'])
    bases = {k:[transport(t,[maps[i] for i in k]) for t in data['tensors'][' '.join(k)]]
             for k in inputs()}
    results = {}

    def check(key, m, names, external):
        ordered, symmetric = sage['channels'][key]
        results[key] = dict(
            ordered=compare(solve(m,names,ordered=True),external,ordered,True),
            symmetric=compare(solve(m,names),[project(t,names) for t in external],symmetric,False))
    for k in QUERIES:
        check(' '.join(k), model(k), k, bases[k])
    for key, (pair,extra) in PRODUCTS.items():
        check(key, *paired(pair, extra, bases))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, default=HERE/'reference.json')
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    data = json.loads(args.reference.read_text())
    sage = json.loads((HERE.parent/'sagemath'/'reference.json').read_text())
    results = validate(data,sage)
    errors = [f'{key} {mode}: {row}' for key,r in results.items()
              for mode,row in r.items() if not row['ok']]
    summary = dict(qftgen=__version__, pyrate=data['pyrate'], sage=sage['sage'],
                   channels=len(results), comparisons=2*len(results), mismatches=len(errors))
    print(json.dumps(summary))
    if args.report:
        args.report.write_text(json.dumps(dict(summary=summary,results=results),indent=2)+'\n')
    for error in errors:
        print(error)
    return int(bool(errors))


if __name__ == '__main__':
    raise SystemExit(main())
