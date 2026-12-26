"""Symbolic ABC-RPV comparison. Run from repo root with the ABC-RPV checkout."""
from ast import literal_eval
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import yaml

from qftgen import Model
from qftgen.compiler import compile_model
from qftgen.collider_sm import project
from qftgen.virtual import decay_trees
from qftgen.collider import catalogue, decay_table, production, signature

REV = '933e3bfb11707c7375d76dc385b1c261c8722d15'
OPS = ('LLE', 'LQD', 'UDD')
FIELDS = dict(L='L', Q='Q', E='e', D='d', U='u')
# Each entry maps one physical scalar component to its light / third-family label.
LABELS = {
    'L': {'S:0': ('nu', 'nu_tau'), 'S:-1': ('l', 'tau_L')},
    'Q': {'S:+2/3': ('q', 't_L'), 'S:-1/3': ('q', 'b_L')},
    'E': {'S': ('e', 'tau')}, 'D': {'S': ('d', 'b')}, 'U': {'S': ('u', 't')},
}
EXCLUDED = {'U D_3 D_3', 'U_3 D_3 D_3'}


def canonical(s):
    return ''.join(sorted(s.replace('X', ''), key='vtbjTl'.index)) + ('X' if 'X' in s else '')


def symbols(t, legs):
    codes = {'j': 'j', 'b': 'b', 't': 't', 't~': 't', 'l+': 'l', 'l-': 'l',
             'tau+': 'T', 'tau-': 'T', 'MET': 'X'}
    result = ''
    for token in signature(t, legs)['inclusive'].split(' + '):
        name = token.lstrip('0123456789')
        result += codes[name] * int(token[:-len(name)] or 1)
    return canonical(result)


def template(role):
    spec = yaml.safe_load(Path('examples/sm_portal.yaml').read_text())
    spec.pop('global_symmetries')
    fields = spec['fields']
    fields.remove(next(f for f in fields if f['name'] == 'chi'))
    rep = next(f for f in fields if f['name'] == FIELDS[role])['representations'].copy()
    if role in 'EDU':
        rep['hyper'] = str(-Fraction(rep['hyper']))
        if 'color' in rep:
            rep['color'] = 'anti'
    fields.extend([dict(name='S', type='complex_scalar', representations=rep),
                   dict(name='B', type='majorana')])
    if role in 'UD':
        fields.append(dict(name='R', type='complex_scalar', representations={'hyper': '1'}))
    data = compile_model(Model(spec))
    yuk = {tuple(sorted(o['slots'])): o for o in data['operators'] if o['kind'] == 'yukawa'}
    sm = [o for k, o in yuk.items() if not set(k).intersection({'B', 'S', 'S*', 'R', 'R*'})]
    return spec, data, yuk, sm


def assignments():
    for op in OPS:
        for i, j, k in product((1, 2, 3), repeat=3):
            # One ordering per antisymmetric index pair, third generation first.
            if (op == 'LLE' and i <= j) or (op == 'UDD' and j <= k):
                continue
            gens = (i, j, k)
            cat = ' '.join(r + ('_3' if n == 3 else '') for r, n in zip(op, gens))
            slots = [f'{FIELDS[r]}[{n}]' + ('.Rc' if r in 'EDU' else '')
                     for r, n in zip(op, gens)]
            yield cat, op, gens, slots


def predict():
    one, two = set(), set()
    models = {r: template(r) for r in FIELDS}
    for cat, op, gens, slots in assignments():
        modes = defaultdict(set)
        for index, role in enumerate(op):
            spec, data, yuk, sm = models[role]
            rest = slots[:index] + slots[index+1:]
            rpv = yuk[tuple(sorted(['S', *rest]))]
            rpc = yuk[tuple(sorted(['B', 'S*', slots[index]]))]
            operators = sm + [rpv, rpc]
            t = project(spec, dict(data, operators=operators))
            decays = decay_table(t)
            labels = {p: names[gens[index] == 3] for p, names in LABELS[role].items()}
            direct = {}
            for p, label in labels.items():
                direct[p] = {symbols(t, ab) for ab in decays.get(p, []) if set(ab) <= t.sm}
                if not direct[p]:
                    raise ValueError((cat, slots, p))
                one.update((cat, label, a) for a in direct[p])
            for final in decay_trees(t, 'B', max_final=3):
                if set(final) <= t.sm:
                    modes['B'].add(symbols(t, final))
            if op == 'UDD':
                for family, name in [(1, 'e'), (3, 'tau')]:
                    coupling = yuk[tuple(sorted(['B', 'R*', f'e[{family}].Rc']))]
                    u = project(spec, dict(data, operators=operators + [coupling]))
                    for final in decay_trees(u, 'R', max_final=4):
                        if set(final) <= u.sm:
                            modes[name].add(symbols(u, final))
                    # Require an actual pp production path and two four-body
                    # decays. No intermediate-particle names are supplied.
                    pp = catalogue(u, auto_mediators=True, primary_filter=['R', 'R~'],
                                   max_decay=4, max_final=8, depth=1)
                    for h in pp['histories']:
                        final = h['particles']
                        if len(final) == 8 and set(final) <= u.sm:
                            two.add((cat, name, name, symbols(u, final)))
            for (_, final), paths in production(t, 5).items():
                if len(final) != 2 or not any(kind == 's' and med in ('W+', 'W-', 'Z', 'a', 'g')
                                              for kind, med in paths):
                    continue
                if not all(t.base[x] in labels for x in final):
                    continue
                p, q = map(t.base.get, final)
                for a, b in product(direct[p], direct[q]):
                    two.add((cat, *sorted((labels[p], labels[q])), canonical(a+b)))
        for name, states in modes.items():
            one.update((cat, name, a) for a in states)
            if name == 'B':
                # Bino production remains conditional.
                two.update((cat, name, name, canonical(a+b)) for a, b in product(states, repeat=2))
    return one, two


def has_direct(row, leg):
    # A single signature may collect both direct and cascade paths.
    parent = row['LSP ' + leg]
    return any(path.startswith(parent + ' -- [')
               for group in literal_eval(row['Chain ' + leg]) for path in group)


def mode(key):
    category, parent = key[:2]
    if parent == 'B':
        return 'bino'
    if category.startswith('U') and parent in ('e', 'tau'):
        return 'slepton_udd'
    return 'direct'


def reference(root):
    one, two = set(), set()
    singles = defaultdict(set)
    pairs = set()
    for op in OPS:
        def rows(n):
            with (root / 'data' / f'{op}_{n}LSP_RPV_DECAY.csv').open(newline='') as f:
                yield from csv.DictReader(f)
        for r in rows(1):
            c, p, a = r['Category'], r['LSP'], canonical(r['Signatures'])
            singles[c, p].add(a)
            if c not in EXCLUDED and (r['NV_cascade'] == '0' or mode((c, p)) != 'direct'):
                one.add((c, p, a))
        for r in rows(2):
            c, p, q = r['CAT'], r['LSP A'], r['LSP B']
            key = (c, *sorted((p, q)), canonical(r['Signatures']))
            pairs.add(key)
            if c in EXCLUDED:
                continue
            if (p == q and mode(key) != 'direct') or all(has_direct(r, x) for x in 'AB'):
                two.add(key)
    # Pure table consistency, including cascades. No QFT prediction here.
    mixed = [('l', 'nu'), ('tau_L', 'nu_tau'), ('b_L', 't_L'), ('W^+', 'W^0'), ('H^+', 'H^0')]
    combined = set()
    for (c, p), values in singles.items():
        for q in [p] + [y for x, y in mixed if x == p]:
            for a, b in product(values, singles.get((c, q), ())):
                combined.add((c, *sorted((p, q)), canonical(a+b)))
    return one, two, combined, pairs


def compare(actual, expected):
    return dict(matched=len(actual & expected), only_computed=sorted(actual - expected),
                only_table=sorted(expected - actual))


if __name__ == '__main__':
    ref1, ref2, combined, pairs = reference(Path(sys.argv[1]))
    one, two = predict()
    results = {'abc_revision_target': REV, 'excluded_from_physics': sorted(EXCLUDED)}
    for label, actual, expected in [('single', one, ref1), ('pair', two, ref2)]:
        for name in ('direct', 'bino', 'slepton_udd'):
            results[label+'_'+name] = compare(*({k for k in s if mode(k) == name}
                                                for s in (actual, expected)))
    results['table_composition_only'] = compare(combined, pairs)
    print(json.dumps(results, indent=2))
    sys.exit(int(any(v['only_computed'] or v['only_table'] for v in results.values() if isinstance(v, dict))))
