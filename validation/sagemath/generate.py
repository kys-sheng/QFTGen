"""Generate independent Weyl-character results with Sage's Python only."""
import argparse
from collections import Counter
import json
from pathlib import Path

from sage.all import WeylCharacterRing
from sage.version import version

from .cases import PRODUCTS, QUERIES, REPS


def calculate():
    rings, characters, reps, channels = {}, {}, {}, {}
    for key, (_, _, family, labels) in REPS.items():
        if family not in rings:
            rings[family] = WeylCharacterRing(family, style='coroots')
        x = rings[family](tuple(labels))
        characters[key] = x
        reps[key] = [int(x.degree()), int(x.frobenius_schur_indicator())]

    for names in QUERIES:
        ring = characters[names[0]].parent()
        ordered = symmetric = ring.one()
        for key, power in Counter(names).items():
            x = characters[key]
            ordered *= x**power
            symmetric *= x.symmetric_power(power)
        channels[' '.join(names)] = [int(ordered.invariant_degree()),
                                     int(symmetric.invariant_degree())]
    for label, (pair, extra) in PRODUCTS.items():
        counts = []
        for i, key in enumerate(pair):
            x = characters[key]
            y = characters[extra[i]] if extra else x.parent().one()
            symmetric = int((x.symmetric_power(2)*y).invariant_degree())
            alternating = int((x.exterior_power(2)*y).invariant_degree())
            counts.append((symmetric, alternating))
        # Sym^2(A tensor B) has both symmetric-symmetric and alternating-
        # alternating channels. The exchange acts on both indices together.
        (s, a), (t, b) = counts
        channels[label] = [(s+a)*(t+b), s*t+a*b]
    return dict(sage=version, representations=reps, channels=channels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    target = parser.parse_args().output
    result = calculate()
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(f'Sage {version} wrote {len(QUERIES)+len(PRODUCTS)} queries to {target}')


if __name__ == '__main__':
    main()
