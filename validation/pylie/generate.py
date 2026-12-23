"""Build exact external data with the PyLie module of PyR@TE."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

from .cases import COMMIT, LABELS, inputs


def generate(algebra):
    import sympy as sp
    import numpy as np
    groups, matrices, tensors = {}, {}, {}
    for key, (kind, n, family, weight) in LABELS.items():
        name = {'Spin':'SO','USp':'SP'}.get(kind,kind) + (str(n) if n else '')
        if family not in groups:
            groups[family] = algebra(name)
        # PyLie orders G2's simple roots opposite to Sage.
        labels = weight[::-1] if family=='G2' else weight
        mats = groups[family].repMatrices(labels)
        matrices[key] = [int(mats[0].rows), [[[int(i),int(j),str(x)] for (i,j),x in sorted(m.todok().items())]
                                        for m in mats]]
    for names in inputs():
        family = LABELS[names[0]][2]
        weights = [LABELS[k][3][:] for k in names]
        if family=='G2':
            weights = [w[::-1] for w in weights]
        key = ' '.join(names)
        print(key, flush=True)
        basis = groups[family].invariants(weights, skipSymmetrize=True)
        rows = []
        for t in basis:
            items = sorted(t.dic.items())
            # Scale out the common fourth root from the PyLie normalization.
            scale = items[0][1]
            rows.append([[list(map(int,idx[:len(names)])),str(sp.radsimp(sp.cancel(v/scale)))]
                         for idx,v in items if v])
        tensors[key] = rows
    return dict(pyrate=COMMIT, sympy=sp.__version__, numpy=np.__version__,
                matrices=matrices, tensors=tensors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pyrate', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    folder = args.pyrate.resolve()/'src'/'PyLie'
    if not (folder/'PyLie.py').is_file():
        parser.error('Expected a PyR@TE source checkout')
    hashes = {
        'PyLie.py': '330133e66d528a247943b0a678f91239a70d6b948d8d771a14185cc06412b71d',
        'Math.py': 'b9fa756db7c13c416aa5d2aa7f1e476dcb4caf5516398e4e3dd98f0b99c5ade1',
    }
    for filename, digest in hashes.items():
        if sha256((folder/filename).read_bytes()).hexdigest() != digest:
            parser.error(f'Expected {filename} from PyR@TE {COMMIT}')
    sys.path.insert(0,str(folder))
    from PyLie import LieAlgebra
    args.output.write_text(json.dumps(generate(LieAlgebra),separators=(',',':'))+'\n')


if __name__ == '__main__':
    main()
