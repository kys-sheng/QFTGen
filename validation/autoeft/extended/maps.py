"""Generate exact, flavour-resolved basis maps for the nine archived benchmarks."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

import sympy as sp
import yaml

from qftgen import Model, __version__, basis_change, compile_model, entries
from qftgen.cache import scalar
from .__main__ import HERE, label, reference
from .tensors import operators


def canonical(slots, tensor):
    """Coefficients of component monomials, with the Weyl pair exchange symmetric."""
    out = defaultdict(int)
    for indices,x in tensor.items():
        if len(indices)!=len(slots):
            raise ValueError('Tensor arity mismatch')
        out[tuple(sorted(zip(slots,indices)))] += x
    return {i:v for i,x in out.items() if (v := sp.expand(x))}


def target_blocks(spec, tensor_format):
    model = Model(spec)
    compiled = compile_model(model,tensor_format=tensor_format)
    blocks = defaultdict(list)
    for op in compiled['operators']:
        if op['kind'] not in ('cubic','quartic','yukawa'):
            continue
        tensor = {tuple(idx):scalar(x) for idx,x in entries(model,compiled,op)}
        for hc in range(1+int(op['add_hc'])):
            slots = []
            for name in op['slots']:
                gen = re.search(r'\[(\d+)\]',name)
                slots.append((label(model,name,hc),int(gen[1]) if gen else 1))
            coeffs = {i:x.conjugate() for i,x in tensor.items()} if hc else tensor
            meta = dict(id=op['tensor_id'],parameter=op['parameter'],hc=bool(hc),
                        real=compiled['parameters'][op['parameter']]['real'],
                        prefactor=op['prefactor'])
            blocks[tuple(sorted(slots))].append((meta,canonical(slots,coeffs)))
    return blocks


def source_blocks(name, root):
    spec = yaml.safe_load((HERE/'models'/f'{name}.yml').read_text())
    blocks = defaultdict(list)
    for dimension in ('3','4'):
        folder = root/name/dimension
        reference(folder)  # Reject incomplete archives, including deleted rows.
        for path in sorted(folder.glob('*.yml')):
            if path.name=='stats.yml':
                continue
            data = yaml.safe_load(path.read_text())
            for slots, sector, row, tensor in operators(data,spec):
                meta = dict(file=f'{dimension}/{path.name}',sector=sector,row=row,
                            flavours=[i for _,i in slots])
                blocks[tuple(sorted(slots))].append((meta,canonical(slots,tensor)))
    return blocks


def strings(matrix):
    return [list(map(str,row)) for row in matrix.tolist()]


def convert(name, spec, root, tensor_format):
    source = source_blocks(name,root)
    target = target_blocks(spec,tensor_format)
    if source.keys()!=target.keys():
        raise ValueError(f'{name}: unmatched flavour blocks {source.keys() ^ target.keys()}')
    results = []
    for key in sorted(source):
        ids, a = zip(*source[key])
        params, q = zip(*target[key])
        try:
            change = basis_change(a,q,target_prefactors=[p['prefactor'] for p in params])
        except ValueError as exc:
            raise ValueError(f'{name} {key}: {exc}') from exc
        results.append(dict(slots=key,autoeft=ids,qftgen=params,bare=strings(change.bare),
                            forward=strings(change.forward),inverse=strings(change.inverse)))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    specs = yaml.safe_load((HERE/'qftgen.yml').read_text())
    parser.add_argument('--model',choices=sorted(specs))
    parser.add_argument('--reference',type=Path,default=HERE/'raw')
    parser.add_argument('--tensor-format',choices=('auto','expanded','factorized'),default='auto')
    parser.add_argument('--report',type=Path,required=True)
    args = parser.parse_args()
    models = {}
    for name in sorted(specs):
        if not args.model or args.model==name:
            models[name] = convert(name,specs[name],args.reference,args.tensor_format)
    blocks = [b for values in models.values() for b in values]
    summary = dict(qftgen=__version__,autoeft='1.0.1',tensor_format=args.tensor_format,
                   models=len(models),blocks=len(blocks),operators=sum(len(b['bare']) for b in blocks),
                   multidimensional=sum(len(b['bare'])>1 for b in blocks))
    report = dict(summary=summary,models=models,
                  convention='S = T bare. forward maps AutoEFT bare coefficients to oriented '
                             'QFTGen parameters including target prefactors. hc denotes the '
                             'conjugate parameter. Flavour, sector and row numbers start at 1.')
    args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
