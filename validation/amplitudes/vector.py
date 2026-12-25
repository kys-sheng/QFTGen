"""Rebuild standalone MadGraph checks for external gauge states."""
from itertools import product
import json
import math
from pathlib import Path
import sys
import tempfile

import numpy as np
from .__main__ import CARDS, POINTS, standalone, run_point
from .models import build, model, parameters
from .reference import momenta, polarizations, dot
from .fermion import amplitudes
from qftgen import __version__

CHANNELS = {
    'Abelian': ['H H~ > X X','D D~ > X X','D D~ > S X'],
    'Orthogonal': ['N:0 N:0 > G:0 G:0','N:0 N:1 > G:1 G:2','G:0 G:0 > G:1 G:1'],
}


def point(proc,c,energy,z):
    mass = {'H':c['charged'],'D':c['fermion'],'N':c['fermion']}.get(proc[0],0.)
    p = momenta(energy,z,mass,0.)
    if ' S ' in proc:
        p[3] *= 1-(c['scalar']/energy)**2
        p[2] = p[0]+p[1]-p[3]
    return p


def generate(mg5,name,work):
    info = build(name,work/'Theory')
    slots = info['slot_map']
    vs = [k for k,p in info['particles'].items() if p['spin']==3]
    if name=='Abelian':
        labels = dict(X=vs[0],S=slots['S[0]'])
        labels.update(zip(['D','D~','H','H~'],[slots[x+'[0]'] for x in ('D.L','D.Rc','H','H*')]))
    else:
        labels = {f'G:{i}':v for i,v in enumerate(vs)}
        labels.update({f'N:{i}':slots[f'N[{i}]'] for i in range(3)})
    channels = {p:tuple(labels[x] for x in p.replace('>','').split()) for p in CHANNELS[name]}
    for proc,folder,info in standalone(mg5,work,work/'Theory',channels,info):
        print(proc,folder.name,flush=True)
        for i,c in enumerate(CARDS):
            for e,z in POINTS:
                p = point(proc,c,e,z)
                mg = run_point(folder,info,parameters(name,c),p)
                yield dict(model=name,process=proc,card=i,energy=e,cosine=z,madgraph=mg)


def run(mg5):
    rows = []
    for name in CHANNELS:
        with tempfile.TemporaryDirectory() as tmp:
            rows.extend(generate(mg5,name,Path(tmp).resolve()))
    return rows


def states(amp,values,p,ward=None):
    choices = [(p[i-1]/p[i-1,0],) if i==ward else polarizations(p[i-1])
               for i in amp.vector_legs]
    return np.concatenate([amplitudes(amp,values,p,dict(zip(amp.vector_legs,pol)))
                           for pol in product(*choices)])


def compare(rows):
    from qftgen.vector_trees import VectorTrees
    trees = {n:VectorTrees(model(n),diagonal=True) for n in CHANNELS}
    for r in rows:
        n,proc = r['model'],r['process']
        c = CARDS[r['card']]
        p = point(proc,c,r['energy'],r['cosine'])
        values = parameters(n,c)
        a = trees[n].amplitude(proc)
        z = states(a,values,p)
        avg = 1 if proc.startswith('H ') else 4
        r['symbolic'] = float(np.vdot(z,z).real*float(a.symmetry_factor)/avg)
        r['ward'] = {str(i):float(np.max(np.abs(states(a,values,p,i)))) for i in a.vector_legs}
        spin = proc[0] in 'ND'
        if spin:
            b = trees[n].amplitude(proc,basis='two')
            r['basis_error'] = float(np.max(np.abs(z-states(b,values,p))))
        r['passed'] = (r['madgraph']>0 and math.isclose(r['symbolic'],r['madgraph'],rel_tol=1e-9,abs_tol=1e-13)
                       and max(r['ward'].values())<1e-10 and r.get('basis_error',0)<1e-10)
    return sum(not r['passed'] for r in rows)


if __name__=='__main__':
    mg5 = Path(sys.argv[1]).resolve()
    rows = run(mg5)
    failed = compare(rows)
    summary = dict(qftgen=__version__,madgraph=(mg5.parent.parent/'VERSION').read_text().splitlines()[0],
                   points=len(rows),failed=failed)
    print(summary)
    Path(sys.argv[2]).write_text(json.dumps(dict(summary=summary,cards=CARDS,points=rows),
                                           indent=2,allow_nan=False)+'\n')
    raise SystemExit(bool(failed))
