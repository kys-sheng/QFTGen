"""Evaluate exact spin sums against the standalone MadGraph reference cards."""
import json
import math
from pathlib import Path
import sys

from qftgen import FermionTrees, VectorTrees, __version__
from .models import model, parameters
from .reference import momenta, sq
from .vector import point


def validate():
    rows = []
    for module,engine in [('fermion',FermionTrees),('vector',VectorTrees)]:
        data = json.loads(Path(__file__).with_name(module+'_results.json').read_text())
        cache = {}
        for r in data['points']:
            name,proc = r['model'],r['process']
            if (name,proc) not in cache:
                print(proc,flush=True)
                trees = engine(model(name),diagonal=True)
                a = trees.amplitude(proc)
                if a.fermion_legs:
                    b = trees.amplitude(proc,basis='two')
                    if a.contributions!=b.contributions:
                        raise ValueError(f'Basis mismatch for {proc}')
                cache[name,proc] = a.averaged*a.symmetry_factor
            expr = cache[name,proc]
            c = data['cards'][r['card']]
            env = parameters(name,c)
            if 'energy' in r:
                if module=='vector':
                    p = point(proc,c,r['energy'],r['cosine'])
                else:
                    mf = {'S':c['scalar'],'H':c['charged']}.get(proc.split()[-2],c['fermion'])
                    p = momenta(r['energy'],r['cosine'],c['fermion'],mf)
                env.update(s=sq(p[0]+p[1]),t=sq(p[0]-p[2]))
            value = float(expr.evalf(25,subs={x:env[x.name] for x in expr.free_symbols}))
            mg = r['madgraph']
            ok = math.isclose(value,mg,rel_tol=1e-9,abs_tol=1e-13)
            rows.append(dict(source=module,process=proc,model=name,card=r['card'],
                             energy=r.get('energy'),cosine=r.get('cosine'),madgraph=mg,
                             spin_sum_with_weights=value,relative_error=abs(value/mg-1),passed=ok))
            if not ok:
                print(rows[-1],flush=True)
    return rows


if __name__=='__main__':
    rows = validate()
    failed = sum(not r['passed'] for r in rows)
    summary = dict(qftgen=__version__,points=len(rows),failed=failed,
                   max_relative_error=max(r['relative_error'] for r in rows))
    print(summary)
    Path(sys.argv[1]).write_text(json.dumps(dict(summary=summary,points=rows),indent=2,allow_nan=False)+'\n')
    raise SystemExit(bool(failed))
