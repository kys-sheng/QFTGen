"""Cross-check symbolic scalar trees against freshly generated MadGraph C++."""
import argparse
import json
import math
from pathlib import Path
import tempfile

import numpy as np
from qftgen import Model, ScalarTrees, compile_model, export_ufo, __version__
from .__main__ import standalone, run_point, POINTS
from .reference import momenta, sq

EXAMPLE = Path(__file__).resolve().parents[2]/'examples/scattering.yaml'
CARDS = [dict(g_X=g, Mmass2_1=m, Mmass2_2=h, cubic_1=a, cubic_2=b,
              quartic_1=q, quartic_2=r, quartic_3=z)
         for g,m,h,a,b,q,r,z in [(0.23,64.,180.,71.,-83.,0.4,0.12,0.31),
                                  (0.36,88.,195.,-57.,142.,0.28,-0.23,0.16)]]


def predicted(tree,card,energy,cosine):
    if len(tree.incoming)==1:
        m,h = card['Mmass2_1'],card['Mmass2_2']
        k = math.sqrt((h/2)**2-m**2)
        p = np.array([[h,0,0,0],[h/2,0,0,k],[h/2,0,0,-k]])
        values = card
    else:
        masses = [card[str(x)] for x in tree.masses]
        p = momenta(energy,cosine,masses[0],masses[2])
        values = dict(card,s=energy**2,t=sq(p[0]-p[2]),u=sq(p[0]-p[3]))
    expr = tree.squared*tree.symmetry_factor
    return p,float(expr.subs({x:values[x.name] for x in expr.free_symbols}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path)
    parser.add_argument('--report',type=Path,required=True)
    args = parser.parse_args()
    model = Model.load(EXAMPLE)
    data = compile_model(model)
    engine = ScalarTrees(model,data,diagonal=True)
    rows = []
    for processes in (['S > H H~'], ['S S > S S','H H~ > S S','H H~ > H H~','H H > H H']):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp).resolve()
            package = work/'ScalarChecks'
            info = export_ufo(model,data,package,diagonal=True)
            channels = {key:tuple(engine.lookup[x] for x in key.split() if x!='>') for key in processes}
            for key,folder,_ in standalone(args.mg5.resolve(),work,package,channels,info):
                tree = engine.amplitude(key)
                for i,card in enumerate(CARDS):
                    points = POINTS if len(tree.incoming)==2 else [(card['Mmass2_2'],None)]
                    for energy,cosine in points:
                        p,ref = predicted(tree,card,energy,cosine)
                        mg = run_point(folder,info,card,p)
                        ok = math.isfinite(ref) and ref>0 and math.isclose(mg,ref,rel_tol=1e-9)
                        rows.append(dict(process=key,card=i,energy=energy,cosine=cosine,
                                         symbolic=ref,madgraph=mg,passed=ok))
                        if not ok:
                            print(rows[-1])
    failed = sum(not r['passed'] for r in rows)
    version = (args.mg5.resolve().parent.parent/'VERSION').read_text().splitlines()[0].split('=')[-1].strip()
    summary = dict(qftgen=__version__,madgraph=version,points=len(rows),failed=failed)
    print(summary)
    args.report.write_text(json.dumps(dict(summary=summary,cards=CARDS,points=rows),
                                      indent=2,allow_nan=False)+'\n')
    return int(bool(failed))


if __name__=='__main__':
    raise SystemExit(main())
