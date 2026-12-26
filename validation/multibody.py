"""Enumerate the complete direct 3/4-body Higgs-portal pair sample in MadGraph."""
from itertools import combinations_with_replacement as pairs
from pathlib import Path
import json
import sys

from qftgen import Model, __version__
from qftgen.collider import catalogue
from qftgen.collider_sm import project
from .collider import PARTONS


def reference(b,import_ufo):
    m=import_ufo.import_model('sm-full')
    m['conserved_charge']={'charge'}
    m['particles'].append(b.Particle(dict(name='chi',antiname='chi',spin=1,color=1,
                                          charge=0.,pdg_code=9001,self_antipart=True)))
    m['particle_dict']=m['particles'].generate_dict()
    # Explicit graph fixture. The three light-quark Yukawas are absent in sm-full.
    vertices=[(9001,9001,25),(9001,9001,25,25),(9001,)*4]
    vertices.extend((25,q,-q) for q in (1,2,3))
    for legs in vertices:
        ps=b.ParticleList([m.get_particle(i) for i in legs])
        m['interactions'].append(b.Interaction(dict(id=len(m['interactions'])+1,
            particles=ps,orders={'QED':len(legs)-2})))
    m['interaction_dict']=m['interactions'].generate_dict()
    m.actualize_dictionaries()
    return m


def check(root):
    sys.path.insert(0,str(root))
    from models import import_ufo
    from madgraph import InvalidCmd
    from madgraph.core import base_objects as b, diagram_generation as dg
    m=reference(b,import_ufo)
    spec=Model.load(Path(__file__).resolve().parents[1]/'examples/sm_portal.yaml').spec
    t=project(spec)
    ids=dict(PARTONS,t=6,a=22,Z=23,h=25,chi=9001,ve=12,vmu=14,vtau=16)
    ids.update({'W+':24,'e-':11,'mu-':13,'tau-':15})
    ids.update({t.anti[x]:-n for x,n in list(ids.items()) if t.anti[x]!=x})
    assert set(ids)==set(t.anti)
    data=catalogue(t,depth=0,max_production=4)
    channels={(r['initial'],r['primary']) for r in data['production'] if len(r['primary'])>=3}
    finals=[tuple(sorted(('chi','chi')+rest)) for n in (1,2) for rest in pairs(sorted(t.sm),n)]
    finals.append(('chi',)*4)
    assert all(f in finals for _,f in channels)
    mismatches=[]
    counts={n:dict(total=0,positive=0,rejected=0) for n in (3,4)}
    for initial in pairs(sorted(PARTONS),2):
        for final in finals:
            row=counts[len(final)]
            row['total']+=1
            legs=b.LegList([b.Leg(dict(id=ids[x],state=i>=2)) for i,x in enumerate(initial+final)])
            try:
                diagrams=dg.Amplitude(b.Process(dict(legs=legs,model=m))).get('diagrams')
            except InvalidCmd as exc:
                if not str(exc).startswith(('No charge conservation','The number of fermion is odd',
                                                'The number of of incoming/outcoming fermions are different')):
                    raise
                row['rejected']+=1
                diagrams=[]
            row['positive']+=int(bool(diagrams))
            if bool(diagrams)!=((initial,final) in channels):
                mismatches.append(dict(initial=initial,final=final,madgraph=bool(diagrams)))
    return dict(qftgen=__version__,madgraph=(root/'VERSION').read_text().splitlines()[0],
                counts=counts,mismatches=mismatches)


if __name__=='__main__':
    report=check(Path(sys.argv[1]).resolve())
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n')
    print(report['counts'],len(report['mismatches']))
    raise SystemExit(bool(report['mismatches']))
