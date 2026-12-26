"""Cross-check symbolic process presence against MadGraph without event generation."""
from itertools import combinations_with_replacement as pairs
import json
from pathlib import Path
import sys

from qftgen import Model, __version__
from qftgen.collider import production
from qftgen.collider_sm import project

PARTONS={'g':21,'u':2,'d':1,'s':3,'c':4,'b':5}
PARTONS.update({x+'~':-n for x,n in list(PARTONS.items()) if n!=21})
EXTRA={'N:0':9001,'N:+1':9002,'N:-1':-9002,'D:0':9003,'D:0~':-9003,
       'D:-1':9004,'D:-1~':-9004,'T:0':9005,'T:+1':9006,'T:-1':-9006}


def reference(b,import_ufo):
    """Independent graph fixture for sm_multiplets.yaml, no numerical couplings."""
    m=import_ufo.import_model('sm-full')
    m['conserved_charge']={'charge'}
    for code,spin,charge,real in [(9001,2,0,True),(9002,2,1,False),(9003,2,0,False),
                                  (9004,2,-1,False),(9005,1,0,True),(9006,1,1,False)]:
        name='x'+str(code)
        m['particles'].append(b.Particle(dict(name=name,antiname=name if real else name+'~',
            spin=spin,color=1,charge=float(charge),pdg_code=code,self_antipart=real)))
    m['particle_dict']=m['particles'].generate_dict()
    vertices=[(23,9003,-9003),(25,9005,9005),(25,9006,-9006)]
    for p in (9002,9004,9006):
        vertices.extend([(22,p,-p),(23,p,-p)])
    for a,c in [(9001,-9002),(-9003,9004),(9005,-9006)]:
        vertices.extend([(24,a,c),(-24,a if a in (9001,9005) else -a,-c)])
    # QFTGen retains light Yukawas. MG's sm-full drops u, d and s.
    vertices.extend((25,q,-q) for q in (1,2,3))
    for legs in vertices:
        ps=b.ParticleList([m.get_particle(i) for i in legs])
        assert abs(sum(p.get_charge() for p in ps))<1e-10
        m['interactions'].append(b.Interaction(dict(id=len(m['interactions'])+1,
            particles=ps,orders={'QED':1})))
    m['interaction_dict']=m['interactions'].generate_dict()
    m.actualize_dictionaries()
    return m


def check(root):
    sys.path.insert(0,str(root))
    from models import import_ufo
    from madgraph import InvalidCmd
    from madgraph.core import base_objects as b, diagram_generation as dg
    m=reference(b,import_ufo)
    spec=Model.load(Path(__file__).resolve().parents[1]/'examples/sm_multiplets.yaml').spec
    t=project(spec)
    assert set(t.components)==set(EXTRA)
    channels=production(t,5)
    mismatches=[]
    allowed=[]
    total=0
    rejected=0
    for incoming in pairs(sorted(PARTONS),2):
        for final in pairs(sorted(EXTRA),2):
            total+=1
            ids=[PARTONS[x] for x in incoming]+[EXTRA[x] for x in final]
            legs=b.LegList([b.Leg(dict(id=x,state=i>=2)) for i,x in enumerate(ids)])
            try:
                diagrams=dg.Amplitude(b.Process(dict(legs=legs,model=m))).get('diagrams')
            except InvalidCmd as exc:
                if not str(exc).startswith(('No charge conservation','The number of fermion is odd')):
                    raise
                rejected+=1
                diagrams=[]
            label=' '.join(incoming)+' > '+' '.join(final)
            if diagrams:
                allowed.append(label)
            if bool(diagrams)!=((incoming,final) in channels):
                mismatches.append(dict(process=label,madgraph=bool(diagrams)))
    return dict(qftgen=__version__,madgraph=(root/'VERSION').read_text().splitlines()[0],
                total=total,rejected_by_selection_rules=rejected,positive=len(allowed),negative=total-len(allowed),
                mismatches=mismatches,allowed=allowed)


if __name__=='__main__':
    report=check(Path(sys.argv[1]).resolve())
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n')
    print({k:v for k,v in report.items() if k!='allowed'})
    raise SystemExit(bool(report['mismatches']))
