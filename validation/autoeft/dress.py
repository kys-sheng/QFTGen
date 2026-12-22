"""Indirect check of compiled SM parameters via gauge-singlet Higgs dressing."""
import re
from collections import Counter
import yaml
import sympy as s
import qftgen as q
from qftgen.reduction import project
from validate import root,check,proportional,reconstruct

def run():
    spec=q.Model.load(root/'sm1.yaml').spec
    for f in spec['fields']:
        if f['type']=='weyl': f['generations']=3
    model=q.Model(spec)
    names={'H':'H','H*':'H+','L':'L','Q':'Q','u.Rc':'uC','d.Rc':'dC','e.Rc':'eC'}
    for mode in ('expanded','factorized'):
        data=q.compile_model(model,tensor_format=mode)
        counts=Counter()
        for term in data['operators']:
            fields=[names[re.sub(r'\[\d+\]','',k)] for k in term['slots']]
            tensor={tuple(i):s.Rational(v) for i,v in q.entries(model,data,term)}
            for _ in range((6-term['dimension'])//2):
                fields+=['H','H+']
                tensor={idx+(i,i):v for idx,v in tensor.items() for i in range(2)}
            order=sorted(range(len(fields)),key=lambda j:list(names.values()).index(fields[j]) if fields[j].startswith('H') else -10+list(names.values()).index(fields[j]))
            fields=[fields[j] for j in order]
            tensor=project(fields,{tuple(idx[j] for j in order):v for idx,v in tensor.items()})
            name='_'.join(str(n)+k for k,n in Counter(fields).items())
            path,=(root/'reference/6').rglob(name+'.yml')
            doc=yaml.safe_load(path.read_text())
            check(fields==[k for k,n in doc['type'][0].items() for _ in range(n)],'ordering')
            dims=[(3 if k in ['Q','dC','uC'] else 1,2 if k in ['L','Q','H','H+'] else 1,1) for k in fields]
            proportional(reconstruct(doc,fields,dims),tensor)
            counts[term['kind']]+=1
        check(counts==dict(mass2=1,quartic=1,yukawa=27),counts)
        print(mode,dict(counts),'dressed tensors PASS')
if __name__=='__main__': run()
