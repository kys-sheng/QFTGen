"""Cross-check AutoEFT's pure-H and two-Weyl + H reference sectors."""
from pathlib import Path
import re,csv,yaml
from itertools import product,combinations_with_replacement
from math import prod
from collections import defaultdict
from tempfile import TemporaryDirectory
import sympy as s
import qftgen as q
from qftgen import cache

root=Path(__file__).resolve().parent
def check(ok,why):
    if not ok: raise ValueError(why)

def epsilon_factors(expr):
    expr=expr.split(' * ')[0]
    if expr=='+1': return []
    return [tuple(int(j.split('_')[0])-1 for j in v.removeprefix('+').removeprefix('eps(').removesuffix(')').split(',')) for v in expr.split('*')]

def reconstruct(doc,fields,dims):
    inv=doc['invariants']
    fermions=[i for i,k in enumerate(fields) if not k.startswith('H')]
    # Both codes have the unique antisymmetric spinor bilinear for same chirality.
    check(len(inv['Lorentz'])==len(inv['SU3'])==1,'Unexpected Lorentz/color multiplicity')
    check(epsilon_factors(next(iter(inv['Lorentz'].values())))==([tuple(fermions)] if fermions else []),'spin')
    # SU(3) anti-triplet represented by the exterior square. Its epsilon
    # contracts the other triplet to delta, up to overall normalization.
    color=epsilon_factors(next(iter(inv['SU3'].values())))
    colored=[i for i,(c,w,_) in enumerate(dims) if c==3]
    if colored:
        check(len(colored)==2 and len(color)==1 and len(color[0])==3 and sorted(set(color[0]))==colored,'color')
    else: check(not color,'unexpected color')
    weak=[epsilon_factors(v) for v in inv['SU2'].values()]
    perm=doc['permutation_symmetries']
    check(len(perm)==2 and all(v==[fields.count(k)] for k,v in perm[1]['symmetry'].items()),'symmetry')
    coeff=list(map(int,perm[1]['matrix'].strip('[] \n').split()))
    check(len(coeff)==len(weak),'weak basis')
    result={}
    for idx in product(*(range(c*w) for c,w,_ in dims)):
        if colored and len({idx[i]//dims[i][1] for i in colored})!=1: continue
        a=[i%w for i,(_,w,_) in zip(idx,dims)]
        sign=1
        for i,k in enumerate(fields):
            if k.endswith('+') and dims[i][1]==2:
                # Convert a dual doublet to a Young-tableau column with epsilon.
                sign*=2*a[i]-1
                a[i]=1-a[i]
        value=sign*sum(z*prod(a[j]-a[i] for i,j in pairs) for z,pairs in zip(coeff,weak))
        if value: result[idx]=value
    return result

def proportional(a,b):
    check(a and a.keys()==b.keys(),'support mismatch')
    k=next(iter(a))
    ratio=s.cancel(s.sympify(a[k])/b[k])
    check(all(s.expand(a[i]-ratio*b[i])==0 for i in a),'coefficient mismatch')
    return ratio

def main():
    spec=q.Model.load(root/'sm1.yaml').spec
    for f in spec['fields']:
        if f['type']=='weyl': f['generations']=3
    m=q.Model(spec)
    # Work in the all-left convention. Conjugate slots are supplied to solve
    # for direct tests of the separately listed conjugate field orientations.
    alias={'H':['H'],'H+':['H*']}
    for k in ['L','Q','e','u','d']:
        tag=k if k in ('L','Q') else k+'C'
        names=[f'{k}[{j}]'+('.Rc' if tag!=k else '') for j in range(1,4)]
        alias[tag]=names
        alias[tag+'+']=[x+'bar' for x in names]
        for x in names: m.slots[x+'bar']=m.slots[x].conjugate(x+'bar',x+'bar')
    rows=[]
    for f in sorted((root/'reference').rglob('*.yml')):
        doc=yaml.safe_load(f.read_text())
        species=doc['type'][0]
        fields=[k for k,n in species.items() for _ in range(n)]
        names=[alias[k][0] for k in fields]
        ref=reconstruct(doc,fields,[m.slots[x].dims for x in names])
        check(int(doc['n_terms'])==1,'unsupported rank')
        check(all(len(alias[k])==n for k,n in doc['generations'].items()),'generation mismatch')
        count=0
        for partition in product(*(combinations_with_replacement(alias[k],n) for k,n in species.items())):
            slots=sum(partition,())
            basis=q.solve(m,slots)
            check(len(basis)==1,slots)
            ratio=proportional(ref,basis[0])
            count+=len(basis)
        check(count==doc['n_operators'],f)
        rows.append([f.parts[-5],f.stem,doc['n_operators'],count,len(ref),str(ratio)])
        print(*rows[-1],flush=True)
    check(len(rows)==18,len(rows))
    with (root/'results.csv').open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['dimension','field_content','AutoEFT','QFTGen','nonzero_gauge_entries','last_ratio_AE_over_QFTGen'])
        writer.writerows(rows)
    print(q.__version__,len(rows),'files',sum(row[3] for row in rows),'flavor assignments')
if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        cache.configure(tmp)
        main()
