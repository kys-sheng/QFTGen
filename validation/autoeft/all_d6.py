"""Enumerate derivative-free d6 field contents independently of AutoEFT.
Use ordered QFTGen singlets per factor, then take a signed permutation trace.
"""
from functools import lru_cache
from collections import Counter
from itertools import product,permutations,combinations_with_replacement
from math import prod
from fractions import Fraction
import sympy as s
import yaml,csv
from validate import root,check
import qftgen as q

# field: twice dimension, hypercharge, color, weak, undotted, dotted
fields={'L':(3,'-1/2','s','f','f','s'),'eC':(3,'1','s','s','f','s'),
        'Q':(3,'1/6','f','f','f','s'),'dC':(3,'1/3','b','s','f','s'),
        'uC':(3,'-2/3','b','s','f','s'),'H':(2,'1/2','s','f','s','s'),
        'GL':(4,'0','a','s','a','s'),'WL':(4,'0','s','a','a','s'),
        'BL':(4,'0','s','s','a','s')}
dual={'s':'s','f':'b','b':'f','a':'a'}
for k,(d,y,c,w,l,r) in list(fields.items()):
    fields[k+'+']=(d,str(-Fraction(y)),dual[c],dual[w],r,l)

@lru_cache(None)
def group(n):
    return q.Model(dict(global_symmetries=[dict(name='G',group='SU',N=n)],
        fields=[dict(name=k,type='complex_scalar',representations={'G':v})
                for k,v in [('f','fundamental'),('a','adjoint'),('b','anti')]]))

@lru_cache(None)
def action(n,labels):
    ts=q.solve(group(n),list(labels),ordered=True)
    if not ts: return None
    pts=[]; rows=[]
    for idx in sorted(set().union(*ts)):
        row=[v.get(idx,0) for v in ts]
        if s.Matrix(rows+[row]).rank()>len(rows): rows.append(row); pts.append(idx)
        if len(pts)==len(ts): break
    return ts,pts,s.Matrix(rows).inv()

@lru_cache(None)
def character(n,labels,p):
    loc=[i for i,k in enumerate(labels) if k!='s']
    if not loc: return 1
    result=action(n,tuple(labels[i] for i in loc))
    if result is None: return 0
    ts,pts,inv=result
    if all(p[i]==i for i in loc): return len(ts)
    perm=[loc.index(p[i]) for i in loc]
    mat=s.Matrix([[v.get(tuple(k[j] for j in perm),0) for v in ts] for k in pts])
    return (inv*mat).trace()

def count(names):
    blocks=[[j for j,y in enumerate(names) if y==x] for x in dict.fromkeys(names)]
    factors=[(n,tuple(fields[k][i] for k in names)) for i,n in enumerate([3,2,2,2],2)]
    total=0; size=0
    for images in product(*(permutations(b) for b in blocks)):
        p=list(range(len(names)))
        for b,image in zip(blocks,images):
            for i,j in zip(b,image): p[i]=j
        trace=1
        for n,labels in factors:
            trace*=character(n,labels,tuple(p))
            if not trace: break
        if not size and not trace: return 0
        # A fermion flavor cycle contributes three choices and its Grassmann sign.
        unseen=set(range(len(names)))
        while unseen:
            i=next(iter(unseen));length=0
            while i in unseen: unseen.remove(i);length+=1;i=p[i]
            if fields[names[i]][0]==3: trace*=3*(-1)**(length-1)
        total+=trace; size+=1
    check(total%size==0,names)
    return int(total//size)

def run():
    actual={}; expected={}; family={}; skipped=0; candidates=0
    for n in range(3,7):
        for names in combinations_with_replacement(sorted(fields),n):
            if sum(fields[x][0] for x in names)!=12: continue
            candidates+=1
            if sum(Fraction(fields[x][1]) for x in names): continue
            if any(sum(fields[x][i] in ('f','b') for x in names)%2 for i in (3,4,5)): continue
            if sum({'f':1,'b':-1}.get(fields[x][2],0) for x in names)%3: continue
            num=count(names)
            if num: actual[names]=num
    for f in (root/'d6').rglob('*.yml'):
        doc=yaml.safe_load(f.read_text())
        if f.parent.name.endswith('D'):
            skipped+=doc['n_operators'];continue
        key=tuple(sorted(k for k,n in doc['type'][0].items() for _ in range(n)))
        check(key not in expected,key)
        expected[key]=doc['n_operators']; family[key]=f.parent.name
    rows=sorted(actual.keys()|expected.keys())
    with (root/'dimension6.csv').open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['AutoEFT family','fields','AutoEFT','QFTGen plus adapter'])
        for k in rows: writer.writerow([family.get(k,''),' '.join(k),expected.get(k,0),actual.get(k,0)])
    print(candidates,'candidate field multisets;',len(actual),'nonzero;',sum(actual.values()),'vs',sum(expected.values()),'operators;',skipped,'derivative operators excluded')
    check(actual==expected,[(k,actual.get(k),expected.get(k)) for k in rows if actual.get(k)!=expected.get(k)])
if __name__=='__main__': run()
