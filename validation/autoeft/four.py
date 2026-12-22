"""Adapter test only. Four left Weyl spinors, no derivatives, one repeated species at most."""
from itertools import permutations, product
from collections import Counter
import sympy as s
import yaml
import qftgen as q
from validate import root,check

def run():
    sm=q.Model.load(root/'sm1.yaml')
    aux=q.Model(dict(global_symmetries=[dict(name='spin',group='SU',N=2)],
        fields=[dict(name='z',type='complex_scalar',representations={'spin':'fundamental'})]))
    spin=q.solve(aux,['z']*4,ordered=True)
    check(len(spin)==2,'spin dimension')
    for f in sorted((root/'four').glob('*.yml')):
        doc=yaml.safe_load(f.read_text())
        species=doc['type'][0]
        names=[k for k,n in species.items() for _ in range(n)]
        slots=[k[0]+'.Rc' if k.endswith('C') else k for k in names]
        internal=q.solve(sm,slots,ordered=True)
        columns=[{tuple(zip(i,j)):v*w for i,v in a.items() for j,w in b.items()} for a,b in product(internal,spin)]
        rep=max(species,key=species.get)
        loc=[i for i,k in enumerate(names) if k==rep]
        n=len(loc)
        check(sum(m>1 for m in species.values())<=1 and n<=3,'scope')
        # Trace the action of simultaneous permutations on the ordered invariant space.
        points=[]; rows=[]
        for idx in sorted(set().union(*columns)):
            row=[c.get(idx,0) for c in columns]
            if s.Matrix(rows+[row]).rank()>len(rows): rows.append(row);points.append(idx)
            if len(rows)==len(columns): break
        inv=s.Matrix(rows).inv()
        total=0; sym=0; anti=0
        for perm in permutations(range(n)):
            p=list(range(4))
            for i,j in enumerate(perm): p[loc[i]]=loc[j]
            def act(idx): return tuple(idx[j] for j in p)
            R=inv*s.Matrix([[c.get(act(idx),0) for c in columns] for idx in points])
            sign=(-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
            # Anticommuting fields contribute sign. Each flavor cycle has three choices.
            unseen=set(range(4)); cycles=0
            while unseen:
                a=next(iter(unseen)); cycles+=1
                while a in unseen: unseen.remove(a); a=p[a]
            tr=R.trace()*sign
            total+=tr*3**cycles
            sym+=tr; anti+=sign*tr
        fact=s.factorial(n)
        total/=fact; sym/=fact; anti/=fact
        mult={(n,):sym}
        if n>1: mult[(1,)*n]=anti
        if n==3: mult[(2,1)]=(len(columns)-sym-anti)/2
        expected=Counter()
        for row in doc['permutation_symmetries'][1:]:
            expected[tuple(row['symmetry'][rep])]+=row['n_terms']
        check(mult==expected and total==doc['n_operators'] and sum(mult.values())==doc['n_terms'],(f,total,mult,expected))
        print(f.stem,'ordered rank',len(columns),'flavor symmetry multiplicities',mult,'operator count',total,'PASS')
if __name__=='__main__': run()
