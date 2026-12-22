"""Four-point derivative-sector checks only. All momenta incoming, massless."""
import csv
from itertools import permutations,product,combinations_with_replacement
from fractions import Fraction
from math import prod
from all_d6 import fields,character
from validate import root,check
import yaml

def internal(keys,p):
    return prod(character(n,tuple(fields[k][i] for k in keys),p) for i,n in [(2,3),(3,2)])

def run():
    # Opposite-chirality fermions. <1|p_1|2] = <1|p_2|2] = 0 by EOM.
    # Momentum conservation identifies the remaining two insertions with opposite signs.
    # Therefore require antisymmetry of the gauge tensor for identical scalar legs.
    actual={}
    left=[k for k,t in fields.items() if t[0]==3 and not k.endswith('+')]
    for x,y,(a,b) in product(left,left,combinations_with_replacement(['H','H+'],2)):
        keys=x,y+'+',a,b
        if sum(Fraction(fields[k][1]) for k in keys): continue
        r=internal(keys,(0,1,2,3))
        if a==b: r=(r-internal(keys,(0,1,3,2)))/2
        if r: actual[tuple(sorted(keys))]=int(9*r)
    # Four scalars. Pairwise momentum products reduce to s,t,u with s+t+u=0.
    # Their permutation character is the number of fixed pairings minus one.
    keys=('H','H','H+','H+')
    def split(i,j):
        return frozenset([frozenset([i,j]),frozenset(set(range(4))-{i,j})])
    total=0
    for p in permutations(range(4)):
        if tuple(keys[i] for i in p)!=keys: continue
        trace=sum(split(p[0],p[j])==split(0,j) for j in (1,2,3))-1
        total+=trace*internal(keys,p)
    check(total%4==0,'scalar projection')
    actual[keys]=int(total//4)
    expected={}
    for path in (root/'d6/4').glob('*D/*.yml'):
        doc=yaml.safe_load(path.read_text())
        content=doc['type'][0]
        check(content['D']==(2 if path.parent.name=='4phi_2D' else 1),'Unexpected derivative family')
        k=tuple(sorted(k for k,n in content.items() if k!='D' for _ in range(n)))
        expected[k]=doc['n_operators']
    check(actual==expected,(actual,expected))
    with (root/'derivatives.csv').open('w') as stream:
        w=csv.writer(stream)
        w.writerow(['fields','derivatives','AutoEFT','QFTGen plus kinematic adapter'])
        for k,v in sorted(actual.items()): w.writerow([' '.join(k),2 if k==keys else 1,expected[k],v])
    print(len(actual),'derivative field contents,',sum(actual.values()),'operators PASS')
if __name__=='__main__': run()
