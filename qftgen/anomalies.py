"""Perturbative gauge and mixed gravitational traces on left-handed matter."""
from collections import Counter
from itertools import combinations_with_replacement
from functools import lru_cache
from math import prod
import sympy as s


@lru_cache(32768)
def trace(mats):
    if len(mats)==1:
        return mats[0].trace()
    if len(mats)==2:
        return (mats[0]*mats[1]).trace()
    a,b,c=mats
    return (a*(b*c+c*b)).trace()/2


def anomalies(model):
    groups=model.spec.get('gauge_groups',[])
    n=len(groups)
    counts=Counter()
    for x in model.slots.values():
        if x.spinor:
            counts[x.blocks[:n]]+=prod(x.dims[n:])
    # Vectorlike pairs have opposite symmetrized odd traces.
    for blocks in list(counts):
        dual=tuple(tuple(a.conjugate() for a in b) for b in blocks)
        if dual==blocks:
            counts[blocks]=0
        elif counts[dual]:
            k=min(counts[blocks],counts[dual])
            counts[blocks]-=k
            counts[dual]-=k
    matter=[(b,m) for b,m in counts.items() if m]
    if not matter:
        return {}
    labels=[(j,i) for j,b in enumerate(matter[0][0]) for i in range(len(b))]
    errors={}
    for degree in (1,3):
        for legs in combinations_with_replacement(labels,degree):
            total=0
            for blocks,m in matter:
                term=m
                for j,b in enumerate(blocks):
                    mats=tuple(b[i] for k,i in legs if k==j)
                    term*=trace(mats) if mats else b[0].rows
                    if not term: break
                total+=term
            if s.simplify(total):
                key=','.join(f"{groups[j]['name']}[{i}]" for j,i in legs)
                errors[key]=str(s.simplify(total))
    return errors
