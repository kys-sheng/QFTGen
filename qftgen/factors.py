"""Ordered singlets factor across gauge groups. Statistics acts diagonally."""
from functools import lru_cache
from itertools import product
from math import prod
import sympy as s
from .model import Slot


@lru_cache(128)
def _single(blocks,limit):
    from .invariants import _solve
    slots=[Slot(str(j),None,(b,),(),"factor") for j,b in enumerate(blocks)]
    return _solve(slots,[x.name for x in slots],True,limit)


def factorized(slots,names,ordered,limit):
    from .reduction import project
    blocks=list(zip(*(x.blocks for x in slots)))
    bases=[None]*len(blocks)
    for i in sorted(range(len(blocks)),key=lambda i:prod(t[0].rows for t in blocks[i])):
        bases[i]=_single(blocks[i],limit)
        if not bases[i]:
            return []
    if prod(map(len,bases))>limit:
        raise ValueError("Increase limits.solutions for ordered product singlets")
    strides=[[prod(x.dims[f+1:]) for x in slots] for f in range(len(blocks))]
    result=[]
    pivots={}
    for combo in product(*bases):
        raw={}
        for entries in product(*(t.items() for t in combo)):
            key=tuple(sum(entry[0][j]*stride[j] for entry,stride in zip(entries,strides))
                      for j in range(len(names)))
            raw[key]=prod(entry[1] for entry in entries)
        if ordered:
            result.append(raw)
            continue
        vector=project(names,raw)
        # Sparse exact elimination after simultaneous exchange of all factors.
        for key,row in pivots.items():
            value=vector.get(key,0)
            if value:
                for idx,v in row.items():
                    vector[idx]=vector.get(idx,0)-value*v
        vector={k:s.expand(v) for k,v in vector.items() if v}
        vector={k:v for k,v in vector.items() if v}
        if vector:
            pivot=min(vector)
            pivots[pivot]={k:v/vector[pivot] for k,v in vector.items()}
            result.append(pivots[pivot])
    return result
