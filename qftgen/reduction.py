"""Exact ordered-to-statistics-projected contraction maps."""
from collections import defaultdict
from itertools import permutations, product
from math import prod
import sympy as s
from .compiler import candidates
from .invariants import solve


def project(names,tensor):
    """Average over permutations of equal fields including full gauge indices."""
    groups = [[j for j,y in enumerate(names) if y==x] for x in dict.fromkeys(names)]
    result = defaultdict(int)
    actions = [list(permutations(p)) for p in groups]
    size = prod(map(len,actions))
    for perm in product(*actions):
        order = list(range(len(names)))
        for src,dst in zip(groups,perm):
            for i,j in zip(src,dst):
                order[i]=j
        for idx,v in tensor.items():
            result[tuple(idx[i] for i in order)] += v/size
    return {i:v for i,v in result.items() if v}


def reduction(model,*,tensor_format="auto"):
    """For each canonical multiset, O_ordered = P O_independent, without couplings."""
    from .compact import choose_format,Solver
    engine = Solver(model) if choose_format(model,tensor_format)=='factorized' else None
    blocks = []
    offset = 0
    for kind,dim,names,basis,hc in candidates(model,engine.solve if engine else solve):
        if engine:
            projected=engine.ordered.get(tuple(names),[])
            raw=list(engine.recipes.get(tuple(names),{}).values())
        else:
            raw=solve(model,names,ordered=True)
            projected=[project(names,t) for t in raw]
        if not raw:
            continue
        keys = sorted(set().union(*basis,*projected))
        if basis:
            mat = s.Matrix([[t.get(k,0) for t in basis] for k in keys])
            rhs = s.Matrix([[t.get(k,0) for t in projected] for k in keys])
            pivots = mat.T.rref()[1]
            inv = mat.extract(pivots,range(len(basis))).inv()
            coeff = inv*rhs.extract(pivots,range(len(raw)))
            if any(s.simplify(x)!=0 for x in mat*coeff-rhs) or coeff.rank()!=len(basis):
                raise ArithmeticError(f'Reduction failed for {names}')
            rows = [[str(s.simplify(x)) for x in row] for row in coeff.T.tolist()]
        else:
            if any(projected):
                raise ArithmeticError(f'Unexpected nonzero projection for {names}')
            rows = [[] for _ in raw]
        ids = [f'C{offset+i+1}' for i in range(len(basis))]
        offset += len(basis)
        blocks.append(dict(slots=list(names),kind=kind,tensor_ids=ids,
                   ordered=raw if engine else [[[list(i),str(v)] for i,v in sorted(t.items())] for t in raw],
                   P=rows,add_hc=hc))
    result=dict(convention='O_ordered = P O_basis. Bare contractions before prefactors and h.c.; conjugate scalar multisets represented once.',blocks=blocks)
    if engine:
        result.update(tensor_format='factorized',library=engine.library)
    return result


def reduce_coefficients(block, coefficients):
    """Transpose action on coefficients of ordered bare operators within a block."""
    if len(coefficients) != len(block['P']):
        raise ValueError('Provide one coefficient per ordered tensor')
    return {key:s.simplify(sum(s.sympify(row[j])*c for row,c in zip(block['P'],coefficients)))
            for j,key in enumerate(block['tensor_ids'])}
