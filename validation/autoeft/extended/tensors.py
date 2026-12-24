"""Read the derivative-free AutoEFT 1.0.1 tensor subset used by this archive."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial
import re

import sympy as sp

from qftgen import algebra


def sign(values):
    return (-1)**sum(x > y for i,x in enumerate(values) for y in values[i+1:])


@lru_cache(None)
def epsilon(n):
    return [(p,sign(p)) for p in permutations(range(n))]


@lru_cache(None)
def embedding(n, shape, dual, real):
    """AutoEFT ordered fundamental indices -> (QFTGen component, factor) terms."""
    out = defaultdict(list)
    if not shape:
        out[()].append((0,sp.S.One))
    elif n == 2 and len(shape) == 1:
        degree = shape[0]
        if real:
            if degree != 2:
                raise ValueError('Only the real SU(2) triplet is supported here')
            # The adjoint action on T_a becomes a symmetric spinor via T_a epsilon.
            eps = sp.Matrix([[0,1],[-1,0]])
            for a,t in enumerate(algebra('SU',2)[0]):
                for idx,v in (t*eps).todok().items():
                    out[idx].append((a,v))
        else:
            for idx in product(range(2),repeat=degree):
                k = sum(idx)
                factor = 1/sp.sqrt(comb(degree,k))
                if dual:
                    factor *= (-1)**k
                    k = degree-k
                out[idx].append((k,factor))
    elif shape == (1,)*len(shape) and 0 < len(shape) < n and not real:
        # Antifundamentals are stored as conjugate vectors in QFTGen.
        size = len(shape)
        if size == n-1:
            size, dual = 1, not dual
        width = n-size if dual else size
        norm = sp.sqrt(factorial(width))
        for a,subset in enumerate(combinations(range(n),size)):
            indices = tuple(i for i in range(n) if i not in subset) if dual else subset
            for idx in permutations(indices):
                out[idx].append((a,sign(idx+subset if dual else idx)/norm))
    else:
        raise ValueError(f'Unsupported SU({n}) Young shape {shape}')
    return dict(out)


def parse(expr, fields):
    """Parse the signed product and validate the printed field/index ordering."""
    factors = expr.split(' * ')
    if len(factors) != 2 or factors[0][:1] not in ('+', '-'):
        raise ValueError(f'Unsupported invariant {expr}')
    slots = factors[1].split('*')
    if len(slots) != len(fields):
        raise ValueError('Unexpected field count')
    refs = []
    for i,(name,slot) in enumerate(zip(fields,slots),1):
        m = re.fullmatch(re.escape(name)+r'(?:\(([0-9_,~]+)\))?',slot)
        if not m:
            raise ValueError(f'Unexpected slot {slot} for {name}')
        labels = m[1].split(',') if m[1] else []
        if any(not x.startswith(f'{i}_') for x in labels):
            raise ValueError('Index points at the wrong slot')
        refs.append(labels)
    body = factors[0][1:]
    eps = []
    if body != '1':
        for term in body.split('*'):
            m = re.fullmatch(r'eps\(([0-9_,~]+)\)',term)
            if not m:
                raise ValueError(f'Unsupported factor {term}')
            eps.append(m[1].split(','))
    used = sum(eps,[])
    if sorted(used) != sorted(sum(refs,[])) or len(set(used)) != len(used):
        raise ValueError('Expected every index exactly once')
    return (1 if factors[0][0]=='+' else -1), refs, eps


def lorentz(expr, fields, spec):
    phase, refs, eps = parse(expr,fields)
    fermions = [i for i,f in enumerate(fields) if
                spec['fields'][f.rstrip('+')]['representations'].get('Lorentz') == '-1/2']
    if not fermions and not eps:
        return phase
    if len(fermions) != 2 or len(eps) != 1:
        raise ValueError('Expected one Weyl bilinear')
    suffix = '~' if fields[fermions[0]].endswith('+') else ''
    labels = [f'{i+1}_1{suffix}' for i in fermions]
    if any(fields[i].endswith('+') != bool(suffix) for i in fermions):
        raise ValueError('Mixed Weyl chirality')
    if eps[0] == labels:
        return phase
    if eps[0] == labels[::-1]:
        return -phase
    raise ValueError('Unexpected spinor indices')


def gauge(expr, fields, spec, group):
    phase, refs, eps = parse(expr,fields)
    n = spec['symmetries']['sun_groups'][group]['N']
    if any(len(block)!=n for block in eps):
        raise ValueError('Wrong epsilon dimension')
    tables = []
    for name,labels in zip(fields,refs):
        field = spec['fields'][name.rstrip('+')]
        reps = field['representations']
        shape = tuple(reps.get(group,[]))
        real = (n==2 and shape==(2,) and 'Lorentz' not in reps and
                not field.get('conjugate',False))
        table = embedding(n,shape,name.endswith('+'),real)
        if len(labels)!=len(next(iter(table))):
            raise ValueError(f'Incorrect index count on {name}')
        tables.append(table)
    out = defaultdict(int)
    for choices in product(epsilon(n), repeat=len(eps)):
        assignment = {}
        value = phase
        for labels,(indices,parity) in zip(eps,choices):
            assignment.update(zip(labels,indices))
            value *= parity
        pieces = [t.get(tuple(assignment[x] for x in labels), ())
                  for t,labels in zip(tables,refs)]
        for row in product(*pieces):
            idx,coeff = zip(*row)
            out[idx] += value*sp.prod(coeff)
    dims = [max(i for vals in table.values() for i,_ in vals)+1 for table in tables]
    return dims,{i:v for i,v in out.items() if v}


def contractions(data, spec):
    fields = [k for k,count in data['type'][0].items() for _ in range(count)]
    vector = data['permutation_symmetries'][0]['vector'].split(' * ')
    groups = list(spec['symmetries'].get('sun_groups',{}))
    if vector != ['Lorentz']+groups or set(vector)!=set(data['invariants']):
        raise ValueError(f'Unexpected tensor product {vector}')
    factors = []
    for g in vector:
        block = data['invariants'][g]
        terms = []
        for i in range(1,len(block)+1):
            expr = block[f'O({g},{i})']
            if g == 'Lorentz':
                terms.append(([1]*len(fields),{(0,)*len(fields):lorentz(expr,fields,spec)}))
            else:
                terms.append(gauge(expr,fields,spec,g))
        factors.append(terms)
    basis = []
    for combo in product(*factors):
        tensor = {(0,)*len(fields):sp.S.One}
        for dims,part in combo:
            tensor = {tuple(i*d+j for i,d,j in zip(x,dims,y)):a*b
                      for x,a in tensor.items() for y,b in part.items()}
        basis.append(tensor)
    return fields,basis


def flavours(shape, copies):
    labels = range(1,copies+1)
    if len(shape)==1:
        return combinations_with_replacement(labels,shape[0])
    if all(i==1 for i in shape):
        return combinations(labels,len(shape))
    raise ValueError(f'Mixed Young symmetry {shape} is outside the adapter')


def operators(data, spec):
    fields,basis = contractions(data,spec)
    count = 0
    for sector,block in enumerate(data['permutation_symmetries'][1:],1):
        choices = []
        for name,mult in data['type'][0].items():
            shape = block['symmetry'][name]
            if sum(shape)!=mult:
                raise ValueError('Flavour multiplicity mismatch')
            choices.append(list(flavours(shape,data['generations'][name])))
        rows = block['matrix'].splitlines()
        if len(rows)!=block['n_terms']:
            raise ValueError('Unexpected permutation matrix height')
        start = count
        for row,raw in enumerate(rows,1):
            if not re.fullmatch(r'\[[-+0-9 /]+\]',raw.strip()):
                raise ValueError('Unsupported matrix syntax')
            weights = list(map(sp.Rational,raw.strip()[1:-1].split()))
            if len(weights)!=len(basis):
                raise ValueError('Unexpected permutation matrix width')
            tensor = defaultdict(int)
            for w,t in zip(weights,basis):
                for idx,v in t.items():
                    tensor[idx] += w*v
            for flavours_by_species in product(*choices):
                slots = tuple(zip(fields,sum(flavours_by_species,())))
                yield slots, sector, row, tensor
                count += 1
        if count-start != block['n_operators']:
            raise ValueError('Flavour sector count mismatch')
    if count!=data['n_operators']:
        raise ValueError('Operator count mismatch')
