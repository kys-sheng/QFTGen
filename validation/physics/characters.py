"""Small-model reference counts from torus characters, independent of QFTGen."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def neg(v):
    return tuple(-x for x in v)


def factor(g, rep):
    """Weights including multiplicities, and positive roots. Use integral coordinates."""
    family, n = g['group'], g.get('N', 0)
    if family == 'U1':
        return [(Fraction(str(rep)),)], []
    if family == 'Z':
        return [(rep,)], []
    if family == 'SU':
        rank = n-1
        e = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
        basic = e + [(-1,)*rank]
        roots = [add(x, neg(y)) for x,y in combinations(basic, 2)]
    elif family in ('SO', 'USp') and n >= 3:
        rank = n//2
        e = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
        basic = e + list(map(neg,e)) + [(0,)*rank]*(n%2)
        roots = [add(x,z) for x,y in combinations(e,2) for z in (y,neg(y))]
        if n%2:
            roots += e
        if family == 'USp':
            roots += [add(x,x) for x in e]
    elif family == 'G2':
        rank = 2
        short = [(1,0),(1,1),(2,1)]
        basic = [(0,0)] + short + list(map(neg,short))
        roots = short + [(0,1),(3,1),(3,2)]
    else:
        raise ValueError(f'No reference root system for {g}')
    if rep == 'singlet':
        return [(0,)*rank], roots
    if rep == 'adjoint':
        return [(0,)*rank]*rank + roots + list(map(neg,roots)), roots
    if rep in ('fundamental','vector','anti'):
        return (list(map(neg,basic)) if rep == 'anti' else basic), roots
    if family == 'SU' and n == 2 and isinstance(rep,dict) and 'dynkin' in rep:
        j, = rep['dynkin']
        return [(i,) for i in range(-j,j+1,2)], roots
    raise ValueError(f'No reference weights for {g}, {rep}')


def reference(spec):
    groups = spec.get('gauge_groups',[]) + spec.get('global_symmetries',[])
    weights, dual, bosons, fermions = {}, {}, [], []
    roots, moduli = [], []
    for g in groups:
        default = 0 if g['group'] in ('U1','Z') else 'singlet'
        unit, positive = factor(g,default)
        offset = len(moduli)
        moduli.extend([g['N'] if g['group']=='Z' else 0]*len(unit[0]))
        roots.extend((offset,r) for r in positive)
    zero = (0,)*len(moduli)
    # Weyl integration for a class function: take CT of chi * product(1-e^alpha).
    denominator = Counter({zero:1})
    for start,r in roots:
        root = zero[:start]+r+zero[start+len(r):]
        for w,c in list(denominator.items()):
            denominator[add(w,root)] -= c
        denominator = Counter({w:c for w,c in denominator.items() if c})

    def field_weights(field, right=False):
        blocks = []
        for g in groups:
            key = 'charges' if g['group']=='Z' else 'representations'
            assignments = field.get(key,{})
            if right:
                assignments = field.get('right_'+key,assignments)
            default = 0 if g['group'] in ('U1','Z') else 'singlet'
            blocks.append(factor(g,assignments.get(g['name'],default))[0])
        return [sum(t,()) for t in product(*blocks)]

    for f in spec['fields']:
        copies = f.get('generations',1)
        for i in range(copies):
            name = f['name']+(f'[{i+1}]' if copies>1 else '')
            kind = f['type']
            w = field_weights(f)
            if kind.endswith('scalar'):
                dual[name] = name
                if kind == 'complex_scalar':
                    dual[name], dual[name+'*'] = name+'*', name
                    weights[name+'*'] = list(map(neg,w))
                    bosons.append(name+'*')
                bosons.append(name)
            elif kind == 'dirac':
                weights[name+'.Rc'] = list(map(neg,field_weights(f,True)))
                fermions.append(name+'.Rc')
                name += '.L'
                fermions.append(name)
            else:
                if f.get('chirality') == 'R':
                    name += '.Rc'
                    w = list(map(neg,w))
                fermions.append(name)
            weights[name] = w

    def multiplicity(names):
        # Symmetrize full multiplet weights. For two equal left Weyl slots
        # Grassmann exchange cancels the antisymmetric Lorentz epsilon.
        chi = Counter({zero:1})
        for name,power in Counter(names).items():
            sym = Counter(add(*t) for t in combinations_with_replacement(weights[name],power))
            out = Counter()
            for a,x in chi.items():
                for b,y in sym.items():
                    out[add(a,b)] += x*y
            chi = out
        return sum(c*denominator[tuple((-v)%m if m else -v for v,m in zip(w,moduli))]
                   for w,c in chi.items())

    result = {}
    for degree in range(1,5):
        for names in combinations_with_replacement(sorted(bosons),degree):
            partner = tuple(sorted(dual[k] for k in names))
            if names <= partner:
                result[names] = multiplicity(names)
    for pair in combinations_with_replacement(fermions,2):
        for tail in [()] + [(b,) for b in bosons]:
            names = tuple(sorted(pair+tail))
            result[names] = multiplicity(names)
    return weights, dual, result
