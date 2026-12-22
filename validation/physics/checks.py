"""Audit the emitted coefficients, including zeros outside the sparse support."""
from collections import Counter, defaultdict
from itertools import combinations
from math import factorial, prod

import sympy as sp

from qftgen import Model, compile_model, entries
from qftgen.cache import scalar
from .characters import reference


class Mismatch(AssertionError):
    pass


def require(ok, message):
    if not ok:
        raise Mismatch(message)


def gauge(model, names, tensor):
    slots = [model.slots[k] for k in names]
    for g, label in enumerate(model.groups):
        strides = [prod(x.dims[g+1:]) for x in slots]
        # Apply the infinitesimal transformation to each occupied source
        # component, accumulating even at previously unoccupied targets.
        residual = defaultdict(int)
        for leg, (slot, stride) in enumerate(zip(slots,strides)):
            rows = defaultdict(list)
            for a,matrix in enumerate(slot.blocks[g]):
                for (i,j),v in matrix.todok().items():
                    rows[i].append((a,(j-i)*stride,v))
            for idx,c in tensor.items():
                digit = idx[leg]//stride % slot.dims[g]
                for a,step,v in rows[digit]:
                    target = idx[:leg]+(idx[leg]+step,)+idx[leg+1:]
                    residual[a,target] += v*c
        for key,value in residual.items():
            if sp.expand(value):
                raise Mismatch(f'{names}: nonzero gauge variation for {label} {key}: {value}')


def spin(op, slots):
    # Derive C P_L from Pauli matrices, independently of qftgen.spinors.
    from sympy.physics.matrices import msigma
    z, unit = sp.zeros(2), sp.eye(2)
    gamma0 = sp.BlockMatrix([[z,unit],[unit,z]]).as_explicit()
    gamma2 = sp.BlockMatrix([[z,msigma(2)],[-msigma(2),z]]).as_explicit()
    eps = sp.I*msigma(2)
    cp = sp.I*gamma2*gamma0*sp.diag(1,1,0,0)
    pair = op['spin_contraction']
    require(sp.Matrix(pair['two_component_epsilon']) == eps and
            sp.Matrix(pair['four_component_C_PL']) == cp and cp[:2,:2] == eps,
            'spinor matrix mismatch')
    x,y = slots[:2]
    def parent(slot):
        return slot.name.removesuffix('.Rc').removesuffix('.L')
    left = parent(x) + ('' if x.name.endswith('.Rc') or x.source=='majorana' else '^c')
    right = parent(y) + ('^c' if y.name.endswith('.Rc') else '')
    prefix = op['tensor_id']+'['+','.join(f'i{i}' for i in range(len(slots)))+']'
    if len(slots)==3:
        prefix += f' {slots[2].name}(i2)'
    require(op['two_component']==f'{prefix} ({x.name}(i0) {y.name}(i1))' and
            op['four_component']==f'{prefix} bar({left}(i0)) P_L {right}(i1)',
            'fermion label or chirality mismatch')


def audit(model, data, dual, expected):
    blocks = defaultdict(list)
    for op in data['operators']:
        names = tuple(op['slots'])
        key = tuple(sorted(names))
        slots = [model.slots[k] for k in names]
        shape = [x.dimension for x in slots]
        require(op['shape']==shape, f'{names}: shape')
        tensor = {}
        for indices,value in entries(model,data,op):
            idx = tuple(indices)
            require(len(idx)==len(shape) and all(0<=i<n for i,n in zip(idx,shape))
                    and idx not in tensor, f'{names}: bad index {idx}')
            tensor[idx] = scalar(value)
        gauge(model,names,tensor)
        fermions = [x for x in slots if x.spinor]
        if fermions:
            require(fermions==slots[:2] and len(fermions)==2, f'{names}: spinor order')
            spin(op,slots)
        hc = bool(fermions) or tuple(sorted(dual[k] for k in names)) != key
        param = data['parameters'][op['parameter']]
        require(op['add_hc']==hc and param['real']==(not hc), f'{names}: Hermiticity flags')
        dim = len(names)+len(fermions)//2
        kind = (('mass','yukawa')[dim-3] if fermions else
                ('tadpole','mass2','cubic','quartic')[dim-1])
        require(op['kind']==kind and op['dimension']==dim and param['dimension']==4-dim,
                f'{names}: type or dimension')
        divisor = prod(factorial(n) for n in Counter(names).values())
        require(sp.Rational(op['prefactor'])==-sp.Rational(1,divisor), f'{names}: prefactor')
        order = sorted(range(len(names)), key=names.__getitem__)
        def permute(indices, p):
            return tuple(indices[j] for j in p)
        if not hc:
            adj = sorted(range(len(names)),key=lambda i: dual[names[i]])
            for idx,v in tensor.items():
                require(sp.expand(tensor.get(permute(idx,adj),0)-v.conjugate())==0,
                        f'{names}: non-Hermitian tensor')
        for i,j in combinations(range(len(names)),2):
            if names[i]==names[j]:
                swap = list(range(len(names)))
                swap[i],swap[j] = j,i
                for idx,v in tensor.items():
                    require(tensor.get(permute(idx,swap),0)==v, f'{names}: exchange symmetry')
        blocks[key].append({permute(idx,order):v for idx,v in tensor.items()})
    for key in expected.keys() | blocks.keys():
        n = len(blocks.get(key,[]))
        require(n==expected.get(key), f'{key}: expected {expected.get(key)}, emitted {n}')
    return blocks


def rank(rows):
    indices = sorted(set().union(*rows))
    return sp.Matrix([[row.get(i,0) for i in indices] for row in rows]).rank()


def validate(spec):
    weights,dual,expected = reference(spec)
    model = Model(spec)
    require({k:len(v) for k,v in weights.items()}==
            {k:x.dimension for k,x in model.slots.items()}, 'slot dimension mismatch')
    bases = []
    for mode in ('expanded','factorized'):
        data = compile_model(model,tensor_format=mode)
        blocks = audit(model,data,dual,expected)
        for key,rows in blocks.items():
            require(rank(rows)==expected[key], f'{mode} {key}: deficient rank')
        bases.append(blocks)
    a,b = bases
    for key in a:
        require(rank(a[key]+b[key])==expected[key], f'{key}: different spans')
    return dict(candidates=len(expected), forbidden=sum(n==0 for n in expected.values()),
                operators=sum(expected.values()), spinor_operators=sum(
                    n for k,n in expected.items() if any(x not in dual for x in k)))
