"""Exact invariant covariant tensors for specified lists of field slots."""
from itertools import product
from math import prod
from collections import defaultdict
import sympy as s
from .spinors import lorentz


def _actions(slots):
    # Sparse columns of the generator in the lexicographic tensor product basis.
    for factor, block in enumerate(slots[0].blocks):
        for a in range(len(block)):
            action = []
            for slot in slots:
                stride = prod(slot.dims[factor+1:])
                matrix = slot.blocks[factor][a]
                cols = defaultdict(list)
                for (i,j), value in matrix.todok().items():
                    cols[j].append(((i-j)*stride, value))
                action.append([cols[(k//stride)%matrix.rows] for k in range(slot.dimension)])
            yield action


def _kernel(rows, n, limit):
    # DomainMatrix handles algebraic entries without floating point rank decisions.
    # Single-entry constraints (in particular Cartan weights) force zeros.
    # Eliminate those columns before constructing a number field.
    zeros=set()
    while rows:
        forced={next(iter(row)) for row in rows if len(row)==1}-zeros
        if not forced:
            break
        zeros.update(forced)
        rows=[{j:x for j,x in row.items() if j not in forced} for row in rows if len(row)>1]
        rows=[row for row in rows if row]
    if rows:
        matrix = s.MutableSparseMatrix(len(rows), n, {(i,j):v for i,row in enumerate(rows) for j,v in row.items()})
        reduced, pivots = matrix.to_DM(extension=True).rref()
        values = reduced.to_Matrix().todok()
    else:
        pivots, values = (), {}
    if n-len(pivots)-len(zeros) > limit:
        raise ValueError("Increase limits.solutions for this tensor space")
    free = sorted(set(range(n))-set(pivots)-zeros)
    basis = {j:{j:s.S.One} for j in free}
    for (i,j),x in values.items():
        if j in basis:
            basis[j][pivots[i]] = -x
    return list(basis.values())


def solve(model, names, *, ordered=False):
    """Return sparse tensors with zero-based component tuples as keys.

    ordered=True returns internal singlets before identical-field projection.
    In physical mode the two-fermion Lorentz singlet is exchange symmetric.
    """
    if not isinstance(names,(list,tuple)) or not names:
        raise ValueError("Provide a nonempty list of slots")
    slots = [model.slots[k] for k in names]
    if not ordered and sum(x.spinor is not None for x in slots) not in (0,2):
        raise ValueError("Physical mode accepts zero or two left Weyl slots")
    for j,m in enumerate(model.moduli.values()):
        if sum(x.discrete[j] for x in slots)%m:
            return []
    # Eliminate non-neutral products before allocating their tensor space.
    for i, group in enumerate(model.groups.values()):
        if group["group"] == "U1" and all(x.dims[i]==1 for x in slots):
            if sum(x.blocks[i][0][0,0] for x in slots) != 0:
                return []
    shape = [x.dimension for x in slots]
    if prod(shape) > model.limits["components"]:
        raise ValueError(f"{shape} exceeds limits.components")
    from . import cache
    if cache.root is not None:
        # Abelian scalar charges have already passed neutrality. Drop their
        # generators from the cache identity when all corresponding dims are 1.
        active=[i for i,g in enumerate(model.groups.values()) if
                g['group']!='U1' or any(x.dims[i]!=1 for x in slots)]
        pattern=[names.index(k) for k in names] if not ordered else None
        key=[[[cache.block_id(x.blocks[i]) for i in active] for x in slots],
             pattern,model.limits["solutions"]]
        return cache.lookup('tensor',key,lambda:_dispatch(model,names,slots,ordered),
                            cache.pack_tensors,cache.read_tensors)
    return _dispatch(model,names,slots,ordered)


def _dispatch(model,names,slots,ordered):
    if prod(x.dimension for x in slots)>1000 and sum(any(x.dims[i]>1 for x in slots) for i in range(len(model.groups)))>1:
        from .factors import factorized
        return factorized(slots,names,ordered,model.limits["solutions"])
    return _solve(slots,names,ordered,model.limits["solutions"])


def _solve(slots,names,ordered,limit):
    shape=[x.dimension for x in slots]
    repeated = [] if ordered else [
        [j for j,y in enumerate(names) if y==x]
        for x in dict.fromkeys(names) if names.count(x)>1]
    # One variable per orbit of identical fields. Permute the full product
    # index, never individual gauge factors independently.
    orbits = defaultdict(list)
    for idx in product(*(range(d) for d in shape)):
        key = list(idx)
        for positions in repeated:
            for j,value in zip(positions,sorted(idx[k] for k in positions)):
                key[j] = value
        orbits[tuple(key)].append(idx)
    members = list(orbits.values())
    number = {idx:j for j,group in enumerate(members) for idx in group}
    rows = []
    # Invariance is sum_r C_{...i...} T^(r)_{i j} = 0 for each target ...j...
    for action in _actions(slots):
        for idx in orbits:
            row = defaultdict(int)
            for k,component in enumerate(idx):
                for delta,value in action[k][component]:
                    source = idx[:k]+(component+delta,)+idx[k+1:]
                    row[number[source]] += value
            row = {k:v for k,v in row.items() if v}
            if row:
                rows.append(row)
    return [{idx:v for j,v in vector.items() for idx in members[j]}
            for vector in _kernel(rows,len(members),limit)]


def report(model, names, ordered=False):
    return describe(model, names, solve(model, names, ordered=ordered), ordered)

def describe(model, names, tensors, ordered=False):
    slots = [model.slots[k] for k in names]
    result = dict(slots=names, shape=[x.dimension for x in slots],
                  ordered=ordered, count=len(tensors),
                  tensors=[[[list(i),str(v)] for i,v in sorted(t.items())] for t in tensors])
    if not ordered and tensors:
        scalars = [f"{x.name}(i{j})" for j,x in enumerate(slots) if not x.spinor]
        fermions = [(j,x) for j,x in enumerate(slots) if x.spinor]
        prefix = "C["+",".join(f"i{j}" for j in range(len(slots)))+"]"
        common = " ".join([prefix]+scalars)
        two = four = common
        if fermions:
            result["spin_contraction"] = lorentz()
            (j,x),(k,y) = fermions
            two += f" ({x.name}(i{j}) {y.name}(i{k}))"
            # bar(X^c) P_L Y, where X,Y have the selected left components.
            bar = x.spinor.removesuffix("^c") if x.spinor.endswith("^c") else x.spinor+"^c"
            if x.source == "majorana":
                bar = x.spinor
            four += f" bar({bar}(i{j})) P_L {y.spinor}(i{k})"
        result.update(two_component=two,four_component=four)
    return result
