"""Renormalizable interactions in a canonical unbroken matter basis."""
from itertools import combinations, combinations_with_replacement as multisets
from math import factorial, prod
from collections import Counter
import sympy as s
from .invariants import solve, describe


def conjugate(model, name):
    if model.slots[name].source != "complex_scalar":
        return name
    return name[:-1] if name.endswith("*") else name+"*"


def hermitian_basis(names, adjoints, basis):
    """Fixed space of the antilinear involution on a self-conjugate multiset."""
    if not basis:
        return []
    if names == adjoints and all(v.is_real for t in basis for v in t.values()):
        return basis
    perm = sorted(range(len(names)), key=adjoints.__getitem__)
    candidates = []
    for t in basis:
        star = {tuple(idx[i] for i in perm):v.conjugate() for idx,v in t.items()}
        for phase in (s.S.One,s.I):
            vec = {}
            for k in sorted(t.keys() | star.keys()):
                x = (phase*t.get(k,0)+phase.conjugate()*star.get(k,0))/2
                if x:
                    vec[k] = x
            if vec:
                candidates.append(vec)
    ids = {k:i for i,k in enumerate(sorted(set().union(*candidates)))}
    columns = {(ids[k],j):x for j,t in enumerate(candidates) for k,x in t.items()}
    pivots = s.SparseMatrix(len(ids),len(candidates),columns).to_DM(extension=True).rref()[1]
    if len(pivots) != len(basis):
        raise ArithmeticError("Hermitian projection rank mismatch")
    return [candidates[j] for j in pivots]


def candidates(model,solver=solve):
    scalars = sorted(k for k,x in model.slots.items() if not x.spinor)
    fermions = sorted(k for k,x in model.slots.items() if x.spinor)
    for degree,kind in enumerate(("tadpole","mass2","cubic","quartic"),1):
        for names in multisets(scalars,degree):
            adjoints = tuple(conjugate(model,n) for n in names)
            partner = tuple(sorted(adjoints))
            if names > partner:
                continue
            tensors = solver(model,names)
            if names == partner:
                tensors = hermitian_basis(names,adjoints,tensors)
            yield kind,degree,names,tensors,names != partner
    for a,b in multisets(fermions,2):
        # Prefer bar(D) P_L D for vectorlike masses and Yukawas.
        pair = (b,a) if b.endswith(".Rc") and not a.endswith(".Rc") else (a,b)
        for h in [None]+scalars:
            names = pair+(h,) if h else pair
            yield ("yukawa" if h else "mass"),(4 if h else 3),names,solver(model,names),True


def compile_model(model,*,tensor_format="auto"):
    """JSON-ready operator basis. All terms have explicit signs and prefactors."""
    from .compact import Solver,choose_format
    engine=Solver(model) if choose_format(model,tensor_format)=='factorized' else None
    parameters,kinetic,operators = {},[],[]
    gauge = model.spec.get("gauge_groups",[])
    for g in gauge:
        key = g["name"]
        parameters["g_"+key] = dict(real=True,dimension=0)
        kinetic.append(dict(kind="gauge",factors=[key],prefactor="-1/4"))
    abelian = [g["name"] for g in gauge if g["group"]=="U1" or
               (g["group"]=="SO" and g["N"]==2)]
    for i,(a,b) in enumerate(combinations(abelian,2),1):
        p = f"mix_{i}"
        parameters[p] = dict(real=True,dimension=0)
        kinetic.append(dict(kind="mixing",factors=[a,b],prefactor="-1/2",parameter=p))
    for k,x in model.slots.items():
        if k.endswith("*"):
            continue
        kinetic.append(dict(kind="weyl" if x.spinor else x.source,slot=k,
                            prefactor="I" if x.spinor else ("1/2" if x.source=="real_scalar" else "1")))
    counts = Counter()
    for kind,dim,names,basis,hc in candidates(model,engine.solve if engine else solve):
        divisor = prod(factorial(n) for n in Counter(names).values())
        for t in basis:
            counts[kind] += 1
            param = f"{kind}_{counts[kind]}"
            parameters[param] = dict(real=not hc,dimension=4-dim)
            term = describe(model,list(names),[t])
            tensor = term.pop("tensors")[0]
            term.pop("count")
            tag = f"C{len(operators)+1}"
            for form in ("two_component","four_component"):
                term[form] = tag+term[form][1:]
            term.update(kind=kind,dimension=dim,parameter=param,add_hc=hc,
                        tensor_id=tag,tensor=tensor,prefactor=str(-s.Rational(1,divisor)))
            operators.append(term)
    data=dict(parameters=parameters,kinetic=kinetic,operators=operators,
                counts=dict(counts),real_parameter_count=sum(1 if p["real"] else 2
                for p in parameters.values()),conventions=dict(
                    D="partial + sum_g g A^a T^a", F="dA + g [A,A] (components mu,nu)",
                    basis="canonical matter kinetic terms, left Weyl slots",
                    interaction="prefactor * parameter * contracted fields; add_hc conjugates entire term"))


    return engine.finish(data) if engine else data


def expand_interactions(model):
    """Expand internal indices. A contracted pair is a symmetric, even atom.

    Return the non-derivative Lagrangian by operator class. No string evaluation
    is used. Conjugate atoms represent the exact dagger of the whole bilinear.
    """
    result = {}
    counts = Counter()
    for kind,dim,names,basis,hc in candidates(model):
        divisor = prod(factorial(n) for n in Counter(names).values())
        for tensor in basis:
            counts[kind] += 1
            param = s.Symbol(f"{kind}_{counts[kind]}",real=True) if not hc else s.Symbol(
                f"{kind}_{counts[kind]}")
            pieces = []
            for indices,value in tensor.items():
                pair = []
                for key,i in zip(names,indices):
                    if model.slots[key].spinor:
                        pair.append(f"{key}[{i}]")
                    else:
                        label = f"{key.rstrip('*')}[{i}]"
                        x = s.Symbol(label,real=True) if model.slots[key].source=="real_scalar" else s.Symbol(label)
                        value *= x.conjugate() if key.endswith("*") else x
                if pair:
                    value *= s.Symbol("B("+",".join(sorted(pair))+")")
                pieces.append(value)
            part = -param*s.Add(*pieces)/divisor
            if hc:
                part += part.conjugate()
            result[kind] = result.get(kind,0)+part
    return {kind:s.expand(expr) for kind,expr in result.items()}
