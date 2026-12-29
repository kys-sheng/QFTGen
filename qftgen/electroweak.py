"""Exact weak-weight projections for the fixed SM collider catalogue."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod
import sympy as sp

from .cache import scalar
from .compact import entries


def weights(slot,index):
    # Anti-Hermitian generators have trace normalization one. On a
    # fundamental doublet the last generator is i diag(1,-1)/sqrt(2).
    t3=-sp.I*slot.blocks[index][-1]/sp.sqrt(2)
    states={}
    for value,multiplicity,basis in t3.eigenvects():
        if multiplicity!=1 or not value.is_Rational:
            raise ValueError('Require an irreducible weak multiplet')
        vector=basis[0].normalized()
        states[Fraction(value)]=vector
    j=Fraction(t3.rows-1,2)
    if set(states)!={j-i for i in range(t3.rows)}:
        raise ValueError('Invalid weak weights')
    return states


def label(x,q):
    return x+':'+('+' if q>0 else '')+str(q)


def gauge_vertices(t,states,y,colored,boson):
    # Weak ladder matrix elements within an irrep never vanish between
    # adjacent weights. Include anticommutators for scalar seagulls.
    charges={'W+':'g_2','W-':'g_2','a':'e','g':'g_s','Z':'g_Z'}

    def add(*legs):
        t.add(*legs,factors=tuple(charges[x] for x in legs[:-2]))

    for q,p in states.items():
        a=t.anti[p]
        gauge=(['g'] if colored else [])+(['a'] if q else [])+(['Z'] if q or y else [])
        for i,v in enumerate(gauge):
            add(v,p,a)
            if boson:
                for w in gauge[i:]:
                    add(v,w,p,a)
        if boson and len(states)>1:
            add('W+','W-',p,a)
        if q+1 in states:
            b=t.anti[states[q+1]]
            add('W+',p,b)
            if boson:
                if colored:
                    add('W+','g',p,b)
                if 2*q+1:
                    add('W+','a',p,b)
                if 2*q+1 or y:
                    add('W+','Z',p,b)
        if boson and q+2 in states:
            add('W+','W+',p,t.anti[states[q+2]])


def register(t,m,x,info,index):
    color,y,kind=info
    slot=x+'.L' if kind=='dirac' else x
    basis=weights(m.slots[slot],index)
    real=kind in ('real_scalar','majorana')
    if real and y:
        raise ValueError('Self-conjugate multiplets require zero hypercharge')
    states={}
    for z in sorted(basis,reverse=True):
        q=z+y
        p=x if len(basis)==1 else label(x,q)
        states[q]=p
        if real and q<0:
            basis[z]=basis[-z].conjugate()
            continue
        anti=(p if not q else label(x,-q)) if real else p+'~'
        t.particle(p,anti,q)
        for name in (p,anti):
            if real or kind=='dirac':
                t.mass_key[name]=x
            dual={'fundamental':'anti','anti':'fundamental'}.get(color,color)
            t.components[name]=dict(field=x,type=kind,charge=str(t.charge[name]),
                                    conjugate=t.anti[name],color=color if name==p else dual,
                                    mass_label=t.mass_key[name])
    gauge_vertices(t,states,y,color!='singlet',kind.endswith('scalar'))
    rows=defaultdict(list)
    for z,vec in basis.items():
        for i,coeff in enumerate(vec):
            if coeff:
                rows[i].append((states[z+y],coeff))
    result={slot:rows}
    if not real:
        other=x+'.Rc' if kind=='dirac' else x+'*'
        result[other]={i:[(t.anti[p],v.conjugate()) for p,v in row] for i,row in rows.items()}
    return result


def rotated(m,data,term,index,components,h):
    """Combine tensor coefficients in the charge basis before dropping colour indices."""
    slots=term['slots']
    strides=[prod(m.slots[k].dims[index+1:]) for k in slots]
    totals=defaultdict(int)
    for indices,val in entries(m,data,term):
        choices=[]
        for k,i,stride in zip(slots,indices,strides):
            width=m.slots[k].dims[index]
            j=(i//stride)%width
            if k in (h,h+'*'):
                if j!=1:
                    break
                row=[('h',sp.S.One)]
            else:
                row=components[k][j]
            choices.append([(p,i-j*stride,c) for p,c in row])
        else:
            for assignment in product(*choices):
                key=tuple(sorted((p,i) for p,i,_ in assignment))
                totals[key]+=scalar(val)*prod(c for _,_,c in assignment)
    return {tuple(p for p,_ in key) for key,value in totals.items() if sp.simplify(value)!=0}
