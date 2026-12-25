"""Massless external gauge bosons in a fixed component basis."""
from collections import defaultdict
from dataclasses import dataclass
from itertools import permutations
import sympy as sp

from .amplitude import _Trees, Diagram, CHANNELS, S,T,U
from .fermion_trees import FermionTrees, SpinAmplitude, chain, op


def dot(x,y):
    a,b = sorted((x,y))
    return sp.Symbol(('k'+a if a.isdigit() else a)+'dot'+('k'+b if b.isdigit() else b))


def vector_tex():
    names = {}
    for i in range(1,5):
        names[str(i)] = f'k_{i}'
        names[f'E{i}'] = rf'\varepsilon_{i}'
    result = {dot(a,b):rf'({x}\cdot {y})' for a,x in names.items()
              for b,y in names.items() if a<=b}
    for key,g in [('gamma',r'\gamma'),('sigma',r'\sigma'),('barsigma',r'\bar\sigma')]:
        for i in range(1,5):
            result[op(key+f'E{i}')] = g+rf'\!\cdot\!\varepsilon_{i}'
    return result


@dataclass(frozen=True)
class VectorAmplitude(SpinAmplitude):
    vector_legs: tuple

    @property
    def squared(self):
        raise ValueError('Polarization sums require explicit external states')

    def interference(self):
        raise ValueError('Polarization sums require explicit external states')

    def ward(self,leg):
        """Replace one polarization by its signed momentum, before on-shell reduction."""
        if leg not in self.vector_legs:
            raise ValueError('Expected a one-based gauge leg')
        e = f'E{leg}'
        mapping = {}
        for x in self.total.free_symbols:
            if x.name in ('gamma'+e,'sigma'+e,'barsigma'+e):
                mapping[x] = op(x.name[:-2]+str(leg))
            elif 'dot' in x.name:
                a,b = x.name.split('dot')
                mapping[x] = dot(a.replace(e,'k'+str(leg)).removeprefix('k'),b.replace(e,'k'+str(leg)).removeprefix('k'))
        return self.total.xreplace(mapping)


class VectorTrees(FermionTrees):
    def __init__(self,model,data=None,*,diagonal=False,limit=100000):
        _Trees.__init__(self,model,data,diagonal=diagonal,limit=limit,fermions=True,vectors=True)

    def _index(self,rules):
        super()._index(rules)
        self.vectors = {v for vs in rules.vectors.values() for v in vs}
        self.vs = defaultdict(dict)
        self.vv = defaultdict(dict)
        self.four = {}
        for (a,b),entries in self.ss.items():
            for v,c in entries.items():
                if v in self.vectors:
                    self.vs[v,a][b] = c
        for legs,terms in rules.records():
            if 'VVV' in terms:
                for i,j,k in permutations(range(3)):
                    sign = 1 if (j-i)%3==1 else -1
                    self.vv[legs[i],legs[j]][legs[k]] = -sp.I*sign*terms['VVV'][0]
            elif 'VVSS' in terms or 'VVVV1' in terms or 'VVVV2' in terms or 'VVVV3' in terms:
                self.four[tuple(sorted(legs))] = legs,{k:-sp.I*v[0] for k,v in terms.items()}

    def amplitude(self,process,*,basis='four'):
        incoming,outgoing,legs = self._parse(process,basis)
        f = [i for i,x in enumerate(legs) if x in self.fermions]
        v = [i for i,x in enumerate(legs) if x in self.vectors]
        if not v or len(f) not in (0,2):
            raise ValueError('Expected external gauge bosons and zero or two fermions')
        diagrams = []
        k = [str(i+1) for i in range(len(legs))]
        e = ['E'+x for x in k]

        def block(i,lr):
            return (0,e[i],*lr) if i in v else (1,None,*lr)

        def currents(i,j):
            # Scalar coefficients or Lorentz vectors in the external k,epsilon basis.
            if i not in v and j in v:
                i,j = j,i
            a,b = legs[i],legs[j]
            if j in v:
                for h,c in self.vv.get((a,b),{}).items():
                    d = c*dot(e[i],e[j])
                    yield h,{k[i]:d,k[j]:-d,e[j]:2*c*dot(e[i],k[j]),
                             e[i]:-2*c*dot(e[j],k[i])}
            elif i in v:
                for h,c in self.vs.get((a,b),{}).items():
                    yield h,2*c*dot(e[i],k[j])
            else:
                for h,c in self.ss.get((a,b),{}).items():
                    yield h,({k[i]:c,k[j]:-c} if h in self.vectors else c)

        def add(value,h=None,i=0,j=1):
            if value==0:
                return
            if h is None:
                diagrams.append(Diagram('contact',None,sp.S.One,value))
                return
            inv = (None,S,T,U)[i^j]
            den = inv-self.mass[h]**2
            label = self.names[h if 0 in (i,j) else self.anti[h]]
            diagrams.append(Diagram(str(inv),label,den,value/den))

        if f:
            i,j = f
            rest = [a for a in range(len(legs)) if a not in f]
            pair = self.ff.get((legs[i],legs[j]),{})
            if len(rest)==1:
                a, = rest
                if legs[a] in pair:
                    add(chain(i,j,[block(a,pair[legs[a]])],basis))
            else:
                for h,c in currents(*rest):
                    lr = pair.get(self.anti[h])
                    if lr:
                        if h in self.vectors:
                            add(sum(z*chain(i,j,[(0,x,*lr)],basis) for x,z in c.items()),h,i,j)
                        else:
                            add(-c*chain(i,j,[(1,None,*lr)],basis),self.anti[h],i,j)
                for a,b in permutations(rest):
                    for h,lr in self.fs.get((legs[i],legs[a]),{}).items():
                        other = self.ff.get((self.anti[h],legs[j]),{}).get(legs[b])
                        if other:
                            prop = (self.mass[h],[(j,1),(b,1)],1,1)
                            add(-chain(i,j,[block(a,lr),prop,block(b,other)],basis),h,i,a)
        elif len(legs)==3:
            for h,c in currents(0,1):
                if h==legs[2]:
                    add(sum(z*dot(x,e[2]) for x,z in c.items()) if 2 in v else c)
        else:
            contact = self.four.get(tuple(sorted(legs)))
            if contact:
                order,terms = contact
                indices = list(range(4))
                a,b,c,d = [indices.pop(next(n for n,i in enumerate(indices) if legs[i]==p))
                           for p in order]
                add(dot(e[a],e[b])*terms.get('VVSS',0)+sum(
                    terms.get('VVVV'+str(n),0)*dot(e[a],e[x])*dot(e[y],e[z])
                    for n,(x,y,z) in enumerate([(b,c,d),(c,b,d),(d,b,c)],1)))
            for _,(i,j,a,b),_ in CHANNELS:
                right = dict(currents(a,b))
                for h,x in currents(i,j):
                    y = right.get(self.anti[h])
                    if y is not None:
                        if h in self.vectors:
                            add(sum(z*w*dot(r,s) for r,z in x.items() for s,w in y.items()),h,i,j)
                        else:
                            add(-x*y,h,i,j)
        return VectorAmplitude(incoming,outgoing,tuple(self.mass[x] for x in legs),
                               tuple(diagrams),tuple(i+1 for i in v))
