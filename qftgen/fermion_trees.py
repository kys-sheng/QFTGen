"""Oriented tree currents for external fermions and scalars. All k flow in."""
from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property
from itertools import permutations
import sympy as sp

from .amplitude import Amplitude, Diagram, S, T, U, _Trees


def op(name):
    return sp.Symbol(name, commutative=False)


def tex_symbols():
    labels = {'Id4':r'\mathbf{1}_4','C':'C', 'eps':r'\epsilon','PL':'P_L','PR':'P_R'}
    for i in range(1,5):
        for w in 'wxy':
            labels[f'{w}{i}'] = f'{w}_{i}'
            labels[f'{w}{i}T'] = f'{w}_{i}^{{T}}'
    for name,g in [('gamma',r'\gamma'),('sigma',r'\sigma'),('barsigma',r'\bar\sigma')]:
        labels[name+'Up'] = g+r'^{\mu}'
        labels[name+'Down'] = g+r'_{\mu}'
        for i in range(1,5):
            labels[name+str(i)] = g+rf'\!\cdot\! k_{i}'
    return {op(k):v for k,v in labels.items()}


def chain(i,j,blocks,basis):
    """Contract w_i^T C B1 ... Bn w_j, or multiply its Weyl blocks.

    Each block denotes (mass + gamma.dot(momentum)) (L PL + R PR).
    A None momentum denotes just the diagonal mass term.
    """
    i,j = i+1,j+1
    def slash(name,p):
        if isinstance(p,str):
            return op(name+p)
        return sum(c*op(name+str(k+1)) for k,c in p)

    if basis=='four':
        value = op(f'w{i}T')*op('C')
        for m,p,l,r in blocks:
            if p is not None:
                m = m*op('Id4')+slash('gamma',p)
            value *= m*(l if l==r else l*op('PL')+r*op('PR'))
        return value*op(f'w{j}')
    x,y = op(f'x{j}'),op(f'y{j}')
    for m,p,l,r in reversed(blocks):
        x,y = l*x,r*y
        if p is None:
            x,y = m*x,m*y
        else:
            x,y = m*x+slash('sigma',p)*y, m*y+slash('barsigma',p)*x
    return op(f'x{i}T')*op('eps')*x-op(f'y{i}T')*op('eps')*y


@dataclass(frozen=True)
class SpinAmplitude(Amplitude):
    fermion_legs: tuple

    @cached_property
    def contributions(self):
        from .spinsum import spin_sums
        return spin_sums(self)

    @property
    def squared(self):
        return sum((v for _,_,v in self.contributions),sp.S.Zero)

    @property
    def initial_average(self):
        legs = self.fermion_legs+getattr(self,'vector_legs',())
        return sp.S.Half**sum(i<=len(self.incoming) for i in legs)

    @property
    def averaged(self):
        return self.initial_average*self.squared

    def interference(self):
        return ((i,j,v) for i,j,v in self.contributions if i!=j)


class FermionTrees(_Trees):
    def __init__(self,model,data=None,*,diagonal=False,limit=100000):
        super().__init__(model,data,diagonal=diagonal,limit=limit,fermions=True)

    def _index(self,rules):
        self.fermions = {p for p in self.external if rules.particles[p]['spin']==2}
        self.ff = defaultdict(dict)
        self.ss = defaultdict(dict)
        self.fs = defaultdict(dict)
        self.vectors = set()
        for legs,terms in rules.records():
            if len(legs)!=3:
                continue
            def coefficient(key):
                return sp.expand(-sp.I*terms.get(key,(0,))[0])
            if 'SSS' in terms:
                for a,b,h in set(permutations(legs)):
                    self.ss[a,b][h] = coefficient('SSS')
            elif 'VSS' in terms:
                v,a,b = legs
                self.ss[a,b][v] = coefficient('VSS')
                self.ss[b,a][v] = -coefficient('VSS')
            elif 'VVV' not in terms:
                a,b,h = legs
                vector = rules.particles[h]['spin']==3
                if vector:
                    self.vectors.add(h)
                key = 'FFV' if vector else 'FFS'
                l,r = coefficient(key+'L'),coefficient(key+'R')
                # C^{-1} Gamma^T C reverses flow. Do not duplicate equal legs.
                for u,v in dict.fromkeys([(a,b),(b,a)]):
                    left,right = (-r,-l) if vector and u!=a else (l,r)
                    old = self.ff[u,v].get(h,(0,0))
                    self.ff[u,v][h] = left+old[0],right+old[1]
                    self.fs[u,h][v] = self.ff[u,v][h]

    def _parse(self,process,basis):
        if basis not in ('two','four'):
            raise ValueError('Expected two or four')
        sides = process.replace('*','~').split('>')
        if len(sides)!=2:
            raise ValueError("Expected one '>' in process")
        incoming,outgoing = map(lambda x:tuple(x.split()),sides)
        if len(incoming) not in (1,2) or len(outgoing)!=2:
            raise ValueError('Only 1->2 and 2->2 processes are supported')
        try:
            legs = tuple(self.lookup[x] for x in incoming)+tuple(
                self.anti[self.lookup[x]] for x in outgoing)
        except KeyError as exc:
            raise ValueError('Available external states: '+', '.join(sorted(self.lookup))) from exc
        return incoming,outgoing,legs

    def amplitude(self,process,*,basis='four'):
        incoming,outgoing,legs = self._parse(process,basis)
        f = [i for i,x in enumerate(legs) if x in self.fermions]
        scalars = [i for i,x in enumerate(legs) if x not in self.fermions]
        diagrams = []

        def current(i,j,lr,p=None):
            return chain(i,j,[(int(p is None),p,*lr)],basis)

        def exchange(i,j,h,value):
            # For zero-based labels, XOR identifies complementary pairs.
            invariant = (None,S,T,U)[i^j]
            den = invariant-self.mass[h]**2
            if 0 not in (i,j):
                h = self.anti[h]
            if value!=0:
                diagrams.append(Diagram(str(invariant),self.names[h],den,value/den))

        if len(f)==2:
            i,j = f
            pair = self.ff.get((legs[i],legs[j]),{})
            if len(legs)==3:
                lr = pair.get(legs[scalars[0]])
                if lr:
                    diagrams.append(Diagram('contact',None,sp.S.One,current(i,j,lr)))
            else:
                a,b = scalars
                for h,lr in sorted(pair.items()):
                    c = self.ss.get((legs[a],legs[b]),{}).get(self.anti[h])
                    if c is not None:
                        value = (current(i,j,lr,[(a,1),(b,-1)]) if h in self.vectors
                                 else -current(i,j,lr))
                        exchange(i,j,h,c*value)
                for a,b in permutations(scalars):
                    for h,lr in sorted(self.fs.get((legs[i],legs[a]),{}).items()):
                        other = self.ff.get((self.anti[h],legs[j]),{}).get(legs[b])
                        if other:
                            blocks = [(1,None,*lr),(self.mass[h],[(j,1),(b,1)],1,1),
                                      (1,None,*other)]
                            exchange(i,a,h,-chain(i,j,blocks,basis))
        elif len(f)==4:
            for j,a,b,sign in [(1,2,3,1),(2,1,3,-1),(3,1,2,1)]:
                for h,lr in sorted(self.ff.get((legs[0],legs[j]),{}).items()):
                    other = self.ff.get((legs[a],legs[b]),{}).get(self.anti[h])
                    if other:
                        if h in self.vectors:
                            value = current(0,j,lr,'Up')*current(a,b,other,'Down')
                        else:
                            value = -current(0,j,lr)*current(a,b,other)
                        exchange(0,j,h,sign*value)
        else:
            raise ValueError('Expected two or four external fermions')
        return SpinAmplitude(incoming,outgoing,tuple(self.mass[x] for x in legs),tuple(diagrams),tuple(i+1 for i in f))
