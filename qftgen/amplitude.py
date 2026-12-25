"""On-shell scalar trees in the unbroken component basis, with i M conventions."""
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations, permutations
import sympy as sp

from .compiler import compile_model
from .vertices import Rules

S,T,U = sp.symbols('s t u', real=True)
# All momenta incoming. Current contraction (pi-pj).(pk-pl) = sik-sil.
CHANNELS = ((S,(0,1,2,3),T-U), (T,(0,2,1,3),S-U), (U,(0,3,1,2),S-T))


@dataclass(frozen=True)
class Diagram:
    channel: str
    mediator: str | None
    denominator: sp.Expr
    value: sp.Expr


@dataclass(frozen=True)
class Amplitude:
    incoming: tuple
    outgoing: tuple
    masses: tuple
    diagrams: tuple

    @property
    def total(self):
        return sum((d.value for d in self.diagrams),sp.S.Zero)

    @property
    def squared(self):
        return self.total*sp.conjugate(self.total)

    @property
    def symmetry_factor(self):
        return sp.S.Half if self.outgoing[0]==self.outgoing[1] else sp.S.One

    def interference(self):
        """One real cross term per unordered diagram pair. Indices start at 1."""
        for (i,a),(j,b) in combinations(enumerate(self.diagrams,1),2):
            z = a.value*sp.conjugate(b.value)
            yield i,j,z+sp.conjugate(z)


class _Trees:
    """Common component labels and diagonal mass conventions."""
    def __init__(self, model, data=None, *, diagonal=False, limit=100000, fermions=False, vectors=False):
        if data is None:
            data = compile_model(model)
        rules = Rules(model,data,limit,scalar_only=not fermions,cubic_only=fermions and not vectors)
        if rules.zero and not diagonal:
            raise ValueError('Use --diagonal to set these coefficients to zero: '+
                             ', '.join(rules.zero))
        self.zero = rules.zero
        self.defaults = rules.params
        self.names, self.anti, self.mass = {}, {}, {}
        self.external = set()
        for p,info in rules.particles.items():
            if info['spin']==2 and not fermions:
                continue
            key,idx = info['slot'],info['component']
            dimension = (len(rules.vectors[key]) if info['spin']==3
                         else model.slots[key].dimension)
            label = key if dimension==1 else f'{key}:{idx}'
            if key.endswith('.L') and key[:-2] in rules.diracs:
                label = key[:-2] + label[len(key):]
            if p.endswith('~'):
                label += '~'
            self.names[p] = label
            self.anti[p] = rules.anti(p)
            mass = info['mass']
            self.mass[p] = sp.S.Zero if mass=='ZERO' else sp.Symbol(mass,real=True)
            if vectors or info['spin']!=3:
                self.external.add(p)
        self.lookup = {self.names[p]:p for p in self.external}
        self._index(rules)


class ScalarTrees(_Trees):
    """Compile the scalar vertices once. Enumerate only requested tree diagrams."""
    def _index(self,rules):
        self.contact = {}
        self.pairs = defaultdict(dict)
        for legs,terms in rules.records():
            if 'VSS' in terms:
                v,a,b = legs
                c = terms['VSS'][0]
                self.pairs[a,b][v] = (True,c)
                self.pairs[b,a][v] = (True,-c)
            else:
                value = terms['S'*len(legs)][0]
                self.contact[tuple(sorted(legs))] = value
                if len(legs)==3:
                    for a,b,x in set(permutations(legs)):
                        self.pairs[a,b][x] = (False,value)

    def amplitude(self, process):
        """Use field names, e.g. 'H H~ > S S', with :index for multiplets."""
        sides = process.split('>')
        if len(sides)!=2:
            raise ValueError("Expected one '>' in process")
        incoming,outgoing = (tuple(side.replace('*','~').split()) for side in sides)
        if len(incoming) not in (1,2) or len(outgoing)!=2:
            raise ValueError('Only scalar 1->2 and 2->2 processes are supported')
        try:
            legs = tuple(self.lookup[k] for k in incoming)+tuple(
                self.anti[self.lookup[k]] for k in outgoing)
        except KeyError as e:
            raise ValueError(f'Unknown scalar {e.args[0]}. Available: '+', '.join(sorted(self.lookup))) from e
        diagrams = []
        contact = self.contact.get(tuple(sorted(legs)))
        if contact is not None:
            diagrams.append(Diagram('contact',None,sp.S.One,sp.expand(-sp.I*contact)))
        if len(legs)==4:
            for invariant,order,current in CHANNELS:
                a,b,c,d = (legs[i] for i in order)
                right = self.pairs.get((c,d),{})
                for x,(vector,left) in sorted(self.pairs.get((a,b),{}).items()):
                    other = right.get(self.anti[x])
                    if other is None:
                        continue
                    denominator = invariant-self.mass[x]**2
                    numerator = left*other[1]*(-current if vector else 1)
                    diagrams.append(Diagram(str(invariant),self.names[x],denominator,
                                            numerator/denominator))
        return Amplitude(incoming,outgoing,tuple(self.mass[p] for p in legs),tuple(diagrams))

    def processes(self, limit=1000):
        """Find connected 2->2 channels by joining vertices, before kinematic cuts."""
        found = set()

        def add(legs):
            for a,b,c,d in set(permutations(legs)):
                initial = sorted((self.names[a],self.names[b]))
                final = sorted((self.names[self.anti[c]],self.names[self.anti[d]]))
                found.add(' '.join(initial)+' > '+' '.join(final))
                if len(found)>limit:
                    raise ValueError('Too many scalar processes. Increase --max-processes or select one.')

        for legs in self.contact:
            if len(legs)==4:
                add(legs)
        ends = defaultdict(list)
        for (a,b),exchanges in self.pairs.items():
            if a<=b:
                for x in exchanges:
                    ends[x].append((a,b))
        for x,pairs in ends.items():
            if x<=self.anti[x]:
                for left in pairs:
                    for right in ends.get(self.anti[x],()):
                        add(left+right)
        return sorted(found)
