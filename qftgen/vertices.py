"""Tree vertices in the unbroken component basis, momenta incoming."""
from .compact import entries
from .cache import scalar
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import factorial, prod
import sympy as s
from .groups import algebra

I = s.I


class Rules:
    def __init__(self, model, data, limit=100000, *, scalar_only=False, cubic_only=False):
        self.scalar_only = scalar_only
        self.cubic_only = cubic_only
        self.model, self.data, self.limit = model, data, limit
        self.particles = {}
        self.names = {}
        self.vectors = {}
        self.params = {}
        self.mapping = {}
        self.zero = {}
        self.vertices = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
        self.diracs = set()
        self.gauge = model.spec.get("gauge_groups",[])
        self._states()
        self._parameters()
        if 'library' in data and len(data['operators'])>50:
            self._check_scalar_limit()
        self._potential()
        self._matter()
        if not (scalar_only or cubic_only):
            self._yang_mills()

    def external(self,name,default):
        self.params[name] = float(default)
        return s.Symbol(name,real=True)

    def state(self,key,index,spin,paired=False):
        code = 9900001+len(self.particles)
        p = {1:'s',2:'f',3:'v'}[spin]+str(code-9900000)
        anti = p+'~' if paired else p
        for sign,n,a in [(1,p,anti),(-1,anti,p)][:1+int(paired)]:
            self.particles[n] = dict(pdg_code=sign*code, name=n, antiname=a,
                    spin=spin, mass='ZERO', slot=key, component=index)
        return p,anti

    def _states(self):
        for g in self.gauge:
            key = g["name"]
            adj = algebra(g["group"],g.get("N",0))[1]
            self.vectors[key] = [self.state(key,i,3)[0] for i in range(len(adj))]
        # Retain true Dirac flow when all connected interactions conserve it.
        for k,x in self.model.slots.items():
            if x.source=='dirac' and k.endswith('.L'):
                r = self.model.slots[k[:-2]+'.Rc']
                if x.dimension==r.dimension:
                    self.diracs.add(k[:-2])
        changed = True
        while changed:
            changed = False
            for t in self.data["operators"]:
                if t['kind'] not in ('mass','yukawa'):
                    continue
                a,b = t['slots'][:2]
                if a.endswith('.Rc') and b.endswith('.L') and a[:-3] in self.diracs and b[:-2] in self.diracs:
                    continue
                for k in (a,b):
                    if k.rsplit('.',1)[0] in self.diracs:
                        self.diracs.remove(k.rsplit('.',1)[0])
                        changed = True
        for k,x in self.model.slots.items():
            if k.endswith('*'):
                continue
            d = x.source=='dirac' and k.rsplit('.',1)[0] in self.diracs
            if d and k.endswith('.Rc'):
                continue
            for j in range(x.dimension):
                p,a = self.state(k,j,2 if x.spinor else 1,d or x.source=='complex_scalar')
                self.names[k,j] = p
                if d:
                    self.names[k[:-2]+'.Rc',j] = a
                if x.source=='complex_scalar':
                    self.names[k+'*',j] = a

    def anti(self,p):
        return self.particles[p]['antiname']

    def _parameters(self):
        self.symbols = {}
        by_param = {t['parameter']:t for t in self.data['operators']}
        for key,p in self.data['parameters'].items():
            if key.startswith('mix_') or key.startswith('tadpole_'):
                self.zero[key] = 'canonical gauge propagators or zero tadpole'
            elif key in by_param and by_param[key]['kind'] in ('mass','mass2'):
                self._mass(key,by_param[key])
            else:
                z = self.external(key,0.5 if key.startswith('g_') else 0.1)
                if not p['real']:
                    z += I*self.external('im_'+key,0)
                self.symbols[key] = z
                self.mapping[key] = str(z)

    def _mass(self,key,t):
        # Only a unit diagonal invariant is interpreted as a free particle mass.
        a,b = t['slots']
        n,m = t['shape']
        tensor=entries(self.model,self.data,t)
        ok = (n==m and len(tensor)==n and
              all(i==j and v=='1' and self.anti(self.names[a,i])==self.names[b,j]
                  for (i,j),v in tensor))
        if not ok:
            self.zero[key] = 'off-diagonal or noncanonical quadratic tensor'
            return
        param = 'M'+key
        self.external(param,100)
        self.mapping[key] = param+('**2' if t['kind']=='mass2' else '')
        for k in (a,b):
            for i in range(n):
                p = self.names[k,i]
                if self.particles[p]['mass'] not in ('ZERO',param):
                    raise ValueError('Overlapping mass projectors')
                self.particles[p]['mass'] = param

    def add(self,legs,lor,value,source):
        if value:
            self.vertices[tuple(legs)][lor][source] += value
            if len(self.vertices)>self.limit:
                raise ValueError(f'Vertex limit {self.limit} exceeded')

    def _check_scalar_limit(self):
        """Count a lower bound before allocating a large symbolic vertex table."""
        seen=set()
        for t in self.data['operators']:
            if t['kind'] not in ('cubic','quartic'): continue
            if self.cubic_only and t["kind"]=="quartic": continue
            for idx,_ in entries(self.model,self.data,t):
                legs=tuple(sorted(self.names[k,i] for k,i in zip(t['slots'],idx)))
                seen.add(legs)
                if t['add_hc']: seen.add(tuple(sorted(map(self.anti,legs))))
                if len(seen)>self.limit:
                    raise ValueError(f'Vertex limit {self.limit} exceeded by scalar interactions alone')

    def _potential(self):
        for t in self.data['operators']:
            if t['kind'] not in ('cubic','quartic','yukawa'):
                continue
            if self.cubic_only and t["kind"]=="quartic":
                continue
            if self.scalar_only and t['kind']=='yukawa':
                continue
            src = t['parameter']
            c = self.symbols[src]*s.Rational(t['prefactor'])
            for idx,val in entries(self.model,self.data,t):
                legs = [self.names[k,i] for k,i in zip(t['slots'],idx)]
                if t['kind']=='yukawa':
                    a,b,h = legs
                    if a==self.anti(a) and b==self.anti(b):
                        a,b = sorted((a,b))
                    z = c*scalar(val)*(2 if a==b else 1)
                    self.add((a,b,h),'FFSL',I*z,src)
                    u,v = self.anti(b),self.anti(a)
                    if u==b and v==a:
                        u,v = a,b
                    self.add((u,v,self.anti(h)),'FFSR',I*z.conjugate(),src)
                else:
                    z = c*scalar(val)*prod(factorial(n) for n in Counter(legs).values())
                    lor = 'S'*len(legs)
                    self.add(sorted(legs),lor,I*z,src)
                    if t['add_hc']:
                        self.add(sorted(map(self.anti,legs)),lor,I*z.conjugate(),src)

    def _matter(self):
        for k,x in self.model.slots.items():
            if k.endswith('*') or (self.scalar_only and x.spinor):
                continue
            states = [self.names[k,j] for j in range(x.dimension)]
            real = x.source=='real_scalar'
            mats = []
            for f,g in enumerate(self.gauge):
                key = g['name']
                for v,a in zip(self.vectors[key],x.blocks[f]):
                    if a.is_zero_matrix:
                        continue
                    size = prod(x.dims[f+1:])
                    mat = s.kronecker_product(s.eye(prod(x.dims[:f])),a,s.eye(size))
                    gsym = self.symbols['g_'+key]
                    mats.append((v,gsym,mat))
                    for (i,j),value in mat.todok().items():
                        p,q = states[i],states[j]
                        if x.spinor:
                            # Reversing charge-conjugate flow exchanges L,R with minus.
                            if p==self.anti(p):
                                if i<=j:
                                    self.add((p,q,v),'FFVL',-gsym*value,k)
                                if j<=i:
                                    self.add((q,p,v),'FFVR',gsym*value,k)
                            elif k.endswith('.Rc'):
                                self.add((q,self.anti(p),v),'FFVR',gsym*value,k)
                            else:
                                self.add((self.anti(p),q,v),'FFVL',-gsym*value,k)
                        elif not real or i<j:
                            self.add((v,self.anti(p),q),'VSS',gsym*value,k)
            if x.spinor or self.scalar_only or self.cubic_only:
                continue
            for (v,g,a),(w,h,b) in combinations_with_replacement(mats,2):
                for (i,j),z in (a*b+b*a).todok().items():
                    if not real or i<=j:
                        self.add((v,w,self.anti(states[i]),states[j]),'VVSS',-I*g*h*z,k)

    def _yang_mills(self):
        for group in self.gauge:
            key = group['name']
            g = self.symbols['g_'+key]
            vs = self.vectors[key]
            adj = algebra(group['group'],group.get('N',0))[1]
            pairs = defaultdict(list)
            for i,a in enumerate(adj):
                for (k,j),val in a.todok().items():
                    if i<j:
                        pairs[k].append((i,j))
                        if j<k:
                            self.add((vs[i],vs[j],vs[k]),'VVV',g*val,key)
            # Build the possible quartets from nonzero structure constants.
            quartets = {tuple(sorted(a+b)) for block in pairs.values()
                        for a,b in combinations_with_replacement(block,2)}
            for i,j,k,l in sorted(quartets):
                def dot(a,b,c,d):
                    return adj[a][:,b].dot(adj[c][:,d])
                x,y,z = dot(i,j,k,l),dot(i,k,j,l),dot(i,l,j,k)
                legs = [vs[u] for u in (i,j,k,l)]
                for n,w in enumerate((y+z,x-z,-x-y),1):
                    self.add(legs,'VVVV'+str(n),-I*g*g*w,key)

    def records(self):
        for legs,terms in self.vertices.items():
            out = {}
            for lor,parts in terms.items():
                total = s.expand(sum(parts.values()))
                if total:
                    out[lor] = (total,{k:str(v) for k,v in parts.items() if v})
            if out:
                yield legs,out
