"""Factorized singlet interpolation for renormalizable operator generation."""
from itertools import product, permutations
from math import prod
from collections import defaultdict
import sympy as s
from . import cache
from .factors import _single


def choose_format(model,mode):
    if mode not in ('expanded','factorized','auto'):
        raise ValueError('tensor_format must be auto, expanded or factorized')
    if mode!='auto': return mode
    # A model uses one basis format throughout. Estimate the largest candidate.
    scalar=max((x.dimension for x in model.slots.values() if not x.spinor),default=1)
    fermion=max((x.dimension for x in model.slots.values() if x.spinor),default=1)
    large=max(scalar**4,fermion**2*scalar)>min(10000,model.limits['components'])
    active=sum(any(x.dims[j]>1 for x in model.slots.values()) for j in range(len(model.groups)))
    return 'factorized' if large and active>1 else 'expanded'


class Solver:
    def __init__(self,model):
        self.model=model
        self.library={}
        self.recipes={}
        self.ordered={}
        self.bases={}
        self.projections={}

    def basis(self,group,blocks):
        key=group,blocks
        if key not in self.bases:
            limit=self.model.limits['solutions']
            make=lambda:_single(blocks,limit)
            raw=make() if cache.root is None else cache.lookup(
                'ordered-factor',[[cache.block_id(b) for b in blocks],limit],
                make,cache.pack_tensors,cache.read_tensors)
            self.bases[key]=self.interpolate(group,blocks,raw)
        return self.bases[key]

    def interpolate(self,group,blocks,raw):
        if not raw: return None
        # Change to an interpolation basis with a unit matrix at the chosen points.
        rows=[]
        pts=[]
        for idx in sorted(set().union(*raw)):
            row=[t.get(idx,0) for t in raw]
            if s.Matrix(rows+[row]).rank()>len(rows):
                rows.append(row)
                pts.append(idx)
            if len(pts)==len(raw): break
        inv=s.Matrix(rows).inv()
        data=[]
        for j in range(len(raw)):
            out={}
            for i,t in enumerate(raw):
                if inv[i,j]:
                    for k,v in t.items(): out[k]=out.get(k,0)+v*inv[i,j]
            out={k:s.expand(v) for k,v in out.items() if s.expand(v)!=0}
            if [out.get(p,0) for p in pts]!=[int(i==j) for i in range(len(raw))]:
                raise ArithmeticError('Single-factor interpolation failed')
            name='B'+str(len(self.library)+1)
            self.library[name]=dict(group=group,shape=[b[0].rows for b in blocks],
                               entries=[[list(k),str(v)] for k,v in sorted(out.items())])
            data.append((name,out,pts[j]))
        return data

    def report(self,names,ordered):
        from .invariants import describe
        m=self.model
        if not isinstance(names,(list,tuple)) or not names:
            raise ValueError('Provide a nonempty list of slots')
        if not ordered and sum(m.slots[k].spinor is not None for k in names) not in (0,2):
            raise ValueError('Physical mode accepts zero or two left Weyl slots')
        vectors=self.solve(m,names,ordered=ordered,explicit=True)
        result=describe(m,names,vectors,ordered)
        recipe=self.recipes.get(tuple(names),{})
        result['products']=[[[v,recipe[tuple(k)]] for k,v in t] for t in result.pop('tensors')]
        return result

    def solve(self,m,names,*,ordered=False,explicit=False):
        from .compiler import conjugate
        slots=[m.slots[k] for k in names]
        for j,mod in enumerate(m.moduli.values()):
            if sum(x.discrete[j] for x in slots)%mod: return []
        for j,g in enumerate(m.groups.values()):
            if g['group']=='U1' and sum(x.blocks[j][0][0,0] for x in slots): return []
        adj=[conjugate(m,k) for k in names]
        hc=tuple(sorted(range(len(names)),key=adj.__getitem__)) if not explicit and sorted(adj)==list(names) else ()
        pattern=tuple(range(len(names))) if ordered else tuple(names.index(k) for k in names)
        key=(tuple(x.blocks for x in slots),pattern,hc)
        if key not in self.projections:
            self.projections[key]=self.projected(*key)
        vectors,recipe,raw=self.projections[key]
        self.ordered[tuple(names)]=raw
        self.recipes[tuple(names)]=recipe
        return vectors

    def finish(self,data):
        used=set()
        for t in data['operators']:
            recipe=self.recipes[tuple(t['slots'])]
            t['products']=[[v,recipe[tuple(k)]] for k,v in t.pop('tensor') if tuple(k) in recipe]
            if not t['products']: raise ArithmeticError('Empty interpolated invariant')
            for _,ids in t['products']: used.update(ids)
        data['library']={k:v for k,v in self.library.items() if k in used}
        data['tensor_format']='factorized'
        return data

    def projected(self,blocks,pattern,hc):
        dims=[tuple(b[0].rows for b in slot) for slot in blocks]
        factors=list(zip(*blocks))
        active={}
        for j in sorted(range(len(factors)),key=lambda j:s.prod(b[0].rows for b in factors[j])):
            size=prod(b[0].rows for b in factors[j])
            if size>self.model.limits['components']:
                raise ValueError(f'Factor of size {size} exceeds limits.components')
            bs=self.basis(list(self.model.groups)[j],factors[j])
            if not bs: return [],{},[]
            if any(b[0].rows>1 for b in factors[j]): active[j]=bs
        # Trivial factors, including neutral U(1) products, have coefficient one.
        ids=sorted(active)
        reduced=[tuple(ds[j] for j in ids) for ds in dims]
        if prod(map(len,active.values()))>self.model.limits['solutions']:
            raise ValueError('Ordered product exceeds limits.solutions')
        combos=list(product(*(active[j] for j in ids)))
        pts={}
        recipe={}
        for combo in combos:
            p=tuple(b[2] for b in combo)
            idx=flatten(p,reduced)
            pts[idx]=p
            recipe[idx]=[b[0] for b in combo]
            if hc:
                pts[tuple(idx[i] for i in hc)]=tuple(tuple(x[i] for i in hc) for x in p)
        # Only permute repeated legs. Cache inverse images of their pivot points.
        groups=[[i for i,k in enumerate(pattern) if k==v] for v in dict.fromkeys(pattern)]
        actions=[]
        for images in product(*(permutations(g) for g in groups)):
            perm=list(range(len(pattern)))
            for group,image in zip(groups,images):
                for i,j in zip(group,image): perm[i]=j
            actions.append(perm)
        pivots={}
        raw=[]
        for combo in combos:
            vec={}
            for idx,p in pts.items():
                value=0
                for perm in actions:
                    term=s.S.One
                    for b,x in zip(combo,p):
                        term*=b[1].get(tuple(x[i] for i in perm),0)
                        if not term: break
                    value+=term
                if value: vec[idx]=s.expand(value)
            raw.append({k:v/len(actions) for k,v in vec.items()})
            for k,row in pivots.items():
                val=vec.get(k,0)
                if val:
                    for i,v in row.items(): vec[i]=s.expand(vec.get(i,0)-val*v)
            vec={k:v for k,v in vec.items() if v}
            if vec:
                pivot=min(vec)
                pivots[pivot]={k:s.expand(v/vec[pivot]) for k,v in vec.items()}
        return list(pivots.values()),recipe,raw

def flatten(point,dims):
    return tuple(sum(x[k]*prod(ds[j+1:]) for j,x in enumerate(point))
                 for k,ds in enumerate(dims))


def entries(model,data,term):
    """Expand one operator at a time, combining cancellations before export."""
    if 'tensor' in term: return term['tensor']
    dims=[model.slots[k].dims for k in term['slots']]
    groups=list(model.groups)
    strides=[tuple(prod(ds[j+1:]) for ds in dims) for j in range(len(groups))]
    acc=defaultdict(int)
    for coefficient,ids in term['products']:
        parts=[]
        for key in ids:
            b=data['library'][key]
            stride=strides[groups.index(b['group'])]
            parts.append([(tuple(i*j for i,j in zip(idx,stride)),cache.scalar(v))
                          for idx,v in b['entries']])
        c=cache.scalar(coefficient)
        for combo in product(*parts):
            idx=tuple(map(sum,zip(*(x for x,v in combo)))) if combo else (0,)*len(dims)
            acc[idx]+=c*prod(v for x,v in combo)
    return [[list(k),str(v)] for k in sorted(acc) if (v:=s.expand(acc[k]))!=0]


def expanded(model,data):
    if 'library' not in data: return data
    out={k:v for k,v in data.items() if k not in ('library','tensor_format','operators')}
    out['operators']=[]
    for term in data['operators']:
        item=dict(term,tensor=entries(model,data,term))
        item.pop('products')
        out['operators'].append(item)
    return out
