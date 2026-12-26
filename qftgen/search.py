"""Finite spaces of gauge theories. Indexing uses no materialized search grid."""
from itertools import product, groupby
from math import comb, gcd, prod, lcm
import random
import sympy as s
from .cache import digest
from .model import keys


def multiset(size,length,index):
    # Unrank lexicographic combinations with replacement.
    low=0
    for remaining in reversed(range(length)):
        for i in range(low,size):
            count=comb(size-i+remaining-1,remaining)
            if index<count:
                yield i
                low=i
                break
            index-=count


class Pool:
    def __init__(self,config):
        keys(config,'choose options')
        lo,hi=config['choose']
        self.options=config['options']
        if not self.options or not 0<=lo<=hi:
            raise ValueError('Invalid pool range or empty options')
        self.sizes=[(n,comb(len(self.options)+n-1,n)) for n in range(lo,hi+1)]
        self.count=sum(v for _,v in self.sizes)

    def select(self,i):
        for n,size in self.sizes:
            if i<size:
                return [self.options[j] for j in multiset(len(self.options),n,i)]
            i-=size
        raise IndexError(i)


class Space:
    def __init__(self,config,seed):
        keys(config,'families mode tensor_format color limits anomalies ufo diagonal max_vertices charge_basis')
        self.charge_basis=config.get('charge_basis','fixed')
        if self.charge_basis not in ('fixed','primitive'):
            raise ValueError('Expected fixed or primitive charge_basis')
        self.config=config
        self.families=[]
        self.size=0
        for f in config['families']:
            keys(f,'gauge_groups global_symmetries fields pools')
            pools=[Pool(p) for p in f.get('pools',[])]
            size=prod(p.count for p in pools)
            self.families.append((size,f,pools))
            self.size+=size
        if not 0<self.size<2**63:
            raise ValueError('Choose a finite nonempty space below 2^63')
        mode=config.get('mode','random')
        if mode not in ('random','exhaustive'):
            raise ValueError('Unknown mode')
        self.steps=[]
        if mode=='random':
            # Shuffle the range by a composition of invertible affine and
            # interval-reversal steps. No sampling with replacement.
            rng=random.Random(seed)
            for _ in range(12):
                a=rng.randrange(1,self.size+1)
                while gcd(a,self.size)!=1:
                    a=rng.randrange(1,self.size+1)
                self.steps.append((a,rng.randrange(self.size),rng.randrange(self.size+1)))

    def at(self,index):
        if not 0<=index<self.size:
            raise IndexError(index)
        rank=index
        for a,b,k in self.steps:
            rank=(a*rank+b)%self.size
            if rank<k:
                rank=k-1-rank
        for size,f,pools in self.families:
            if rank>=size:
                rank-=size
                continue
            fields=list(f.get('fields',[]))
            for pool in pools:
                rank,j=divmod(rank,pool.count)
                fields.extend(pool.select(j))
            spec={k:f.get(k,[]) for k in ['gauge_groups','global_symmetries']}
            spec.update(model=f'QFT_{index:09}',limits=self.config.get('limits',{}),
                        fields=[dict(v,name=f'X{i}') for i,v in enumerate(fields)])
            return spec


def normalized(g,value):
    kind=g['group']
    if kind=='Z':
        return int(value or 0)%g['N']
    if isinstance(value,dict):
        if 'dynkin' in value:
            from .weights import alias
            named=alias(kind,g['N'],value['dynkin'])
            if named: return named
        return digest(value)
    if kind=='U1':
        return str(s.Rational(str(value if value is not None else 0)))
    if value=='vector' or (value=='anti' and kind in ('SO','G2')):
        return 'fundamental'
    return value or 'singlet'


def unique_orders(columns):
    """Permute tied columns lazily, skipping identical copies."""
    if not columns:
        yield ()
        return
    seen=set()
    for i,c in enumerate(columns):
        if c in seen:
            continue
        seen.add(c)
        for tail in unique_orders(columns[:i]+columns[i+1:]):
            yield (c,)+tail


def fingerprint(spec,charge_basis='fixed'):
    """Canonical representation multiset modulo relabeling of equal factors."""
    factors=sorted(((section,g['group'],g.get('N',0),g)
                    for section in ('gauge_groups','global_symmetries')
                    for g in spec.get(section,[])),key=lambda x:x[:3])
    groups=[list(v) for _,v in groupby(range(len(factors)),lambda i:factors[i][:3])]
    rows=[]
    for f in spec['fields']:
        typ=f['type']
        for _ in range(f.get('generations',1)):
            def assignments(prefix):
                values=[]
                for *_,g in factors:
                    k='charges' if g['group']=='Z' else 'representations'
                    values.append(normalized(g,f.get(prefix+k,f.get(k,{})).get(g['name'])))
                return values
            rows.append((typ,f.get('chirality','L'),assignments(''),
                         assignments('right_') if typ=='dirac' else None))
    if charge_basis not in ('fixed','primitive'):
        raise ValueError('Expected fixed or primitive charge_basis')
    # Partition equal factors by their marginal representation inventories.
    # Only ties require a joint search over column permutations.
    def options(group):
        buckets={}
        for i in group:
            column=tuple((a[i],b[i] if b else '') for _,_,a,b in rows)
            choices=[column]
            if charge_basis=='primitive' and factors[i][1]=='U1':
                charges=[s.Rational(q) for pair in column for q in pair if q]
                scale=lcm(*(int(q.q) for q in charges))
                unit=gcd(*(int(q*scale) for q in charges)) or 1
                choices=[tuple(tuple(str(sign*int(s.Rational(q)*scale)//unit) if q else ''
                                     for q in pair) for pair in column) for sign in (1,-1)]
            def inventory(c):
                return tuple(sorted((r[0],r[1],x) for r,x in zip(rows,c)))
            key=min(map(inventory,choices))
            tied=tuple(sorted({c for c in choices if inventory(c)==key}))
            buckets.setdefault(key,[]).append(tied)
        return [buckets[k] for k in sorted(buckets)]
    blocks=[block for group in groups for block in options(group)]
    def walk(i,columns):
        if i==len(blocks):
            yield sorted((typ,ch,tuple(col[j] for col in columns))
                         for j,(typ,ch,_,_) in enumerate(rows))
            return
        for order in unique_orders(blocks[i]):
            for selected in product(*order):
                yield from walk(i+1,columns+selected)
    return digest([charge_basis,[g[:3] for g in factors],min(walk(0,()))])
