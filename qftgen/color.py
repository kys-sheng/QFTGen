"""Exact SU(3) recoupling of component vertices into UFO color tensors."""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import prod
import sympy as s
from .groups import algebra


@lru_cache(None)
def tables():
    t,adj=algebra('SU',3)
    # tr(Ta Tb)=delta_ab/2, [Ta,Tb]=i f_abc Tc.
    # UFO T(a,triplet,antitriplet) uses the dual of the field action.
    T=[-s.I*a.T/s.sqrt(2) for a in t]
    f={(a,b,c):v/s.sqrt(2) for a,m in enumerate(adj) for (c,b),v in m.todok().items()}
    d={}
    for i,a in enumerate(T):
        for j,b in enumerate(T):
            z=a*b+b*a
            for k,c in enumerate(T):
                x=2*(z*c).trace().expand()
                if x: d[i,j,k]=x
    return T,f,d


def basis(colors):
    """Sparse columns indexed by the component tuple in external-leg order."""
    T,f,d=tables()
    pos=lambda c:[i for i,x in enumerate(colors) if x==c]
    p,q,g=pos(3),pos(-3),pos(8)
    def name(op,*idx):
        return op+'('+','.join(str(i+1 if i>=0 else i) for i in idx)+')'
    def delta(i,j): return name('Identity',i,j)
    def column(label,fn):
        out={}
        for x in product(*(range(abs(c)) for c in colors)):
            val=fn(x)
            if val: out[x]=s.expand(val)
        return label,out
    shape=len(p),len(q),len(g)
    if shape==(0,0,0):
        yield '1',{(0,)*len(colors):s.S.One}
    elif shape==(1,1,0) or shape==(0,0,2):
        i,j=p+q+g
        yield column(delta(i,j),lambda x:int(x[i]==x[j]))
    elif shape==(2,2,0):
        i,j=p
        for k,l in permutations(q):
            yield column(delta(i,k)+'*'+delta(j,l),lambda x:int(x[i]==x[k] and x[j]==x[l]))
    elif shape in ((3,0,0),(0,3,0)):
        i,j,k=p+q
        yield column(name('Epsilon' if p else 'EpsilonBar',i,j,k),lambda x:s.LeviCivita(x[i],x[j],x[k]))
    elif shape==(1,1,1):
        a,i,j=g[0],p[0],q[0]
        yield column(name('T',a,i,j),lambda x:T[x[a]][x[i],x[j]])
    elif shape==(1,1,2):
        i,j=p[0],q[0]
        for a,b in permutations(g):
            pairs={(k,l):u*v for k,u in enumerate(T) for l,v in enumerate(T)}
            yield column(name('T',a,i,-1)+'*'+name('T',b,-1,j),
                         lambda x:pairs[x[a],x[b]][x[i],x[j]])
        yield column(delta(i,j)+'*'+delta(*g),lambda x:int(x[i]==x[j] and x[g[0]]==x[g[1]]))
    elif shape==(0,0,3):
        for key,arr in [('f',f),('d',d)]:
            yield column(name(key,*g),lambda x:arr.get(tuple(x[a] for a in g),0))
    elif shape==(0,0,4):
        for u,v in [('f','f'),('d','d'),('f','d'),('d','f'),('I','I')]:
            for a,b,c,e in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
                if u=='I':
                    yield column(delta(a,b)+'*'+delta(c,e),lambda x:int(x[a]==x[b] and x[c]==x[e]))
                    continue
                left=f if u=='f' else d
                right=f if v=='f' else d
                col=defaultdict(int)
                for (i,j,m),z in left.items():
                    for (k,l,n),w in right.items():
                        if m==n:
                            idx=[0]*4
                            idx[a],idx[b],idx[c],idx[e]=i,j,k,l
                            col[tuple(idx)]+=z*w
                yield name(u,a,b,-1)+'*'+name(v,c,e,-1),dict(col)
    else:
        raise ValueError(f'Unsupported native color vertex {colors}')


@lru_cache(128)
def interpolation(colors):
    selected=[]
    echelon={}
    for label,col in basis(colors):
        v=dict(col)
        for k,b in echelon.items():
            coef=v.get(k,0)
            if coef:
                for i,x in b.items(): v[i]=s.expand(v.get(i,0)-coef*x)
        v={k:x for k,x in v.items() if x}
        if v:
            first=min(v)
            echelon[first]={i:s.expand(x/v[first]) for i,x in v.items()}
            selected.append((label,col))
    pts=list(echelon)
    return selected,pts,s.Matrix([[col.get(k,0) for _,col in selected] for k in pts]).inv()


def fit(colors,values):
    cols,points,inv=interpolation(colors)
    coefficients=inv*s.Matrix([values.get(k,0) for k in points])
    result={}
    residual=dict(values)
    for (name,col),v in zip(cols,coefficients):
        v=s.expand(v)
        if not v: continue
        result[name]=v
        for idx,c in col.items(): residual[idx]=residual.get(idx,0)-v*c
    if any(s.expand(x)!=0 for x in residual.values()):
        raise ValueError(f'Component vertex failed exact SU(3) reconstruction: {colors}')
    return result


def pack(rules,key):
    """Relabel a single SU(3) factor, reconstruct ordered tensors and certify them."""
    m=rules.model
    if not any(g['name']==key and g['group']=='SU' and g.get('N')==3 for g in rules.gauge):
        raise ValueError('Native color requires a named SU(3) gauge factor')
    f=list(m.groups).index(key)
    fund,adj=algebra('SU',3)
    bar=tuple(x.conjugate() for x in fund)
    mapping={}
    particles={}
    reps={}
    for k,x in m.slots.items():
        b=x.blocks[f]
        c=1 if x.dims[f]==1 else 3 if b==fund else -3 if b==bar else 8 if b==adj else None
        if c is None: raise ValueError('Native color supports singlets, triplets, antitriplets and adjoints')
        reps[k]=c
        if abs(c)==3 and x.spinor and k.rsplit('.',1)[0] not in rules.diracs:
            raise ValueError('Colored triplet fermions require conserved Dirac flow')
    for k in rules.diracs:
        if reps[k+'.Rc']!=({3:-3,-3:3}.get(reps[k+'.L'],reps[k+'.L'])):
            raise ValueError('Dirac color must be vectorlike')
    for name,p in rules.particles.items():
        k=p['slot']
        c=8 if k==key else reps.get(k,1)
        if c==1:
            mapping[name]=(name,0)
            particles[name]=dict(p,color=1)
            continue
        stride=1 if k==key else prod(m.slots[k].dims[f+1:])
        block,r=divmod(p['component'],stride*abs(c))
        a,j=divmod(r,stride)
        base=rules.vectors[key][0] if k==key else rules.names[k,p['component']-a*stride]
        if p['pdg_code']<0:
            base=rules.anti(base)
            if abs(c)==3: c=-c
        mapping[name]=(base,a)
        if a==0: particles[name]=dict(p,color=c,component=block*stride+j)
        if rules.particles[base]['mass']!=p['mass']: raise ValueError('Color multiplet mass splitting')
    vertices=defaultdict(lambda:defaultdict(dict))
    for legs,terms in rules.records():
        names,idx=zip(*(mapping[k] for k in legs))
        for lor,(value,_) in terms.items():
            perms=[tuple(range(len(legs)))]
            if lor in ('SSS','SSSS'):
                names_sorted=tuple(sorted(names))
                perms=[p for p in permutations(range(len(legs))) if tuple(names[i] for i in p)==names_sorted]
            elif lor=='VVSS':
                perms=[(0,1,2,3)]
                if names[0]==names[1]: perms.append((1,0,2,3))
                if names[2]==names[3]: perms+=[(p[0],p[1],3,2) for p in perms]
            elif lor=='VSS' and names[1]==names[2]: perms.append((0,2,1))
            elif lor.startswith('VVV') and names[0]==rules.vectors[key][0]: perms=permutations(range(len(legs)))
            elif lor.startswith(('FFV','FFS')) and names[0]==names[1] and particles[names[0]]['color']==8 and rules.anti(names[0])==names[0]:
                perms.append((1,0,2))
            for perm in perms:
                ns=tuple(names[i] for i in perm)
                ix=tuple(idx[i] for i in perm)
                sign=1
                tag=lor
                if lor in ('VSS','VVV'): sign=s.LeviCivita(*perm)
                if lor.startswith('VVVV') and names[0]==rules.vectors[key][0]:
                    tag='VVVV'+str(perm.index(perm[0]^int(lor[-1])))
                if lor.startswith('FFV') and perm[0]==1:
                    tag='FFVR' if lor=='FFVL' else 'FFVL'
                    sign=-1
                dest=vertices[ns][tag]
                if ix in dest and s.expand(dest[ix]-sign*value)!=0:
                    raise ValueError('Inconsistent color permutation')
                dest[ix]=sign*value
    output=[]
    for legs,terms in vertices.items():
        colors=tuple(particles[k]['color'] for k in legs)
        native={}
        for lor,col in terms.items():
            for label,v in fit(colors,col).items():
                native[label,lor]=(v,{})
        output.append((legs,native))
    rules.names={k:mapping[v][0] for k,v in rules.names.items()}
    rules.particles=particles
    rules.color_factor=key
    rules.component_map=mapping
    return output
