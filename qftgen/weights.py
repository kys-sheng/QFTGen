"""Classical highest weights in the same Lie basis as the defining matrices."""
from functools import lru_cache
from itertools import combinations
from collections import defaultdict
import sympy as s


def family(kind,n):
    if kind=='SU': return 'A',n-1
    if kind=='USp' and n>=2 and n%2==0: return 'C',n//2
    if kind in ('SO','Spin') and n>=3: return ('B' if n%2 else 'D'),n//2
    raise ValueError('Unsupported Dynkin family or rank')


def dimension(kind,n,w):
    """Weyl dimension formula in orthogonal coordinates."""
    f,r=family(kind,n)
    if len(w)!=r: raise ValueError(f'{kind}({n}) requires {r} labels')
    if kind=='SO' and (w[-1]+(w[-2] if f=='D' else 0))%2:
        raise ValueError(f'Spinorial labels require Spin({n})')
    lam=[sum(w[i:]) for i in range(r)]
    if f=='A':
        lam.append(0)
        rho=list(range(r,-1,-1))
    elif f=='C':
        rho=list(range(r,0,-1))
    else:
        half=s.Rational(w[-1],2)
        lam=[x-half for x in lam]
        if f=='D':
            lam=[x-s.Rational(w[-2],2) for x in lam]
        rho=[r-i-(s.S.Half if f=='B' else 1) for i in range(r)]
    def product(x):
        p=s.S.One
        for i,j in combinations(range(len(x)),2):
            p*=x[i]-x[j]
            if f!='A': p*=x[i]+x[j]
        if f in 'BC': p*=s.prod(x)
        return p
    return int(product([a+b for a,b in zip(lam,rho)])/product(rho))


def bracket(a,b):
    return (a*b-b*a).expand()


def inner(a,b):
    return sum(v.conjugate()*b[i,j] for (i,j),v in a.todok().items()).expand() if a.nnz() else s.S.Zero


@lru_cache(16)
def simple(kind,n):
    f,r=family(kind,n)
    def e(i,j): return s.SparseMatrix(n,n,{(i,j):1})
    if f=='A': return [e(i,i+1) for i in range(r)]
    roots=[e(i,i+1)-e(r+i+1,r+i) for i in range(r-1)]
    if f=='C': return roots+[e(r-1,n-1)]
    if f=='B': roots.append(s.sqrt(2)*(e(r-1,n-1)-e(n-1,2*r-1)))
    else: roots.append(e(r-2,2*r-1)-e(r-1,2*r-2))
    # Isotropic pairs diagonalize rotations of the real vector basis.
    u=s.SparseMatrix(s.eye(n))
    for i in range(r):
        u[:,i]=(e(2*i,0)+s.I*e(2*i+1,0))[:,0]/s.sqrt(2)
        u[:,r+i]=(e(2*i,0)-s.I*e(2*i+1,0))[:,0]/s.sqrt(2)
    return [(u*a*u.H).expand() for a in roots]


def ladders(w,cartan,d):
    """Factor Gram matrices of the candidate vectors F_i |a> by weight.

    <F_i a|F_j b> = delta_ij <a|H_i|b> + <E_j a|E_i b>.
    Each nonzero pivot adds one orthonormal state to the next layer.
    """
    r=len(w)
    weights=[w]
    up=[defaultdict(dict) for _ in w]
    pivots=[]
    layer=[0]
    while layer:
        groups=defaultdict(list)
        for a in layer:
            for i in range(r):
                target=tuple(weights[a][k]-cartan[k,i] for k in range(r))
                groups[target].append((i,a))
        layer=[]
        for target,candidates in groups.items():
            for idx,(i,a) in enumerate(candidates):
                row=[]
                for j,b in candidates[idx:]:
                    val=weights[a][i] if (i,a)==(j,b) else s.S.Zero
                    val+=sum(v*up[i][b].get(k,0) for k,v in up[j][a].items())
                    val-=sum(v*up[j][k].get(b,0) for k,v in layer_links(up,i,a,layer))
                    row.append(s.expand(val))
                if row[0]==0: continue
                norm=s.sqrt(row[0])
                k=len(weights)
                if k>=d: raise ArithmeticError('Exceeded Weyl dimension')
                pivots.append((i,a,norm,dict(layer_links(up,i,a,layer))))
                for (j,b),v in zip(candidates[idx:],row):
                    if v: up[j][k][b]=s.expand(v/norm)
                weights.append(target)
                layer.append(k)
    if len(weights)!=d: raise ArithmeticError('Weyl dimension mismatch')
    return [s.SparseMatrix(d,d,{(a,k):v for k,row in op.items() for a,v in row.items()})
            for op in up],weights,pivots


def layer_links(up,i,a,layer):
    return ((k,up[i][k][a]) for k in layer if a in up[i][k])


def lift(kind,n,roots,ops,weights):
    """Generate positive root spaces by brackets, then project the compact basis."""
    from .groups import algebra
    basis=algebra(kind,n)[0]
    h=[bracket(x,x.H) for x in roots]
    gram=s.Matrix([[inner(a,b) for b in h] for a in h]).inv()
    pairs=[(a,b) for a,b in zip(roots,ops)]
    seen={tuple(int(i==j) for i in range(len(h))) for j in range(len(h))}
    keys=sorted(seen,reverse=True)
    for key,(a,b) in zip(keys,pairs):
        for i,x in enumerate(roots):
            nxt=tuple(v+int(i==j) for j,v in enumerate(key))
            if nxt in seen: continue
            seen.add(nxt)
            y=bracket(x,a)
            if y.nnz():
                keys.append(nxt)
                pairs.append((y,bracket(ops[i],b)))
    if 2*len(pairs)+len(h)!=len(basis): raise ArithmeticError('Missing roots')
    d=len(weights)
    norms=[inner(x,x) for x,_ in pairs]
    for t in basis:
        coeff=gram*s.Matrix([inner(x,t) for x in h])
        out=s.SparseMatrix(d,d,{})
        if any(coeff):
            for j,w in enumerate(weights):
                out[j,j]=sum(a*b for a,b in zip(w,coeff))
        for (x,y),norm in zip(pairs,norms):
            z=inner(x,t)/norm
            if z: out+=z*y-z.conjugate()*y.H
        yield s.ImmutableMatrix(out.expand())


@lru_cache(12)
def construct(kind,n,w):
    roots=simple(kind,n)
    h=[bracket(x,x.H) for x in roots]
    cartan=s.Matrix([[inner(x,bracket(a,x))/inner(x,x) for x in roots] for a in h])
    ops,weights,pivots=ladders(w,cartan,dimension(kind,n,w))
    return tuple(lift(kind,n,roots,ops,weights)),ops,weights,pivots


@lru_cache(12)
def fixed_basis(kind,n,w):
    """Transport conjugation from the lowest state and take its fixed space."""
    matrices,ops,weights,pivots=construct(kind,n,w)
    d=len(weights)
    if weights[-1]!=tuple(-a for a in w):
        raise ValueError('Highest weight is complex')
    eye=s.SparseMatrix(s.eye(d))
    cols=[eye[:,d-1]]
    # J F_i = -E_i J for the compact real form.
    for i,a,norm,previous in pivots:
        v=-ops[i]*cols[a]
        for j,c in previous.items(): v-=c*cols[j]
        cols.append((v/norm).expand())
    if cols[-1]==-eye[:,0]:
        raise ValueError('Pseudoreal weight requires a paired field')
    if cols[-1]!=eye[:,0]: raise ArithmeticError('Conjugation failed')
    basis=[]
    zero=[]
    for j,weight in enumerate(weights):
        sign=next((x for x in weight if x),0)
        if sign>0:
            basis.extend([(eye[:,j]+cols[j])/s.sqrt(2),s.I*(eye[:,j]-cols[j])/s.sqrt(2)])
        elif not sign:
            for v in [eye[:,j]+cols[j],s.I*(eye[:,j]-cols[j])]:
                for b in zero: v=(v-inner(b,v)*b).expand()
                norm=inner(v,v)
                if norm: zero.append((v/s.sqrt(norm)).expand())
    u=s.SparseMatrix.hstack(*(basis+zero))
    if u.shape!=(d,d) or (u.H*u).expand()!=eye: raise ArithmeticError('Invalid real basis')
    return tuple(s.ImmutableMatrix((u.H*s.SparseMatrix(a)*u).expand()) for a in matrices)


def alias(kind,n,w):
    """Weights equivalent to named classical representations."""
    f,r=family(kind,n)
    def weight(*indices):
        return [indices.count(i) for i in range(r)]
    if not any(w): return 'singlet'
    if f=='A':
        if w==weight(0): return 'fundamental'
        if w==weight(r-1): return 'anti'
        adj=weight(0,r-1)
    else:
        vector=weight(0)
        if f=='B' and r==1: vector=weight(0,0)
        if f=='D' and r==2: vector=weight(0,1)
        if w==vector: return 'fundamental'
        if f=='C': adj=weight(0,0)
        elif f=='B' and r==2: adj=weight(1,1)
        elif f=='D' and r==3: adj=weight(1,2)
        elif r==1 or (f=='D' and r==2): return None
        else: adj=weight(1)
    if w==adj: return 'adjoint'
