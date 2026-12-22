"""Anti-Hermitian generators. All scales are fixed by the defining trace metric."""
from functools import lru_cache
from itertools import combinations, permutations
import sympy as s
from .higher import number, dynkin

def unit(n,i,j):
    a=s.zeros(n)
    a[i,j]=1
    return a

def orthogonalize(mats):
    out=[]
    for a in mats:
        for b in out:
            a=a+(a*b).trace()*b
        if not a.is_zero_matrix:
            out.append(a/s.sqrt(-(a*a).trace()))
    return out

def g2():
    # Stabilizer of the octonionic three-form in so(7).
    omega={}
    for t in ('123','145','167','246','275','374','365'):
        for p in permutations(map(lambda x:int(x)-1,t)):
            omega[p]=(1 if t in ("123","145","167","246") else -1)*(-1)**sum(i>j for i,j in combinations(p,2))
    basis=list(classical('SO',7))
    rows=[]
    for p in combinations(range(7),3):
        rows.append([sum(a[p[i],j]*omega.get(p[:i]+(j,)+p[i+1:],0)
                         for i in range(3) for j in range(7)) for a in basis])
    ker=s.Matrix(rows).nullspace()
    if len(ker)!=14:
        raise ArithmeticError('G2 stabilizer')
    return orthogonalize([sum((x*a for x,a in zip(v,basis)),s.zeros(7)) for v in ker])

def classical(kind,n):
    if n<2 or kind not in ('SO','SU','USp'):
        raise ValueError('Expected SO, SU or USp and N >= 2')
    if kind=='USp':
        if n%2: raise ValueError('USp N must be even')
        m=n//2
        for i in range(m):
            for j in range(m):
                e=unit(m,i,j)
                if i<j:
                    a=e-e.T
                    yield s.diag(a,a)/2
                if i<=j:
                    b=(e+e.T)/(2 if i<j else 2*s.sqrt(2))
                    yield s.I*s.diag(b,-b)
                    yield s.Matrix.vstack(s.Matrix.hstack(s.zeros(m),b),s.Matrix.hstack(-b,s.zeros(m)))
                    yield s.I*s.Matrix.vstack(s.Matrix.hstack(s.zeros(m),b),s.Matrix.hstack(b,s.zeros(m)))
        return
    for i,j in combinations(range(n),2):
        e=unit(n,i,j)
        yield (e-e.T)/s.sqrt(2)
        if kind=='SU': yield s.I*(e+e.T)/s.sqrt(2)
    if kind=='SU':
        for k in range(1,n):
            yield s.I*s.diag(*([1]*k+[-k]+[0]*(n-k-1)))/s.sqrt(k*(k+1))

@lru_cache(64)
def algebra(kind,n):
    from . import cache
    return cache.lookup('algebra',[kind,n],lambda:_algebra(kind,n),
        lambda pair:[cache.pack_matrices(t) for t in pair],
        lambda data:tuple(cache.read_matrices(t) for t in data))


def _algebra(kind,n):
    if kind=="Spin": return algebra("SO",n)
    if kind=='U1': return (s.ImmutableMatrix([[-s.I]]),),(s.ImmutableMatrix([[0]]),)
    t=g2() if kind=='G2' else list(classical(kind,n))
    adj=[s.zeros(len(t)) for _ in t]
    # f_abc = -tr([Ta,Tb] Tc), fully antisymmetric
    for i,j in combinations(range(len(t)),2):
        c=t[i]*t[j]-t[j]*t[i]
        if c.is_zero_matrix: continue
        for k in range(j+1,len(t)):
            x=-sum(v*t[k][b,a] for (a,b),v in c.todok().items())
            if x:
                for a,b,d in [(i,j,k),(j,k,i),(k,i,j)]:
                    adj[a][d,b]=x
                    adj[a][b,d]=-x
    return tuple(map(s.ImmutableMatrix,t)),tuple(map(s.ImmutableMatrix,adj))

def rep(group,r,limit=256):
    from .higher import check_dimension
    check_dimension(group,r,limit)
    from . import cache
    if isinstance(r,dict) and 'matrices' in r:
        return _rep(group,r)
    return cache.lookup('rep',[group['group'],group.get('N'),r],
        lambda:tuple(s.ImmutableMatrix(a) for a in _rep(group,r)),
        cache.pack_matrices,cache.read_matrices)


def _rep(group,r):
    kind=group['group']
    t,adj=algebra(kind,group.get('N',0))
    if isinstance(r,dict) and set(r)=={'dynkin'}:
        from .weights import alias,construct
        n=group['N']
        w=r['dynkin']
        if kind=='SU': return dynkin(n,w)
        named=alias(kind,n,w)
        if named: return _rep(group,named)
        if kind=='Spin' and n==10 and w in ([0,0,0,0,1],[0,0,0,1,0]):
            from .higher import spin16
            return spin16(w[-1]==0)
        return construct(kind,n,tuple(w))[0]
    if isinstance(r,dict) and set(r)=={"matrices"}: return custom_rep(group,r["matrices"])
    if kind=='U1':
        return [s.Rational(str(r))*t[0]]
    if r=='singlet': return [s.zeros(1) for _ in t]
    if r in ('fundamental','vector'): return t
    if r=='anti': return [a.conjugate() for a in t]
    if r=='adjoint': return adj
    raise ValueError(f'Unsupported representation {r}')


def custom_rep(group, data):
    """Check a user-provided representation against the built-in Lie basis."""
    adj = algebra(group['group'], group.get('N', 0))[1]
    if len(data) != len(adj):
        raise ValueError("Wrong number of generator matrices")
    def entry(z):
        if isinstance(z, list):
            re, im = z
            return number(re)+s.I*number(im)
        return number(z)
    mats = [s.Matrix([[entry(z) for z in row] for row in a]) for a in data]
    n = mats[0].rows
    if not n or any(a.shape != (n,n) or a.H != -a for a in mats):
        raise ValueError("Expected anti-Hermitian square matrices of common dimension")
    for i, j in combinations(range(len(mats)), 2):
        bracket = sum((x*a for x,a in zip(adj[i][:,j],mats)),s.zeros(n))
        if any(s.simplify(v) for v in (mats[i]*mats[j]-mats[j]*mats[i]-bracket).todok().values()):
            raise ValueError("Custom representation fails Lie bracket")
    return mats
