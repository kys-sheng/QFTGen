"""Exact SU(n) symmetric and exterior powers in orthonormal bases."""
import ast
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb
import sympy as s


def number(value):
    """Parse rationals, square roots and I without eval or sympify on input."""
    if type(value) in (float,int):
        return s.Rational(str(value))
    if not isinstance(value,str) or len(value)>256:
        raise ValueError("Expected an exact scalar expression")
    text=value.strip()
    try:
        tree=ast.parse(text,mode='eval')
    except SyntaxError as exc:
        raise ValueError("Invalid scalar") from exc
    def read(x):
        if isinstance(x,ast.Constant) and type(x.value) in (int,float):
            return s.Rational(ast.get_source_segment(text,x))
        if isinstance(x,ast.Name) and x.id=='I':
            return s.I
        if isinstance(x,ast.UnaryOp):
            if isinstance(x.op,ast.USub): return -read(x.operand)
            if isinstance(x.op,ast.UAdd): return read(x.operand)
        if isinstance(x,ast.BinOp):
            a,b=read(x.left),read(x.right)
            if isinstance(x.op,ast.Add): return a+b
            if isinstance(x.op,ast.Sub): return a-b
            if isinstance(x.op,ast.Mult): return a*b
            if isinstance(x.op,ast.Div) and b!=0: return a/b
        if (isinstance(x,ast.Call) and isinstance(x.func,ast.Name) and x.func.id=='sqrt'
            and len(x.args)==1 and not x.keywords):
            arg=read(x.args[0])
            if arg.is_Rational and arg>=0:
                return s.sqrt(arg)
        raise ValueError("Use rational arithmetic, I and sqrt(nonnegative rational)")
    ans=s.simplify(read(tree.body))
    if ans.is_finite is not True:
        raise ValueError("Nonfinite matrix entry")
    return ans


def dynkin(n,labels):
    from .groups import algebra
    if not isinstance(labels,list) or len(labels)!=n-1 or any(type(x)!=int or x<0 for x in labels):
        raise ValueError(f"SU({n}) requires {n-1} nonnegative integer labels")
    t,adj=algebra('SU',n)
    if not any(labels): return [s.zeros(1) for _ in t]
    if labels==([2] if n==2 else [1]+[0]*(n-3)+[1]): return adj
    if n==3 and labels in ([2,1],[1,2]):
        return fifteen(labels[0]==1)
    pos=labels.index(max(labels))
    if sum(labels)==labels[pos] and pos in (0,n-2):
        return power(n,labels[pos],False,pos!=0)
    if sum(labels)==1:
        return power(n,pos+1,True,False)
    from .weights import construct
    return construct("SU",n,tuple(labels))[0]


@lru_cache(32)
def power(n,k,wedge,dual):
    from .groups import algebra
    dim=comb(n,k) if wedge else comb(n+k-1,k)
    states=list((combinations if wedge else combinations_with_replacement)(range(n),k))
    index={v:i for i,v in enumerate(states)}
    out=[]
    for a in algebra('SU',n)[0]:
        mat=s.zeros(dim)
        for (i,j),val in a.todok().items():
            for col,v in enumerate(states):
                if j not in v: continue
                if i==j:
                    mat[col,col]+=v.count(j)*val
                    continue
                if wedge and i in v: continue
                w=list(v)
                w.remove(j)
                if wedge:
                    scale=(-1)**sum(min(i,j)<x<max(i,j) for x in w)
                else:
                    scale=s.sqrt(v.count(j)*(1+v.count(i)))
                row=index[tuple(sorted(w+[i]))]
                mat[row,col]+=scale*val
        out.append(s.ImmutableMatrix(mat.conjugate() if dual else mat))
    return tuple(out)


def check_dimension(group,r,limit):
    """Check constructed weights before any cache lookup."""
    if not isinstance(r,dict) or 'dynkin' not in r: return
    n=group.get('N')
    w=r['dynkin']
    if not isinstance(w,list) or any(type(x)!=int or x<0 for x in w):
        raise ValueError('Expected nonnegative integer Dynkin labels')
    from .weights import dimension
    dim=dimension(group['group'],n,w)
    if dim>limit:
        raise ValueError(f'Dimension {dim} exceeds limits.representation ({limit})')


@lru_cache(32)
def real_basis(n,w,matrices):
    """Orthonormal fixed vectors of the antilinear epsilon/Hodge map."""
    d=matrices[0].rows
    if n==2 and w[0]>2 and w[0]%2==0:
        partners=[(d-1-i,(-1)**i) for i in range(d)]
    elif n%4==0 and sum(w)==1 and w[n//2-1]==1:
        # Complement reverses lexicographic order.
        partners=[(d-1-i,(-1)**sum(x-p for p,x in enumerate(v)))
                  for i,v in enumerate(combinations(range(n),n//2))]
    else: return matrices
    u=s.MutableSparseMatrix(d,d,{})
    for i,(j,sign) in enumerate(partners):
        if i==j:
            u[i,i]=1 if sign==1 else s.I
        elif i<j:
            u[i,i],u[j,i]=1/s.sqrt(2),sign/s.sqrt(2)
            u[i,j],u[j,j]=s.I/s.sqrt(2),-sign*s.I/s.sqrt(2)
    return tuple(s.ImmutableMatrix((u.H*s.SparseMatrix(a)*u).expand()) for a in matrices)


@lru_cache(2)
def fifteen(dual):
    """Trace-free part of Sym²(3) times the conjugate fundamental."""
    from .groups import algebra
    trace=s.zeros(3,18)
    for j,(a,b) in enumerate(combinations_with_replacement(range(3),2)):
        trace[b,3*j+a]=1 if a==b else 1/s.sqrt(2)
        if a!=b: trace[a,3*j+b]=1/s.sqrt(2)
    u=s.Matrix.hstack(*s.GramSchmidt(trace.nullspace(),True))
    out=[]
    for a,b in zip(power(3,2,False,False),algebra('SU',3)[0]):
        op=s.kronecker_product(a,s.eye(3))+s.kronecker_product(s.eye(6),b.conjugate())
        t=(u.H*op*u).expand()
        out.append(s.ImmutableMatrix(t.conjugate() if dual else t))
    return tuple(out)


def d5(kind,w,t,adj):
    if w==[0]*5: return tuple(s.zeros(1) for _ in t)
    if w==[1,0,0,0,0]: return t
    if w==[0,1,0,0,0]: return adj
    if w not in ([0,0,0,0,1],[0,0,0,1,0]):
        raise ValueError('Unsupported D5 weight')
    if kind!='Spin': raise ValueError('Chiral spinors require Spin(10)')
    return spin16(w[-1]==0)


@lru_cache(2)
def spin16(dual):
    """Restrict Clifford bivectors to even parity in five qubits."""
    x=s.Matrix([[0,1],[1,0]])
    y=s.Matrix([[0,-s.I],[s.I,0]])
    z=s.diag(1,-1)
    gamma=[s.SparseMatrix(s.kronecker_product(*([z]*i+[p]+[s.eye(2)]*(4-i))))
           for i in range(5) for p in (x,y)]
    ids=[i for i in range(32) if bin(i).count('1')%2==0]
    out=[]
    for a,b in combinations(gamma,2):
        t=(a*b).extract(ids,ids)/(2*s.sqrt(2))
        out.append(s.ImmutableMatrix(t.conjugate() if dual else t))
    return tuple(out)
