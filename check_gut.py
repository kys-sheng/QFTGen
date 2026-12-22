"""Independent Spin(10) matrix and chirality checks in trace-one normalization."""
import sympy as s
from qftgen.groups import rep
from itertools import combinations

def check(w,d,c):
    mats=[s.SparseMatrix(a) for a in rep(dict(group='Spin',N=10),dict(dynkin=w))]
    assert len(mats)==45 and all(a.rows==d and a.H==-a for a in mats)
    assert -sum((a*a for a in mats),s.SparseMatrix(s.zeros(d))).expand()==c*s.eye(d)
    m=dict(zip(combinations(range(10),2),mats))
    for i,j,k in combinations(range(10),3):
        a,b=m[i,j],m[j,k]
        assert (a*b-b*a-m[i,k]/s.sqrt(2)).expand().is_zero_matrix
    print(w,d,c,'OK',flush=True)
    return sum((m[i,i+1] for i in range(0,10,2)),s.SparseMatrix(s.zeros(d)))

if __name__=='__main__':
    a=check([0,0,0,0,1],16,s.Rational(45,8))
    b=check([0,0,0,0,2],126,s.Rational(25,2))
    # Sym^2(16) = 126 + vector. Compare characters via power sums.
    for k in range(1,7):
        x=sum((a[i,i]+a[j,j])**k for i in range(16) for j in range(i,16))
        y=(b**k).trace()+5*((s.I/s.sqrt(2))**k+(-s.I/s.sqrt(2))**k)
        assert s.expand(x-y)==0
    print('Symmetric-square power sums through degree six OK')
