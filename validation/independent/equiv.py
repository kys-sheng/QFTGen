"""Equivalent theories must have equal real parameter counts. Optional arguments: a b c."""
import sys,collections
from qftgen.model import Model
from qftgen.compiler import compile_model
def g(n,k,N=None): return dict(name=n,group=k,**({'N':N} if N else {}))
def f(n,t,r,**k): return dict(name=n,type=t,representations=r,**k)
def dy(*w): return {'dynkin':list(w)}
def run(gs,fs,glob=()):
    d=compile_model(Model(dict(model='x',gauge_groups=gs,global_symmetries=list(glob),fields=fs,limits=dict(components=120000))))
    c=collections.Counter()
    for o in d['operators']: c[o['kind']]+=1+o['add_hc']   # real parameters by class
    return dict(sorted(c.items()))
F='fundamental';C,R,W,D,M='complex_scalar','real_scalar','weyl','dirac','majorana'
U=g('Y','U1')
bad=[]
def T(name,*sides):
    try: r=[run(*s) for s in sides]; ok=all(x==r[0] for x in r); ok or bad.append(name); print('ok  ' if all(x==r[0] for x in r) else 'FAIL',name,r[0] if all(x==r[0] for x in r) else r,flush=True)
    except Exception as e: bad.append(name);print('ERR ',name,type(e).__name__,e,flush=True)
def known(name,want,s):
    r=run(*s); r==want or bad.append(name); print('ok  ' if r==want else 'FAIL',name,r,'expected',want,flush=True)
dbl=lambda rep:[f('H',C,dict(A=rep,Y=1)),f('p',W,dict(A=rep,Y=1)),f('q',W,dict(A=rep,Y=0)),f('e',W,dict(Y=-2)),f('N',W,dict(Y=-1))]
def a():
    T('SU(2)=USp(2)=Spin(3) doublets',([g('A','SU',2),U],dbl(F)),([g('A','USp',2),U],dbl(F)),([g('A','Spin',3),U],dbl(dy(1))))
    ad=lambda r:[f('P',R,dict(A=r)),f('x',W,dict(A=r),generations=2)]
    T('SU(2) adjoint=SO(3) vector',([g('A','SU',2)],ad('adjoint')),([g('A','SO',3)],ad('vector')))
    T('USp(4)=Spin(5): 5 + 4',([g('A','USp',4)],[f('P',R,dict(A=dy(0,1))),f('x',W,dict(A=F),generations=2)]),([g('A','Spin',5)],[f('P',R,dict(A='vector')),f('x',W,dict(A=dy(0,1)),generations=2)]))
    T('SU(4)=Spin(6): 6 + 4 + 4bar',([g('A','SU',4)],[f('P',R,dict(A=dy(0,1,0))),f('x',W,dict(A=F)),f('y',W,dict(A='anti'))]),([g('A','Spin',6)],[f('P',R,dict(A='vector')),f('x',W,dict(A=dy(0,0,1))),f('y',W,dict(A=dy(0,1,0)))]))
    T('SO(4) vector=SU(2)xSU(2) bidoublet',([g('A','SO',4)],[f('P',C,dict(A='vector')),f('x',W,dict(A='vector'))]),([g('A','SU',2),g('B','SU',2)],[f('P',C,dict(A=F,B=F)),f('x',W,dict(A=F,B=F))]))
    T('SO(2) vector=U(1) charge 1',([g('A','SO',2)],[f('P',R,dict(A='vector'),generations=2)]),([U],[f('P',C,dict(Y=1),generations=2)]))
def b():
    T('Spin(8) triality 8v=8s=8c',*[([g('A','Spin',8)],[f('P',R,dict(A=w))]) for w in('vector',dy(0,0,1,0),dy(0,0,0,1))])
def c():
    T('complex singlet=2 real; Weyl=Majorana',([U],[f('S',C,{}),f('n',W,{}),f('E',D,dict(Y=1))]),([U],[f('S',R,{},generations=2),f('n',M,{}),f('E',D,dict(Y=1))]))
    T('complex SU(3) octet=2 real octets',([g('A','SU',3)],[f('O',C,dict(A='adjoint'))]),([g('A','SU',3)],[f('O',R,dict(A='adjoint'),generations=2)]))
    SM=[g('C','SU',3),g('W','SU',2),U]
    q=lambda s,c:[f('H',C,dict(W=F,Y=f'{s*3}/6')),f('Q',W,dict(C=c[0],W=F,Y=f'{s}/6')),f('u',W,dict(C=c[1],Y=f'{-4*s}/6')),f('d',W,dict(C=c[1],Y=f'{2*s}/6')),f('X',D,dict(C=c[0],Y=f'{-2*s}/6')),f('S1',C,dict(C=c[1],Y=f'{2*s}/6'))]
    T('charge-conjugate whole theory',(SM,q(1,(F,'anti'))),(SM,q(-1,('anti',F))))
    T('rescale U(1) by 7',(SM,q(1,(F,'anti'))),(SM,q(7,(F,'anti'))))
    T('Dirac=Weyl L+Weyl R',([U],[f('E',D,dict(Y=1)),f('S',C,dict(Y=2))]),([U],[f('a',W,dict(Y=1)),f('b',W,dict(Y=1),chirality='R'),f('S',C,dict(Y=2))]))
    T('gauged=global U(1); field order',([U],[f('E',D,dict(Y=1)),f('S',C,dict(Y=2))]),([],[f('S',C,dict(Y=2)),f('E',D,dict(Y=1))],[U]))
    known('3-Higgs-doublet N^2 masses, N^2(N^2+1)/2 quartics',{'mass2':9,'quartic':45},([g('W','SU',2),U],[f('H',C,dict(W=F,Y='1/2'),generations=3)]))
    known('type-II seesaw scalars',{'cubic':2,'mass2':2,'quartic':5},([g('W','SU',2),U],[f('H',C,dict(W=F,Y='1/2')),f('D',C,dict(W='adjoint',Y=1))]))
for part in sys.argv[1:] or 'abc': dict(a=a,b=b,c=c)[part]()
if bad: sys.exit(1)
