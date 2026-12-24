"""Operator counts by numerical Weyl integration, my own characters, compared with stored rows."""
import sys,json,zlib,sqlite3,itertools,collections
from fractions import Fraction as Q
import numpy as np
def roots(k,n):
    if k=='SU':
        e=np.vstack([np.eye(n-1,dtype=int),-np.ones((1,n-1),int)]); return [e[i]-e[j] for i in range(n) for j in range(n) if i!=j],list(e)
    if k=='G2':
        s=[np.array(x) for x in((1,0),(0,1),(-1,-1))]; w=[x*t for x in s for t in(1,-1)]
        return w+[s[i]-s[j] for i in range(3) for j in range(3) if i!=j],w+[np.zeros(2,int)]
    r=n//2;e=np.eye(r,dtype=int); w=[t*x for x in e for t in(1,-1)]
    ro=[a*e[i]+b*e[j] for i in range(r) for j in range(i) for a in(1,-1) for b in(1,-1)]
    if k=='USp': ro+=[2*x for x in w]
    elif n%2: ro+=w; w=w+[np.zeros(r,int)]
    return ro,w
def grid(k,n,N=20):
    ro,w=roots(k,n); r=len(w[0]); th=np.stack(np.meshgrid(*[np.arange(N)/N]*r,indexing='ij'),-1).reshape(-1,r)
    m=np.prod([1-np.exp(2j*np.pi*th@x) for x in ro],0).real; m/=m.sum()
    return th,m,ro,w
G={}
def chi(k,n,rep,p):
    th,m,ro,w=G.setdefault((k,n),grid(k,n))
    if rep=='singlet': return np.ones(len(th),complex)
    s=lambda ws:sum(np.exp(2j*np.pi*p*(th@x)) for x in ws)
    if rep in('fundamental','vector'): return s(w)
    if rep=='anti': return s(w).conj()
    if rep=='adjoint': return s(ro)+len(w[0])
    raise KeyError(rep)
def counts(spec):
    fac=[g for g in spec['gauge_groups']+spec.get('global_symmetries',[])]; na=[g for g in fac if g['group'] not in('U1','Z')]
    slots=[]  # (spinor, reps, charges, sign)
    def add(f,sp,pre='',s=1):
        rp=f.get(pre+'representations',f.get('representations',{}));ch=f.get(pre+'charges',f.get('charges',{}))
        q=tuple(Q(str(rp.get(g['name'],0)))*s if g['group']=='U1' else ch.get(g['name'],0)*s for g in fac if g['group'] in('U1','Z'))
        slots.append((sp,tuple(rp.get(g['name'],'singlet') for g in na),q,s))
    for f in spec['fields']:
        for _ in range(f.get('generations',1)):
            t=f['type']
            if t=='real_scalar': add(f,0)
            elif t=='complex_scalar': add(f,0);add(f,0,s=-1)
            elif t=='dirac': add(f,1);add(f,1,'right_',-1)
            else: add(f,1,s=-1 if f.get('chirality')=='R' else 1)
    ab=[g for g in fac if g['group'] in('U1','Z')]
    def ch(i,p):
        out=[]
        for g,r in zip(na,slots[i][1]):
            x=chi(g['group'],g.get('N',0),r,p); out.append(x.conj() if slots[i][3]<0 else x)
        return out
    def plet(i,n):  # list of (weight, per-factor arrays)
        c=lambda p:ch(i,p)
        mul=lambda *a:[np.prod(x,0) for x in zip(*a)] if na else []
        return {1:[(1,c(1))],2:[(.5,mul(c(1),c(1))),(.5,c(2))],3:[(1/6,mul(c(1),c(1),c(1))),(.5,mul(c(1),c(2))),(1/3,c(3))],
          4:[(1/24,mul(c(1),c(1),c(1),c(1))),(.25,mul(c(1),c(1),c(2))),(1/8,mul(c(2),c(2))),(1/3,mul(c(1),c(3))),(.25,c(4))]}[n]
    memo={}
    def dim(ms):
        for j,g in enumerate(ab):
            s=sum(slots[i][2][j] for i in ms)
            if (s if g['group']=='U1' else s%g['N']): return 0
        tot=0
        parts=[memo.setdefault((i,n),plet(i,n)) if (i,n) not in memo else memo[i,n] for i,n in collections.Counter(ms).items()]
        for combo in itertools.product(*parts):
            z=np.prod([c[0] for c in combo])
            for k,g in enumerate(na):
                z=z*np.sum(np.prod([c[1][k] for c in combo],0)*G[g['group'],g.get('N',0)][1])
            tot+=z
        assert abs(tot-round(tot.real if isinstance(tot,complex) else tot.real))<1e-6,(tot,ms); return round(tot.real)
    s0=[i for i,x in enumerate(slots) if not x[0]];s1=[i for i,x in enumerate(slots) if x[0]]; real=collections.Counter()
    for d,k in((1,'tadpole'),(2,'mass2'),(3,'cubic'),(4,'quartic')): real[k]=sum(dim(m) for m in itertools.combinations_with_replacement(s0,d))
    for p in itertools.combinations_with_replacement(s1,2):
        real['mass']+=2*dim(p)
        for h in s0: real['yukawa']+=2*dim(p+(h,))
    return {k:v for k,v in real.items() if v}
if __name__=='__main__':
    n=bad=0;ops=0
    for i,s,l in sqlite3.connect(sys.argv[1]).execute('select id,spec,lagrangian from models'):
        c=collections.Counter()
        for o in json.loads(zlib.decompress(l))['operators']: c[o['kind']]+=1+o['add_hc']
        mine=counts(json.loads(s)); n+=1; ops+=sum(mine.values())
        if mine!=dict(c): bad+=1; bad<4 and print('MISMATCH',i,mine,dict(c),s)
    print(sys.argv[1],'models',n,'real parameters',ops,'mismatches',bad)
    if bad: sys.exit(1)
