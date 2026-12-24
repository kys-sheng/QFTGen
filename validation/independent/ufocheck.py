"""Rebuild T^a, f^abc, Yukawas and potential from UFO files alone and test gauge invariance. No qftgen import."""
import sys,math,importlib,cmath,random,itertools,collections,sqlite3,zipfile,io,json,tempfile,pathlib
import numpy as np
def load(path):
    path=pathlib.Path(path).resolve(); n=path.name
    for k in [k for k in sys.modules if k==n or k.startswith(n+'.')]: del sys.modules[k]
    sys.path.insert(0,str(path.parent)); importlib.invalidate_caches()
    try: return importlib.import_module(n)
    finally: sys.path.pop(0)
def check(u,seed=1,mutate=None):
    rng=random.Random(seed); env={'complex':complex,'cmath':cmath}
    for p in u.all_parameters: env[p.name]=rng.uniform(.3,1.5) if p.nature=='external' else 0.
    val={c.name:complex(eval(c.value,env)) for c in u.all_couplings}
    P={p.name:p for p in u.all_particles}; anti={n:p.antiname for n,p in P.items()}
    S=[n for n in P if P[n].spin==1];F=[n for n in P if P[n].spin==2];V=[n for n in P if P[n].spin==3]
    si={n:i for i,n in enumerate(S)};fi={n:i for i,n in enumerate(F)};vi={n:i for i,n in enumerate(V)}
    nS,nF,nV=len(S),len(F),len(V); bad=collections.Counter()
    TS=np.zeros((nV,nS,nS),complex);L=np.zeros((nV,nF,nF),complex);R=np.zeros_like(L);f=np.zeros((nV,)*3,complex)
    YL=np.zeros((nS,nF,nF),complex);YR=np.zeros_like(YL);VV=collections.Counter();V4={};pot={3:collections.Counter(),4:collections.Counter()}
    seen=set()
    for vx in u.all_vertices:
        legs=[p.name for p in vx.particles]; key=tuple(sorted(legs))
        if key in seen: bad['duplicate vertex']+=1
        seen.add(key)
        for (c,l),cc in vx.couplings.items():
            x=val[cc.name]; lor=vx.lorentz[l].name
            if mutate and mutate[0]==vx.name and mutate[1]==l: x=mutate[2](x)
            if lor=='VSS':
                v,a,b=legs; TS[vi[v],si[anti[a]],si[b]]+=x; TS[vi[v],si[anti[b]],si[a]]-=x
            elif lor in('FFVL','FFVR'):
                a,b,v=legs; (L if lor=='FFVL' else R)[vi[v],fi[anti[a]],fi[b]]-=x
            elif lor in('FFSL','FFSR'):
                a,b,h=legs; Y=YL if lor=='FFSL' else YR; Y[si[h],fi[a],fi[b]]+=x/1j
                if a!=b: Y[si[h],fi[b],fi[a]]+=x/1j
            elif lor=='VVV':
                i,j,k=[vi[q] for q in legs]
                for (a,b,c2),s in {(i,j,k):1,(j,k,i):1,(k,i,j):1,(j,i,k):-1,(i,k,j):-1,(k,j,i):-1}.items(): f[a,b,c2]+=s*x
            elif lor=='VVSS':
                v,w,a,b=legs
                for p,q in {(v,w),(w,v)}:
                    for r,s in {(a,b),(b,a)}: VV[vi[p],vi[q],si[anti[r]],si[s]]+=x
            elif lor.startswith('VVVV'): V4.setdefault(tuple(vi[q] for q in legs),{})[lor[4]]=x
            elif lor in('SSS','SSSS'): pot[len(legs)][tuple(sorted(si[q] for q in legs))]+=x/1j
    A=[fi[anti[n]] for n in F];AS=[si[anti[n]] for n in S]; maj=np.array([anti[n]==n for n in F],bool)
    # left-handed space over all names; a Dirac antiparticle row is the conjugate right current
    T=np.zeros_like(L); T+=L
    for a in range(nV):
        for x,y in zip(*np.nonzero(R[a])):
            if maj[x] and maj[y]:
                if abs(R[a,x,y]-L[a,x,y].conjugate())>1e-9: bad['majorana L/R mismatch']+=1
            else: T[a,A[x],A[y]]+=R[a,x,y].conjugate()
        for x,y in zip(*np.nonzero(L[a])):
            if maj[x] and maj[y]:
                if x!=y and L[a,y,x]==0: T[a,y,x]=-L[a,x,y].conjugate()
    tol=1e-8
    def t(name,arr):
        if np.size(arr) and np.abs(arr).max()>tol: bad[name]+=1
    for name,M in(('scalar',TS),('fermion',T)):
        if M.shape[1]:
            t(name+' antihermitian',M+M.conj().transpose(0,2,1))
            [t(name+' algebra',M[p]@M[q]-M[q]@M[p]-np.tensordot(f[p,q],M,1)) for p in range(nV) for q in range(p)]
    if nV: 
        ff=np.einsum('abe,ecd->abcd',f,f); t('jacobi',ff+ff.transpose(1,2,0,3)+ff.transpose(2,0,1,3))
        g=np.einsum('abe,cde->abcd',f,f)
        y,z=g.transpose(0,2,1,3),g.transpose(0,2,3,1)
        for n,w in (('1',-1j*(y+z)),('2',-1j*(g-z)),('3',1j*(g+y))):
            for q,d in V4.items():
                if tuple(sorted(q))!=q: bad['unsorted VVVV']+=1
                w[q]-=d.get(n,0)
            I=np.indices(w.shape); t('VVVV',w[(I[0]<=I[1])&(I[1]<=I[2])&(I[2]<=I[3])])
    if nS and nV:
        ac=np.einsum('aij,bjk->abik',TS,TS); ac=-1j*(ac+ac.transpose(1,0,2,3)); W=np.zeros_like(ac)
        for k,x in VV.items(): W[k]=x
        t('seagull',ac-W)
    if nS and nF:
        t('yukawa hermitian',YR-YL[AS][:,A][:,:,A].conj())
        [t('yukawa invariance',T[v].T@YL+YL@T[v]+np.tensordot(TS[v].T,YL,1)) for v in range(nV) if np.abs(YL).max()>0]
    mass=lambda n:env[P[n].mass.name]
    if nF:
        M=np.zeros((nF,nF)); 
        for n in F: M[fi[n],fi[anti[n]]]=mass(n)
        for a in range(nV): t('fermion mass invariance',T[a].T@M+M@T[a])
    if nS:
        m=np.array([mass(n) for n in S])
        for a in range(nV): t('scalar mass invariance',TS[a]*(m[None]-m[:,None]))
    for deg,c in pot.items():
        for k,x in c.items():
            if abs(c.get(tuple(sorted(AS[i] for i in k)),0)-x.conjugate())>tol: bad['potential hermitian']+=1
        for a in range(nV):
            r=collections.Counter()
            # Lambda_{x..}T_{x y}: use polynomial derivative, monomial coefficient = Lambda/prod n!
            for k,x in c.items():
                w=x/math.prod(math.factorial(q) for q in collections.Counter(k).values())
                for pos in range(deg):
                    for y in np.nonzero(TS[a,k[pos]])[0]: r[tuple(sorted(k[:pos]+(int(y),)+k[pos+1:]))]+=w*TS[a,k[pos],y]
            if any(abs(z)>tol for z in r.values()): bad['potential invariance']+=1
    return bad,dict(S=nS,F=nF,V=nV,vertices=len(u.all_vertices)),(T,TS,V)
def frombytes(b,tmp):
    z=zipfile.ZipFile(io.BytesIO(b)); z.extractall(tmp); return load(pathlib.Path(tmp)/z.namelist()[0].split('/')[0])
def rundb(path):
    tot=collections.Counter();n=0;mut=[0,0,collections.Counter()];ex={}
    for i,b in sqlite3.connect(path).execute('select id,ufo from models where ufo is not null'):
        with tempfile.TemporaryDirectory() as tmp:
            u=frombytes(b,tmp); bad,_,_=check(u); n+=1
            for k in bad: tot[k]+=1; ex.setdefault(k,i)
            vs=[(v,l) for v in u.all_vertices for (_,l) in v.couplings]
            if vs and n%4==0:
                r=random.Random(i); v,l=r.choice(vs); how=r.choice([lambda x:-x,lambda x:2*x])
                hit=check(u,mutate=(v.name,l,how))[0]; mut[0]+=1; mut[1]+=bool(hit)
                if not hit: mut[2][v.lorentz[l].name]+=1
    print(path,'UFOs',n,'failures',dict(tot),'first ids',ex,'| corrupted copies caught',mut[1],'/',mut[0],'missed',dict(mut[2]))
    if tot or mut[0]!=mut[1]: sys.exit(1)
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a.endswith('sqlite'): rundb(a)
        else:
            b,i,_=check(load(a)); print(a,i,'FAIL '+str(dict(b)) if b else 'ok')
            if b: sys.exit(1)
