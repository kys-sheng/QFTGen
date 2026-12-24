"""Symbolic row vs its UFO: potential, Yukawas, dropped terms, and group content against the YAML spec."""
import sys,json,zlib,sqlite3,tempfile,collections,random,cmath,math,pathlib
from fractions import Fraction as Q
import numpy as np
from ufocheck import frombytes,check
IDX={'SU':lambda n:2*n,'SO':lambda n:n-2,'USp':lambda n:n+2,'G2':lambda n:4}
def dim(g,r):
    k,n=g['group'],g.get('N',0)
    if k in('U1','Z') or r in(None,'singlet'): return 1
    if r=='adjoint': return {'SU':n*n-1,'SO':n*(n-1)//2,'USp':n*(n+1)//2,'G2':14}[k]
    return 7 if k=='G2' else n
fails=collections.Counter();n=0;drop=0;ent=0;ids={}
num=lambda s:complex(eval(s,{'I':1j,'sqrt':cmath.sqrt,'__builtins__':{}}))
for i,s,l,ck,b in sqlite3.connect(sys.argv[1]).execute('select id,spec,lagrangian,checks,ufo from models where ufo is not null'):
    spec=json.loads(s);lag=json.loads(zlib.decompress(l));ck=json.loads(ck);n+=1;bad=set()
    with tempfile.TemporaryDirectory() as t:
        u=frombytes(b,t); man=json.loads(next(pathlib.Path(t).glob('*/manifest.json')).read_text())
        rng=random.Random(1); env={'complex':complex,'cmath':cmath}
        for p in u.all_parameters: env[p.name]=rng.uniform(.3,1.5) if p.nature=='external' else 0.
        val={c.name:complex(eval(c.value,env)) for c in u.all_couplings}
        got=collections.defaultdict(complex)
        for v in u.all_vertices:
            for (_,q),c in v.couplings.items():
                o=v.lorentz[q].name
                if o in('SSS','SSSS','FFSL'): got[o[0:3],tuple(sorted(p.name for p in v.particles))]+=val[c.name]/1j
        _,_,(TF,TS,V)=check(u)
        want=collections.defaultdict(complex); known=set(env)
        A={p.name:p.antiname for p in u.all_particles}
        for o in lag['operators']:
            p=o['parameter']; zero=p in ck['set_to_zero']; drop+=zero
            if o['kind'] in('cubic','quartic','yukawa'):
                if p not in known or zero: bad.add('interaction missing'); continue
                z=(env[p]+1j*env.get('im_'+p,0))*float(Q(o['prefactor']))
                for idx,c in o['tensor']:
                    legs=[man['slot_map'][f'{a}[{k}]'] for a,k in zip(o['slots'],idx)]
                    x=z*num(c)*math.prod(math.factorial(q) for q in collections.Counter(legs[:2] if o['kind']=='yukawa' else legs).values())
                    ent+=1
                    if o['kind']=='yukawa': want['FFS',tuple(sorted(legs))]+=x
                    else:
                        want['SSS',tuple(sorted(legs))]+=x
                        if o['add_hc']: want['SSS',tuple(sorted(A[q] for q in legs))]+=x.conjugate()
            elif not zero and 'M'+p not in known: bad.add('mass lost silently')
        for k in set(got)|set(want):
            if abs(got.get(k,0)-want.get(k,0))>1e-8: bad.add('coefficient mismatch '+k[0])
        # group content, from Tr(T_a T_a)
        for name,T in(('scalar',TS),('fermion',TF)):
            for g in spec['gauge_groups']:
                tot=0
                for f in spec['fields']:
                    ferm=f['type'] in('weyl','dirac','majorana')
                    if ferm!=(name=='fermion'): continue
                    for pre in(('','right_') if f['type']=='dirac' else ('',)):
                        r=f.get(pre+'representations',f.get('representations',{})); me=r.get(g['name'])
                        ix=float(Q(str(me or 0)))**2 if g['group']=='U1' else 0 if me in(None,'singlet') else IDX[g['group']](g.get('N')) if me=='adjoint' else 1
                        tot+=ix*math.prod(dim(h,r.get(h['name'])) for h in spec['gauge_groups'] if h is not g)*(2 if f['type']=='complex_scalar' else 1)*f.get('generations',1)
                for a,v in enumerate(V):
                    if man['particles'][v]['slot']==g['name'] and T.shape[1]:
                        if abs(-np.trace(T[a]@T[a])/env['g_'+g['name']]**2-tot)>1e-6: bad.add('group content '+name)
    for k in bad: fails[k]+=1; ids.setdefault(k,i)
print(sys.argv[1],'pairs',n,'tensor entries compared',ent,'recorded dropped terms',drop,'failures',dict(fails),ids)
if fails: sys.exit(1)
