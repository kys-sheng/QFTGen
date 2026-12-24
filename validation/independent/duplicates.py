"""Count stored theories equal up to U(1) sign or rescaling (SU(N>2) models skipped)."""
import sys,json,sqlite3,collections
from fractions import Fraction as Q
from math import gcd,lcm
def canon(s,scale):
    g=s['gauge_groups'];u=[x['name'] for x in g if x['group']=='U1'];best=[]
    qs=[Q(str(f.get('representations',{}).get(n,0))) for f in s['fields'] for n in u]
    k=Q(1)
    if scale and any(qs):
        L=lcm(*[q.denominator for q in qs]);k=Q(L,gcd(*[int(q*L) for q in qs]))
    for sg in(1,-1):
        rows=[]
        for f in s['fields']:
            r=dict(f.get('representations',{}))
            for n in u: r[n]=str(Q(str(r.get(n,0)))*k*sg)
            rows.append(json.dumps([f['type'],r,f.get('charges')],sort_keys=True))
        best.append(json.dumps([g,s.get('global_symmetries'),sorted(rows)],sort_keys=True))
    return min(best)
S=[json.loads(r[0]) for r in sqlite3.connect(sys.argv[1]).execute('select spec from models')]
# valid equivalences for groups with (pseudo)real reps; SU(3) excluded from the sign flip count
S=[s for s in S if not any(g['group']=='SU' and g['N']>2 for g in s['gauge_groups'])]
print('duplicates',sys.argv[1],'considered',len(S),'distinct up to U(1) sign',len({canon(s,0) for s in S}),'up to sign+rescaling',len({canon(s,1) for s in S}))
