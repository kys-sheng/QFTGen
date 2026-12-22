from pathlib import Path
import sys, subprocess, yaml, json
from qftgen import Model,compile_model,export_ufo
R,C,D,M='real_scalar','complex_scalar','dirac','majorana'
def group(name,n):
 return dict(name=name,group='SO' if n>0 else 'USp',N=abs(n)) if n else dict(name=name,group='G2')
def case(i):
 if i in (21,22):return dict(model=f"B{i}",gauge_groups=[dict(name="A",group="SU",N=i-19)],fields=[dict(name="X",type=C,representations={"A":{"dynkin":[3] if i==21 else [2,0]},"F":1})],global_symmetries=[dict(name="F",group="U1")])
 ns={5:[5],6:[7],7:[8],8:[10],9:[-4],10:[-6],11:[0],12:[0],13:[5,5],14:[5,-4],15:[0,5],16:[5,5],17:[-4,5],18:[5,-4]}.get(i,[])
 keys='JK' if i==18 else 'AB'
 gs=[group(k,n) for k,n in zip(keys,ns)]
 fs=[]
 def field(t,k='X',factors=keys):
  reps={a:'fundamental' for a in factors[:len(ns)]}
  if t==D:reps['F']=1
  fs.append(dict(name=k,type=t,representations=reps))
 if i in (1,2,3,4,6,8,13,20):field(R,factors='A')
 if i in (2,8,13):field(R,'Y','B' if i==13 else 'A')
 if i in (3,20):field(M if i==3 else 'weyl','N')
 if i==9:field(C)
 if i in (4,7,10) or 14<=i<=18:field(D,'P' if i!=18 else 'T')
 if i==12:
  for k in 'XYZ':field(R,k)
 spec=dict(model=f'B{i:02}',fields=fs,gauge_groups=gs)
 if any(f['type']==D for f in fs):spec['global_symmetries']=[dict(name='F',group='U1')]
 return spec

def run(i):
 d=Path(f'B{i:02}').resolve()
 d.mkdir(exist_ok=True)
 spec=case(i)
 (d/'input.yaml').write_text(yaml.safe_dump(spec,sort_keys=False))
 m=Model(spec)
 data=compile_model(m)
 (d/'operators.json').write_text(json.dumps(data))
 u=d/'ModelUFO'
 out=export_ufo(m,data,u,diagonal=True)
 def p(k,j=0):return out['slot_map'][f'{k}[{j}]']
 def v(k,j=0):return next(n for n,t in out['particles'].items() if t['slot']==k and t['component']==j)
 if i in (1,2,8,13):legs=[p('X')]*2+[p('X' if i==1 else 'Y',int(i==8))]*2
 if i==12:legs=[p('X'),p('Y',1)]*2
 if i in (3,20):legs=[p('N')]*2+[p('X')]*2
 if i==4:legs=[p('P.L'),p('P.Rc')]+[p('X')]*2
 if i in (5,11):legs=[v('A')]*2+[v('A',1)]*2
 if i==6:legs=[p('X')]*2+[v('A')]*2
 if i in (9,21,22):legs=[p('X'),p('X*')]+[v('A')]*2
 if i in (7,10):legs=[p('P.L'),p('P.Rc')]+[v('A')]*2
 if 14<=i<=18:
  k='T' if i==18 else 'P'
  a,b='JK' if i==18 else 'AB'
  from qftgen.groups import algebra
  x,y=[algebra(g['group'],g.get('N',0))[0][0] for g in spec['gauge_groups']]
  j=next(j for j in range(x.rows) if x[j,0])
  l=next(j for j in range(y.rows) if y[j,0])
  legs=[p(k+'.L'),p(k+'.Rc',j*y.rows+l),v(a),v(b)]
  (d/'factor').write_text(str(float(abs(x[j,0]*y[l,0])**2)))
 proc=' '.join(legs[:2])+' > '+' '.join(legs[2:])
 (d/'cmd').write_text(f'import model {u} -modelname\ngenerate {proc}\noutput standalone {d}/sa\nquit\n')
 with (d/'mg.log').open('w') as log:
  subprocess.run([str(Path(sys.argv[1]).resolve()),'cmd'],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
  sub=next((d/'sa/SubProcesses').glob('P*_*'))
  subprocess.run(['make','check'],cwd=sub,stdout=log,stderr=subprocess.STDOUT,check=True)
 print(i,proc,flush=True)
if __name__=='__main__':run(int(sys.argv[2]))
