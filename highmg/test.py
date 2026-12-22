from pathlib import Path
import numpy as np, json,subprocess,re,sys,math
from qftgen.groups import algebra
def ref(i,p,c,d):
 E=500
 m=100
 s=4*E**2
 if i in (1,2,8,13):return .1**2/2
 if i in (12,19):
  u=-2*(E**2-m**2)*(1+c)
  return (1/((s if i==12 else -2*(E**2-m**2)*(1-c))-m*m)+1/(u-m*m))**2/(2 if i==19 else 1)
 if i in (3,4,20):
  # spin sum by explicit gamma matrix traces
  eye=np.eye(2);O=np.zeros((2,2))
  g0=np.diag([1,1,-1,-1])
  g=[g0]+[np.block([[O,np.array(z)],[-np.array(z),O]]) for z in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
  def slash(q):return g0*q[0]-sum(x*y for x,y in zip(g[1:],q[1:]))
  M=m*np.eye(4)
  def prop(q):return (slash(q)+M)/(q[0]**2-q[1:]@q[1:]-m*m)
  T=prop(p[0]-p[2])+prop(p[0]-p[3])
  return .1**4*np.trace((slash(p[1])-M)@T@(slash(p[0])+M)@g0@T.conj().T@g0).real/8
 if i in (5,11):
  t,u=-s*(1-c)/2,-s*(1+c)/2
  A=algebra('SO',5)[0] if i==5 else algebra('G2',0)[0]
  b=A[0]*A[1]-A[1]*A[0]
  f=float(-(b*b).trace())
  return .5**4*f**2*(s**4+t**4+u**4)/(t*t*u*u)
 beta=math.sqrt(1-m*m/E**2)
 if i in (6,9,21,22):
  return 2*.5**4*({21:2.25,22:1}.get(i,.25))*(1+(1-2*beta**2*(1-c*c)/(1-beta**2*c*c))**2)
 a,b=E*E*(1-beta*c),E*E*(1+beta*c)
 r=m*m*(1/a+1/b)
 return .5**4*(a/b+b/a+2*r-r*r)*(.25 if i<14 else 2*float((d/'factor').read_text()))
def run(i):
 d=Path(f'B{i:02}').resolve()
 sub=next((d/'sa/SubProcesses').glob('P*_*'))
 card=d/'sa/Cards/param_card.dat'
 backup=d/'original.dat'
 if not backup.exists():backup.write_bytes(card.read_bytes())
 def setcard(scale=''):
  lines=[]
  for line in backup.read_text().splitlines():
   z=re.match(r'^( +\d+ +)(\S+)( +# (\w+) *)$',line)
   if z:
    k=z[4]; val=float(z[2])
    if k.startswith('cubic'):val=1 if i in (12,19) else 0
    if k.startswith('quartic') and i in (12,19):val=0
    if scale and k.startswith(scale):val*=2
    line=z[1]+str(val)+z[3]
   lines.append(line)
  card.write_text('\n'.join(lines)+'\n')
 def evaluate(p,exe='check'):
  np.savetxt(sub/'PS.input',p)
  text=subprocess.check_output(['./'+exe],cwd=sub,text=True)
  return float(re.search('Matrix element = +([^ ]+)',text)[1])
 rows=[]
 for c in (-.58,.17,.73):
  a=500 if i in (5,11) else math.sqrt(240000)
  b=a if i in (1,2,3,4,8,12,13,19,20) else 500
  x=b*math.sqrt(1-c*c)
  p=np.array([[500,0,0,a],[500,0,0,-a],[500,.6*x,.8*x,b*c],[500,-.6*x,-.8*x,-b*c]])
  setcard()
  val=evaluate(p)
  expected=ref(i,p,c,d)
  row=dict(c=c,mg=val,expected=expected,relative=abs(val/expected-1))
  for k in (['quartic'] if i in (1,2,8,13) else ['cubic'] if i in (12,19) else ["yukawa"] if i in (3,4,20) else ['g_A','g_B'] if 14<=i<=17 else ['g_J','g_K'] if i==18 else ['g_A']):
   setcard(k)
   row[k]=evaluate(p)/val
  setcard()
  row['exchange']=evaluate(p[[0,1,3,2]])/val if i not in (12,) else None
  row['ward']={exe.name:math.sqrt(abs(evaluate(p,exe.name)/val)) for exe in sub.glob('ward[1-4]')}
  rows.append(row)
 (d/'results.json').write_text(json.dumps(rows,indent=2))
 print(i,rows[0],flush=True)
if __name__=='__main__':
 for i in sys.argv[1:]:run(int(i))
