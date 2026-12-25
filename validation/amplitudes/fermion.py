"""Generate independent standalone C++ comparisons for both spinor conventions."""
import json
from pathlib import Path
import sys
import tempfile

from .__main__ import CARDS, POINTS, standalone, run_point
from .models import build, model, parameters
from .reference import momenta

from itertools import product
from functools import reduce
import math
import numpy as np
import sympy as sp

from qftgen import FermionTrees, __version__
from .reference import I2, G0, G, anti, spinors, sq

PROCESSES = {
    'Chiral': ['B > F F','B~ > F F'],
    'Abelian': ['D D~ > S S', 'D D > D D', 'D D~ > H H~', 'D D~ > D D~'],
    'Orthogonal': ['N:0 N:0 > S S', 'N:0 N:0 > N:0 N:0', 'N:0 N:1 > N:0 N:1'],
}


def decay(m):
    return np.array([[m,0.,0.,0.],[m/2,0.,0.,m/2],[m/2,0.,0.,-m/2]])


def generate(mg5, name, work):
    info = build(name,work/'Theory')
    slots = info['slot_map']
    labels = {'S':slots.get('S[0]')}
    if name=='Abelian':
        labels.update(zip(['D','D~','H','H~'],[slots[x+'[0]'] for x in ('D.L','D.Rc','H','H*')]))
    elif name=='Chiral':
        labels.update({'B':slots['B[0]'],'B~':slots['B*[0]'],'F':slots['F[0]']})
    else:
        labels.update({f'N:{i}':slots[f'N[{i}]'] for i in range(3)})
    channels = {p:tuple(labels[x] for x in p.replace('>','').split()) for p in PROCESSES[name]}
    for process,folder,info in standalone(mg5,work,work/'Theory',channels,info):
        print(process,flush=True)
        for i,c in enumerate(CARDS):
            if name=='Chiral':
                mg = run_point(folder,info,parameters(name,c),decay(c['scalar']))
                yield dict(model=name,process=process,card=i,madgraph=mg)
                continue
            mf = {'S':c['scalar'],'H':c['charged']}.get(process.split()[-2],c['fermion'])
            for e,z in POINTS:
                p = momenta(e,z,c['fermion'],mf)
                mg = run_point(folder,info,parameters(name,c),p)
                yield dict(model=name,process=process,card=i,energy=e,cosine=z,madgraph=mg)


def run(mg5):
    rows = []
    for name in PROCESSES:
        with tempfile.TemporaryDirectory() as tmp:
            rows.extend(generate(mg5,name,Path(tmp).resolve()))
    return rows

ROT = np.block([[I2,-I2],[I2,I2]])/np.sqrt(2)
GAMMA = [ROT@g@ROT.T for g in [G0,*G]]
METRIC = [1,-1,-1,-1]
C = 1j*GAMMA[2]@GAMMA[0]


def multiply(a,b):
    if np.ndim(a) and np.ndim(b):
        return a@b
    return a*b


def evaluate(expr,env):
    if expr.is_Symbol:
        return env[expr.name]
    if expr.is_Add:
        return sum(evaluate(x,env) for x in expr.args)
    if expr.is_Mul:
        return reduce(multiply,(evaluate(x,env) for x in expr.args))
    if expr.is_Pow:
        return evaluate(expr.base,env)**evaluate(expr.exp,env)
    return complex(expr)


def matrices(env,key,g):
    env['gamma'+key] = g
    env['sigma'+key] = g[:2,2:]
    env['barsigma'+key] = g[2:,:2]


def amplitudes(amp,values,p,polarization=None):
    env = dict(values,Id4=np.eye(4),C=C,eps=C[:2,:2],PL=np.diag([1,1,0,0]),PR=np.diag([0,0,1,1]))
    k = p.copy()
    k[len(amp.incoming):] *= -1
    for i,q in enumerate(k,1):
        matrices(env,str(i),sum(x*g*m for x,g,m in zip(q,GAMMA,METRIC)))
    if polarization:
        from .reference import dot
        vectors = {f'k{i}':q for i,q in enumerate(k,1)}
        for i,q in polarization.items():
            vectors[f'E{i}'] = q
            matrices(env,f'E{i}',sum(x*g*m for x,g,m in zip(q,GAMMA,METRIC)))
        for x in amp.total.free_symbols:
            if 'dot' in x.name:
                a,b = x.name.split('dot')
                env[x.name] = dot(vectors[a],vectors[b])
    if len(k)==4:
        env.update(zip('stu',[sq(k[0]+q) for q in k[1:]]))
    spins = {}
    terms = [(d.value,any(x.name=='gammaUp' or x.name.endswith('sigmaUp')
                          for x in d.value.free_symbols)) for d in amp.diagrams]
    for i,m in enumerate(amp.masses,1):
        if any(x.name in (f'w{i}',f'x{i}',f'y{i}',f'w{i}T',f'x{i}T',f'y{i}T')
               for x in amp.total.free_symbols):
            spins[i] = [ROT@(u if i<=len(amp.incoming) else anti(u))
                        for u in spinors(p[i-1],values.get(str(m),0))]
    result = []
    for state in product(*spins.values()):
        for i,w in zip(spins,state):
            for name,col in [('w',w),('x',w[:2]),('y',w[2:])]:
                env[f'{name}{i}'] = env[f'{name}{i}T'] = col
        total = sum(evaluate(t,env) for t,v in terms if not v)
        for g,m in zip(GAMMA,METRIC):
            matrices(env,'Up',g)
            matrices(env,'Down',m*g)
            total += sum(evaluate(t,env) for t,v in terms if v)
        result.append(total)
    return np.array(result)


def compare(rows):
    trees = {n:FermionTrees(model(n),diagonal=True) for n in PROCESSES}
    for row in rows:
        n,process = row['model'],row['process']
        c = CARDS[row['card']]
        mf = {'S':c['scalar'],'H':c['charged']}.get(process.split()[-2],c['fermion'])
        p = decay(c['scalar']) if n=='Chiral' else momenta(row['energy'],row['cosine'],c['fermion'],mf)
        states = []
        for basis in ('four','two'):
            amp = trees[n].amplitude(process,basis=basis)
            z = amplitudes(amp,parameters(n,c),p)
            states.append(z)
            row[basis] = float(np.vdot(z,z).real*float(amp.symmetry_factor)/(1 if n=='Chiral' else 4))
        row['passed'] = bool(np.allclose(*states,rtol=1e-10,atol=1e-12) and row['madgraph']>0
                             and all(math.isclose(row[b],row['madgraph'],rel_tol=1e-9,abs_tol=1e-13)
                                     for b in ('four','two')))
    return sum(not r['passed'] for r in rows)


if __name__=='__main__':
    mg5 = Path(sys.argv[1]).resolve()
    rows = run(mg5)
    failed = compare(rows)
    summary = dict(qftgen=__version__,madgraph=(mg5.parent.parent/'VERSION').read_text().splitlines()[0],
                   points=len(rows),failed=failed)
    print(summary)
    Path(sys.argv[2]).write_text(json.dumps(dict(summary=summary,cards=CARDS,points=rows),
                                           indent=2,allow_nan=False)+'\n')
    raise SystemExit(bool(failed))
