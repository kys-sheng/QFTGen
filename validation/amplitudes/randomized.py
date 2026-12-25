"""Seeded component-theory stress tests with fresh standalone MadGraph C++."""
import argparse
from collections import defaultdict
from contextlib import closing
import sqlite3
from itertools import combinations
import json
import math
from pathlib import Path
import random
import sys
import tempfile

import numpy as np
import sympy as sp

from qftgen import (Model, ScalarTrees, FermionTrees, VectorTrees,
                    compile_model, export_ufo, __version__)
from .__main__ import standalone, run_point
from .reference import sq


FAMILIES = ('U1','SO','SU','U1xU1','USp','SUxU1')


def specification(index,rng):
    """Stratify by group, then vary ranks, charges and fields within the stratum."""
    family = FAMILIES[index%len(FAMILIES)]
    groups,fields = [],[]
    rep = {}
    if family in ('SO','SU','USp','SUxU1'):
        group = family.split('x')[0]
        n = rng.choice({'SO':[3,4,5],'SU':[2,3],'USp':[4]}[group])
        groups.append(dict(name='G',group=group,N=n))
        rep['G'] = 'vector' if group=='SO' else 'fundamental'
    if 'U1' in family:
        for name in ('XY' if family=='U1xU1' else 'X'):
            groups.append(dict(name=name,group='U1'))
            rep[name] = rng.choice([-2,-1,1,2])
    if family=='SO':
        fields.append(dict(name='N',type='majorana',representations=rep))
    elif family=='U1' and rng.randrange(2):
        fields.append(dict(name='W',type='weyl',representations=rep))
    elif family in ('U1','U1xU1','SUxU1'):
        fields.append(dict(name='D',type='dirac',representations=rep))
    scalar = dict(rep)
    if 'X' in scalar:
        scalar['X'] *= -2 if fields[0]['type']=='weyl' else rng.choice([1,3,-3])
    if family=='SO' and rng.randrange(2):
        kind = 'real_scalar'
    else:
        kind = 'complex_scalar'
    fields.append(dict(name='H',type=kind,representations=scalar))
    if rng.randrange(2) or family in ('U1','SO'):
        fields.append(dict(name='S',type='real_scalar'))
    return dict(model=f'Random{index}',gauge_groups=groups,fields=fields)


def candidates(info):
    """Cross every contact or matched pair of cubics into physical 2->2 channels."""
    particles = info['particles']
    anti = {p:x['antiname'] for p,x in particles.items()}
    ends = defaultdict(set)
    quartets = set()
    for vertex in info['vertices']:
        legs = tuple(vertex['particles'])
        if len(legs)==4:
            quartets.add(tuple(sorted(legs)))
        elif len(legs)==3:
            for i,h in enumerate(legs):
                ends[h].add(tuple(sorted(legs[:i]+legs[i+1:])))
    for h,left in ends.items():
        for a in left:
            for b in ends.get(anti[h],()):
                quartets.add(tuple(sorted(a+b)))
                if len(quartets)>100000:
                    raise ValueError('More than 100000 connected quartets')
    channels = defaultdict(set)
    for legs in quartets:
        spins = [particles[p]['spin'] for p in legs]
        family = ('gauge' if spins.count(3)==4 else 'fermion-vector' if 3 in spins and 2 in spins
                  else 'scalar-vector' if 3 in spins else 'four-fermion' if spins.count(2)==4
                  else 'fermion-scalar' if 2 in spins else 'scalar')
        for pair in combinations(range(4),2):
            incoming = tuple(legs[i] for i in pair)
            outgoing = tuple(sorted(anti[legs[i]] for i in range(4) if i not in pair))
            channels[family].add(incoming+outgoing)
    return channels


def select(info,rng,count):
    groups = candidates(info)
    pools = {k:sorted(v) for k,v in sorted(groups.items())}
    result = []
    while pools and len(result)<count:
        keys = sorted(pools)
        rng.shuffle(keys)
        for key in keys:
            pool = pools[key]
            result.append((key,pool.pop(rng.randrange(len(pool)))))
            if not pool:
                del pools[key]
            if len(result)==count:
                break
    return result


def card(defaults,rng):
    values = {}
    for key in sorted(defaults):
        if key.startswith('M'):
            value = rng.uniform(35,145)
        elif key.startswith('g_'):
            value = rng.uniform(.15,.65)
        else:
            scale = 100 if 'cubic' in key else 1
            value = scale*rng.choice([-1,1])*rng.uniform(.08,.75)
        values[key] = value
    return values


def kinematics(masses,energy,cosine):
    def pair(a,b,x,z):
        if energy<=a+b:
            raise ValueError('Closed two-body channel')
        e = (energy**2+a*a-b*b)/(2*energy)
        k = math.sqrt((energy**2-(a+b)**2)*(energy**2-(a-b)**2))/(2*energy)
        return [[e,k*x,0.,k*z],[energy-e,-k*x,0.,-k*z]]
    return np.array(pair(*masses[:2],0.,1.)+
                    pair(*masses[2:],math.sqrt(1-cosine**2),cosine))


def prepare(spec,work):
    m = Model(spec)
    data = compile_model(m)
    info = export_ufo(m,data,work/'Theory',diagonal=True)
    return m,data,info


def plan(info,rng,channels,points):
    jobs = []
    for family,legs in select(info,rng,channels):
        job = dict(category=family,legs=list(legs),points=[])
        for _ in range(points):
            values = card(info['defaults'],rng)
            masses = [values.get(info['particles'][p]['mass'],0.) for p in legs]
            p = kinematics(masses,rng.uniform(430,1150),rng.uniform(-.82,.82))
            job['points'].append(dict(parameters=values,momenta=p.tolist()))
        jobs.append(job)
    if not jobs:
        raise ValueError('No connected scattering channels')
    return jobs


def process_name(engine,legs):
    label = [engine.names[x] for x in legs]
    return ' '.join(label[:2])+' > '+' '.join(label[2:])


def symbolic(engine,process):
    amp = engine.amplitude(process)
    if not amp.diagrams:
        raise ValueError('No symbolic diagrams for '+process)
    if getattr(amp,'fermion_legs',()):
        other = engine.amplitude(process,basis='two')
        if amp.contributions!=other.contributions:
            raise ValueError('Spinor bases disagree for '+process)
    result = (amp.squared if isinstance(engine,ScalarTrees) else amp.averaged)*amp.symmetry_factor
    return result,len(amp.diagrams)


def compare(expr,values,p,mg):
    env = dict(values)
    env.update(zip('stu',[sq(p[0]+p[1]),sq(p[0]-p[2]),sq(p[0]-p[3])]))
    result = float(expr.evalf(25,subs={x:env[x.name] for x in expr.free_symbols}))
    if not math.isfinite(result) or not math.isfinite(mg):
        raise ValueError(f'Nonfinite comparison: {result}, {mg}')
    ok = math.isclose(result,mg,rel_tol=1e-8,abs_tol=1e-12)
    return dict(symbolic=result,madgraph=mg,absolute_error=abs(result-mg),
                status=('zero' if result==mg==0 else 'pass') if ok else 'mismatch')


def execute(mg5,case,work):
    case['stage'] = 'compile'
    m,data,info = prepare(case['spec'],work)
    case['set_to_zero'] = info['set_to_zero']
    if 'jobs' not in case:
        case['jobs'] = plan(info,random.Random(case['seed']),case['channels'],case['points'])
    jobs = case['jobs']
    particles = info['particles']
    channels = {}
    for i,job in enumerate(jobs):
        if len(job['legs'])!=4 or any(p not in particles for p in job['legs']):
            raise ValueError('Invalid external particle labels')
        channels[i] = tuple(job['legs'])
    engines = {}
    case['stage'] = 'MadGraph'
    for i,folder,_ in standalone(mg5,work,work/'Theory',channels,info):
        job = jobs[i]
        try:
            spins = {particles[p]['spin'] for p in job['legs']}
            cls = VectorTrees if 3 in spins else FermionTrees if 2 in spins else ScalarTrees
            if cls not in engines:
                engines[cls] = cls(m,data,diagonal=True)
            process = process_name(engines[cls],job['legs'])
            if job.get('process',process)!=process:
                raise ValueError('Component labels changed since the saved run')
            job['process'] = process
            expr,job['diagrams'] = symbolic(engines[cls],process)
            print(case['index'],process,flush=True)
            for point in job['points']:
                try:
                    values = point['parameters']
                    p = np.array(point['momenta'],dtype=float)
                    mg = run_point(folder,info,values,p)
                    point.update(compare(expr,values,p,mg))
                    if point['status']=='mismatch':
                        job['weighted_expression'] = str(expr)
                except Exception as exc:
                    point.update(status='error',error=f'{type(exc).__name__}: {exc}')
        except Exception as exc:
            job['error'] = f'{type(exc).__name__}: {exc}'
    case['stage'] = 'complete'


def fresh(index,seed,channels,points,spec=None):
    return dict(index=index,seed=seed+index,channels=channels,points=points,
                spec=spec if spec is not None else specification(index,random.Random(seed+index)))


def replay(case):
    copy = {k:case[k] for k in ('index','seed','channels','points','spec')}
    if 'model_id' in case:
        copy['model_id'] = case['model_id']
    if 'jobs' in case:
        copy['jobs'] = []
        for j in case['jobs']:
            job = {key:j[key] for key in ('category','legs','process') if key in j}
            job['points'] = [dict(parameters=p['parameters'],momenta=p['momenta'])
                             for p in j['points']]
            copy['jobs'].append(job)
    return copy


def summarize(cases):
    jobs = [job for c in cases for job in c.get('jobs',[])]
    points = [p for j in jobs for p in j['points']]
    counts = {k:sum(p.get('status','unrun')==k for p in points)
              for k in ('pass','zero','mismatch','error','unrun')}
    relative = [p['absolute_error']/abs(p['madgraph']) for p in points
                if p.get('madgraph') and 'absolute_error' in p]
    return dict(models=len(cases),channels=len(jobs),points=len(points),**counts,
                max_relative_error=max(relative,default=None),
                model_errors=sum('error' in c for c in cases),
                channel_errors=sum('error' in j for j in jobs))


def database_cases(path,seed,models,channels,points):
    """Sample row positions uniformly, reading only IDs and the chosen specs."""
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as db:
        db.execute('BEGIN')
        size, = db.execute('SELECT count(*) FROM models').fetchone()
        if models>size:
            raise ValueError(f'Requested {models} models from {size} rows')
        indices = random.Random(seed).sample(range(size),models)
        chosen = set(indices)
        ids = {i:x for i,(x,) in enumerate(db.execute('SELECT id FROM models ORDER BY id'))
               if i in chosen}
        cases = []
        for i,pos in enumerate(indices):
            row_id = ids[pos]
            spec, = db.execute('SELECT spec FROM models WHERE id=?',(row_id,)).fetchone()
            cases.append(dict(fresh(i,seed,channels,points,json.loads(spec)),model_id=row_id))
        return cases


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path)
    parser.add_argument('--report',type=Path,required=True)
    parser.add_argument('--seed',type=int,default=79)
    parser.add_argument('--models',type=int,default=6)
    parser.add_argument('--channels',type=int,default=4)
    parser.add_argument('--points',type=int,default=3)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--database',type=Path,help='Sample model specifications from a read-only QFTGen database')
    source.add_argument('--spec',type=Path)
    source.add_argument('--replay',type=Path)
    parser.add_argument('--case',type=int)
    args = parser.parse_args(argv)
    if min(args.models,args.channels,args.points)<1:
        parser.error('Counts must be positive')
    if args.report.exists():
        parser.error('Choose a new report path')
    mg5 = args.mg5.resolve()
    if not mg5.is_file() or not (mg5.parent.parent/'VERSION').is_file():
        parser.error('Expected a MadGraph executable')
    seed = args.seed
    if args.replay:
        old = json.loads(args.replay.read_text())
        seed = old['seed']
        cases = [replay(c) for c in old['cases']]
    elif args.database:
        cases = database_cases(args.database,seed,args.models,args.channels,args.points)
    else:
        spec = Model.load(args.spec).spec if args.spec else None
        cases = [fresh(i,seed,args.channels,args.points,spec)
                 for i in range(1 if spec else args.models)]
    if args.case is not None:
        cases = [c for c in cases if c['index']==args.case]
    if not cases:
        parser.error('No matching cases')
    report = dict(qftgen=__version__,madgraph=(mg5.parent.parent/'VERSION').read_text().splitlines()[0],
                  seed=seed,python=sys.version.split()[0],sympy=sp.__version__,numpy=np.__version__,cases=[])
    args.report.parent.mkdir(parents=True,exist_ok=True)
    for case in cases:
        print('Model',case['index'],case['spec'].get('gauge_groups',[]),flush=True)
        try:
            with tempfile.TemporaryDirectory() as tmp:
                execute(mg5,case,Path(tmp).resolve())
        except Exception as exc:
            case['error'] = f'{type(exc).__name__}: {exc}'
            print(case['error'],flush=True)
        report['cases'].append(case)
        summary = report['summary'] = summarize(report['cases'])
        with tempfile.NamedTemporaryFile('w',dir=args.report.parent,delete=False) as out:
            json.dump(report,out,indent=2,allow_nan=False)
            out.write('\n')
        Path(out.name).replace(args.report)
        print(summary,flush=True)
    return int(any(summary[k] for k in ('mismatch','error','unrun','model_errors','channel_errors'))
               or not summary['pass'])


if __name__=='__main__':
    raise SystemExit(main())
