"""Reproducible, bounded stress tests of the renormalizable matter compiler."""
import argparse
from collections import Counter
import json
from pathlib import Path
import random

import yaml
from qftgen import __version__
from .checks import validate

ROOT = Path(__file__).resolve().parents[2]


def group(name, family, n=None):
    return dict(name=name, group=family, **({} if n is None else dict(N=n)))


def field(name, kind, **reps):
    return dict(name=name, type=kind, representations=reps)


def fixed():
    for name in ('portal','fermions','product'):
        yield name, yaml.safe_load((ROOT/'examples'/f'{name}.yaml').read_text())
    for name,family,n,rep in [
        ('quintet','SU',2,{'dynkin':[4]}), ('septet','SU',2,{'dynkin':[6]}),
        ('octet','SU',3,'adjoint'), ('exceptional','G2',None,'fundamental')]:
        yield name, dict(gauge_groups=[group('G',family,n)],
                         fields=[field('X','real_scalar',G=rep)])
    yield 'repeated', dict(gauge_groups=[group(k,'SU',2) for k in 'AB'],
        fields=[dict(field('H','complex_scalar',A='fundamental',B='fundamental'),generations=2),
                field('a','weyl',A='fundamental'),field('b','weyl',B='fundamental')])
    yield 'chirality', dict(gauge_groups=[group(k,'U1') for k in 'XY'],
        fields=[dict(field('D','dirac',X=1,Y=-1),right_representations=dict(X=2,Y=1)),
                field('S','complex_scalar',X=1,Y=2)])
    yield 'neutral', dict(fields=[field('N','majorana'),field('D','dirac'),
                                  field('S','real_scalar')])


def randomized(rng):
    family,n = rng.choice([('SU',2),('SU',3),('SO',3),('SO',5),('USp',4),('U1',None)])
    groups = [group('G',family,n)]
    if rng.randrange(2):
        groups.append(group('X','U1'))
    discrete = rng.choice([0,2,3])
    fields = []
    for i in range(rng.randint(2,4)):
        kind = rng.choice(('complex_scalar','real_scalar') if i==0 else
                          ('weyl','majorana','dirac','real_scalar','complex_scalar'))
        real = kind in ('majorana','real_scalar')
        reps = {}
        for g in groups:
            if g['group']=='U1':
                rep = 0 if real else rng.choice([-1,0,1,'1/2'])
            elif real:
                rep = rng.choice(['singlet'] + (['vector'] if family=='SO' else
                                  ['adjoint'] if family=='SU' and n==2 else []))
            else:
                rep = rng.choice(['fundamental','anti','singlet'])
            reps[g['name']] = rep
        f = field('f'+str(i),kind,**reps)
        if discrete:
            f['charges'] = {'P':rng.randrange(discrete) if not real or discrete==2 else 0}
        if kind=='weyl':
            f['chirality'] = rng.choice(['L','R'])
        fields.append(f)
    return dict(gauge_groups=groups, fields=fields,
                global_symmetries=[group('P','Z',discrete)] if discrete else [])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed',type=int,default=700)
    parser.add_argument('--random',type=int,default=100)
    parser.add_argument('--report',type=Path)
    parser.add_argument('--model',type=Path,help='Run only this small YAML or JSON model')
    args = parser.parse_args()
    if args.random<0:
        parser.error('--random must be nonnegative')
    rng = random.Random(args.seed)
    if args.model:
        cases = [(args.model.name,yaml.safe_load(args.model.read_text()))]
    else:
        cases = list(fixed()) + [(f'random-{i}',randomized(rng)) for i in range(args.random)]
    totals, failures, results = Counter(), [], []
    for name,spec in cases:
        try:
            counts = validate(spec)
        except Exception as exc:
            failure = dict(name=name,spec=spec,error=f'{type(exc).__name__}: {exc}')
            failures.append(failure)
            print(json.dumps(failure),flush=True)
        else:
            totals.update(counts)
            results.append(dict(name=name,**counts))
    summary = dict(version=__version__,seed=args.seed,passed=len(results),failed=len(failures),**totals)
    print(json.dumps(summary))
    if args.report:
        args.report.write_text(json.dumps(dict(summary=summary,results=results,failures=failures),
                                          indent=2)+'\n')
    return int(bool(failures))


if __name__=='__main__':
    raise SystemExit(main())
