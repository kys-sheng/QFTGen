"""Rebuild two UFOs, generate MadGraph standalone C++ and compare at fixed points."""
import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from qftgen import __version__
from .models import build, parameters, processes
from .vertices import check
from .reference import momenta, squared

POINTS = [(490.,-0.64),(760.,0.17),(1100.,0.81)]
CARDS = [
    dict(fermion=81.,scalar=135.,charged=96.,g=0.32,y=0.61,imag=0.,
         cubic=73.,quartic=0.37,portal=56.,mixed=0.22),
    dict(fermion=114.,scalar=72.,charged=127.,g=0.45,y=-0.42,imag=0.31,
         cubic=-125.,quartic=0.18,portal=79.,mixed=-0.28),
    dict(fermion=50.,scalar=176.,charged=90.,g=0.27,y=0.,imag=0.73,
         cubic=119.,quartic=0.54,portal=-45.,mixed=0.35),
]


def command(argv, cwd, stdin=None):
    run = subprocess.run(argv,cwd=cwd,input=stdin,text=True,stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,timeout=240)
    if run.returncode or 'Error detected' in run.stdout:
        raise RuntimeError(f'{argv} failed\n{run.stdout[-2500:]}')
    return run.stdout


def generate(mg5,work,name,checks):
    package = work/name
    info = build(name,package)
    checks[name] = check(package,name,info)
    channels = processes(name,info)
    yield from standalone(mg5,work,package,channels,info)


def standalone(mg5,work,package,channels,info):
    dest = work/'cpp'
    script = work/'generate.mg5'
    lines = [f'import model {package} -modelname']
    for i,legs in enumerate(channels.values(),1):
        verb = 'generate' if i==1 else 'add process'
        process = ' '.join(legs[:-2])+' > '+' '.join(legs[-2:])
        lines.append(f'{verb} {process} @{i}')
    lines += [f'output standalone_cpp {dest}', 'quit']
    script.write_text('\n'.join(lines)+'\n')
    command([sys.executable,str(mg5),str(script)],work)
    sub = dest/'SubProcesses'
    shutil.copyfile(Path(__file__).with_name('driver.cpp'), sub/'check_sa.cpp')
    for i,key in enumerate(channels,1):
        folder, = sub.glob(f'P{i}_*')
        command(['make','-j2','check'],folder)
        yield key,folder,info


def evaluate(folder,info,name,c,p):
    values = parameters(name,c)
    return run_point(folder,info,values,p)


def run_point(folder,info,values,p):
    if set(values)!=set(info['defaults']):
        raise ValueError('Benchmark parameter inventory changed')
    card = folder/'point.dat'
    card.write_text('BLOCK QFTGEN\n'+''.join(
        f'  {i}  {values[k]:.17e}  # {k}\n' for i,k in enumerate(info['defaults'],1)))
    out = command(['./check',str(card)],folder,' '.join(str(float(x)) for x in p.flat))
    line, = [l for l in out.splitlines() if l.startswith('QFTGEN_RESULT ')]
    return float(line.split()[1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path)
    parser.add_argument('--report',type=Path,required=True)
    args = parser.parse_args()
    mg5 = args.mg5.resolve()
    checks = {}
    rows = []
    for name in ('Abelian','Orthogonal'):
        with tempfile.TemporaryDirectory() as tmp:
            for channel,folder,info in generate(mg5,Path(tmp).resolve(),name,checks):
                for i,c in enumerate(CARDS):
                    masses = dict(D=c['fermion'],N=c['fermion'],S=c['scalar'],
                                  H=c['charged'],V=0.,W=0.)
                    for energy,cosine in POINTS:
                        p = momenta(energy,cosine,masses[channel[0]],masses[channel[-1]])
                        ref = float(squared(channel,p,c))
                        mg = evaluate(folder,info,name,c,p)
                        ok = (math.isfinite(ref) and ref>0 and math.isfinite(mg)
                              and math.isclose(mg,ref,rel_tol=1e-9,abs_tol=1e-13))
                        rows.append(dict(channel=channel,card=i,energy=energy,cosine=cosine,
                                         reference=ref,madgraph=mg,passed=ok))
                        if not ok:
                            print('Mismatch', rows[-1],flush=True)
                print(channel,flush=True)
    failed = sum(not r['passed'] for r in rows)
    version = (mg5.parent.parent/'VERSION').read_text().splitlines()[0].split('=')[-1].strip()
    summary = dict(qftgen=__version__,madgraph=version,comparisons=len(rows),failed=failed)
    print(summary)
    args.report.write_text(json.dumps(dict(summary=summary,vertex_checks=checks,cards=CARDS,points=rows),
                                      indent=2,allow_nan=False)+'\n')
    return int(bool(failed))


if __name__=='__main__':
    raise SystemExit(main())
