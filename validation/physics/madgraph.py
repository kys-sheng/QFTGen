"""Optional external checks for an SO(3) Majorana triplet and a scalar singlet."""
import argparse
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from qftgen import Model, compile_model, export_ufo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path,help='Path to bin/mg5_aMC')
    args = parser.parse_args()
    model = Model(dict(gauge_groups=[dict(name='G',group='SO',N=3)], fields=[
        dict(name='N',type='majorana',representations=dict(G='vector')),
        dict(name='S',type='real_scalar')]))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        ufo = folder/'MajoranaSO'
        info = export_ufo(model,compile_model(model),ufo,diagonal=True)
        a,b,_ = [p for p,r in info['particles'].items() if r['spin']==3]
        x,y,z,h = [info['slot_map'][s] for s in ('N[0]','N[1]','N[2]','S[0]')]
        tests = [f'check brs {a} {a} > {x} {x}',
                 f'check brs {a} {b} > {y} {z}',
                 f'check brs {a} {x} > {y} {h}',
                 f'check permutation {x} {x} > {h} {h}']
        script = folder/'checks.mg5'
        script.write_text('\n'.join([f'import model {ufo} -modelname',*tests,'quit','']))
        run = subprocess.run([sys.executable,str(args.mg5.resolve()),str(script)],
                             cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                             text=True,timeout=300)
        print(run.stdout)
        summaries = re.findall(r'Summary: (\d+/\d+ passed, \d+/\d+ failed)',run.stdout)
        if (run.returncode or 'Error detected' in run.stdout or
                summaries != ['1/1 passed, 0/1 failed']*len(tests)):
            raise SystemExit('Missing or failed MadGraph checks')


if __name__=='__main__':
    main()
