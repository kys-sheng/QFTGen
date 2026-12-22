"""Optional external MadGraph smoke test on a freshly generated toy model."""
import argparse
import re
import math
from pathlib import Path
import tempfile
import subprocess
from qftgen import Model,compile_model,export_ufo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg5",type=Path,help="Path to bin/mg5_aMC")
    args = parser.parse_args()
    model = Model.load(Path(__file__).parent/"examples"/"qed.yaml")
    with tempfile.TemporaryDirectory() as root:
        work = Path(root)
        package = work/"QFTGenQED"
        info = export_ufo(model,compile_model(model),package,diagonal=True)
        f = info['slot_map']['e.L[0]']
        a = info['particles'][f]['antiname']
        v = next(p for p,r in info['particles'].items() if r['spin']==3)
        script = work/"commands.mg5"
        script.write_text(f"import model {package} -modelname\ndisplay particles\ngenerate {f} {a} > {v} {v}\noutput standalone {work/'standalone'}\nquit\n")
        run = subprocess.run([str(args.mg5.resolve()),str(script)],cwd=work,
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        print(run.stdout)
        files = list((work/'standalone').glob('SubProcesses/P*/matrix*.f'))
        if run.returncode or 'Error detected' in run.stdout or not files:
            raise SystemExit('MadGraph did not finish standalone export')
        folder = files[0].parent
        subprocess.run(['make','check'],cwd=folder,check=True)
        text = subprocess.check_output(['./check'],cwd=folder,text=True)
        print(text)
        val = float(re.search(r'Matrix element\s*=\s*(\S+)',text)[1])
        momenta = [list(map(float,row.split()[1:5])) for row in text.splitlines()
                   if re.match(r'^\s*[1-4]\s+[-+0-9.]+E[+-]',row)]
        p = momenta[0]
        a,b = [p[0]*q[0]-sum(x*y for x,y in zip(p[1:],q[1:])) for q in momenta[2:]]
        mass = info['defaults'][info['particles'][f]['mass']]
        r = mass**2*(1/a+1/b)
        # Spin averaged e+e- -> gamma gamma, including MG's identical photon divisor.
        expected = info['defaults']['g_X']**4*(a/b+b/a+2*r-r*r)
        if not math.isclose(val,expected,rel_tol=2e-5):
            raise SystemExit(f'Mismatch: MG {val}, analytic {expected}')
        print(f'PASS: MG {val}, analytic {expected} from rounded momenta')


if __name__=='__main__':
    main()
