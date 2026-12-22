"""Generate both native-color examples and require three MadGraph Ward checks each."""
import argparse
from pathlib import Path
import subprocess
import tempfile
from qftgen import Model,compile_model,export_ufo

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('mg5',type=Path)
    exe=parser.parse_args().mg5.resolve()
    root=Path(__file__).resolve().parent
    for name,file in [('Triplet61','native'),('Adjoint61','native_octet')]:
        with tempfile.TemporaryDirectory() as work:
            folder=Path(work)/name
            model=Model.load(root/'examples'/(file+'.yaml'))
            data=compile_model(model,tensor_format='factorized')
            info=export_ufo(model,data,folder,color='C',diagonal=True)
            processes=[]
            for spin in [2,1,3]:
                p=next(x for x in info['particles'].values() if x['color']>1 and x['spin']==spin)
                processes.append('v1 v1 > '+p['name']+' '+p['antiname'])
            commands=['import model '+str(folder)+' -modelname','generate '+processes[0]]
            commands+=['add process '+p for p in processes[1:]]
            commands+=['check brs '+p for p in processes]+['quit']
            script=Path(work)/'ward.cmd'
            script.write_text('\n'.join(commands)+'\n')
            run=subprocess.run([str(exe),str(script)],cwd=work,stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT,text=True)
            print(run.stdout,flush=True)
            if run.returncode or run.stdout.count('Summary: 1/1 passed, 0/1 failed')!=3:
                raise SystemExit('Failed Ward checks for '+name)

if __name__=='__main__': main()
