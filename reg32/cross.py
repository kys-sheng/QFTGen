from pathlib import Path
import subprocess,sys,shutil
d=Path('B19').resolve()
d.mkdir(exist_ok=True)
for f in ['input.yaml','operators.json']:shutil.copy('B12/'+f,d/f)
cmd=Path('B12/cmd').read_text().replace('s15 s23 > s15 s23','s15 s15 > s23 s23').replace('B12/sa','B19/sa')
(d/'cmd').write_text(cmd)
with (d/'mg.log').open('w') as log:
 subprocess.run([str(Path(sys.argv[1]).resolve()),'cmd'],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
 sub=next((d/'sa/SubProcesses').glob('P*_*'))
 subprocess.run(['make','check'],cwd=sub,stdout=log,stderr=subprocess.STDOUT,check=True)
