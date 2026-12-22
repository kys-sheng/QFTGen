from pathlib import Path
import subprocess,re,json
for d in sorted(Path('.').glob('B??')):
 sub=next((d/'sa/SubProcesses').glob('P*_*'))
 txt=(sub/'check_sa.f').read_text()
 assert 'CALL SMATRIX(P,MATELEM)' in txt
 (sub/'var.f').write_text(txt.replace('CALL SMATRIX(P,MATELEM)','CALL UPDATE_AS_PARAM2(1D6,0.31D0)\n      CALL SMATRIX(P,MATELEM)'))
 subprocess.run(['gfortran','-ffixed-line-length-132','-w','var.f','matrix.o','-L../../lib','-ldhelas','-lmodel','-o','vary'],cwd=sub,check=True)
 def val(ex):
  return float(re.search('Matrix element = +([^ ]+)',subprocess.check_output(['./'+ex],cwd=sub,text=True))[1])
 a,b=val('check'),val('vary')
 print(d,a,b,flush=True)
 assert a==b and a>0
