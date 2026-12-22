from pathlib import Path
import subprocess,sys,re
for i in map(int,sys.argv[1:]):
 sub=next(Path(f'B{i:02}/sa/SubProcesses').glob('P*_*'))
 txt=(sub/'matrix.f').read_text()
 for match in re.finditer(r'      CALL VXXXXX\(P\(0,(\d)\).*W\(1,(\d)\)\)',txt):
  n,w=match.groups()
  code=''.join(f'\n      W({j+3},{w})=P({j},{n})/500D0' for j in range(4))
  (sub/'ward.f').write_text(txt[:match.end()]+code+txt[match.end():])
  subprocess.run(['gfortran','-ffixed-line-length-132','-w','ward.f','check_sa.o','-L../../lib','-ldhelas','-lmodel','-o','ward'+n],cwd=sub,check=True)
  print(i,n,flush=True)
