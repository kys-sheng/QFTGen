import sys
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[1]))
import qftgen as q
import validate,all_d6,derivatives,dress,four,csv
from tempfile import TemporaryDirectory
from qftgen import cache
print('Using',q.__version__,flush=True)
with TemporaryDirectory() as tmp:
    cache.configure(tmp)
    validate.main()
    dress.run()
    four.run()
    all_d6.run()
    derivatives.run()
total=conserving=0
for file in ['dimension6.csv','derivatives.csv']:
    with (root/file).open() as stream:
        r=csv.reader(stream)
        next(r)
        for row in r:
            fields=row[1 if file=='dimension6.csv' else 0].split()
            b3=sum((-1 if k.endswith('+') else 1)*{'Q':1,'uC':-1,'dC':-1}.get(k.rstrip('+'),0) for k in fields)
            validate.check(row[2]==row[3],fields)
            total+=int(row[3])
            if b3==0: conserving+=int(row[3])
validate.check((total,conserving)==(3045,2499),'d6 total')
print('d6 all',total,'baryon conserving',conserving,'baryon violating',total-conserving)
