from pathlib import Path
import json,csv
rows=[]
for i in range(1,21):
 d=Path(f'B{i:02}')
 data=json.loads((d/'results.json').read_text())
 assert len(data)==3
 for r in data:
  power=4 if i in (1,2,8,13,14,15,16,17,18) else 16
  factors=[x for k,x in r.items() if k.startswith('g_') or k in ('quartic','cubic','yukawa')]
  assert len(factors)==(2 if 14<=i<=18 else 1)
  scale=max(abs(x/power-1) for x in factors)
  assert len(r['ward'])==(4 if i in (5,11) else 2 if i in (6,7,9,10,14,15,16,17,18) else 0)
  rows.append([d.name,r['c'],r['mg'],r['expected'],r['relative'],scale,len(r['ward']),max(r['ward'].values(),default=0),r['exchange']])
for j in [4,5,7]:print(j,max(r[j] for r in rows))
print('Ward tests',sum(r[6] for r in rows))
for i,j in [(3,20),(3,4),(14,17),(14,18)]:
 assert [r[2] for r in rows if r[0]==f'B{i:02}']==[r[2] for r in rows if r[0]==f'B{j:02}']
with open('validation.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','cos_theta','MG_squared','reference','relative_error','scaling_error','ward_legs','max_ward','outgoing_swap_ratio']);w.writerows(rows)
assert all(r[4]<1e-6 and r[5]<1e-8 and r[7]<1e-8 and (r[8] is None or abs(r[8]-1)<1e-8) for r in rows)
