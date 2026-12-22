"""Representations in Tables 1 and 2, arXiv:1711.10391, plus alternate sextet assignments."""
import csv
from pathlib import Path
from time import perf_counter
import yaml
from qftgen import Model,compile_model
SCALARS="""S 1 1 0
S1 1 1 1
S2 1 1 2
phi 1 2 1/2
Xi 1 3 0
Xi1 1 3 1
Theta1 1 4 1/2
Theta3 1 4 3/2
omega1 3 1 -1/3
omega2 3 1 2/3
omega4 3 1 -4/3
Pi1 3 2 1/6
Pi7 3 2 7/6
zeta 3 3 -1/3
Omega1 6 1 1/3
Omega2 6 1 -2/3
Omega4 6 1 4/3
Upsilon 6 3 1/3
Phi 8 2 1/2
Review1 6 1 -1/3
Review2 6 1 2/3
Review4 6 1 -4/3
ReviewTriplet 6 3 -1/3"""
FERMIONS="""N 1 1 0
E 1 1 -1
Delta1 1 2 -1/2
Delta3 1 2 -3/2
Sigma 1 3 0
Sigma1 1 3 -1
U 3 1 2/3
D 3 1 -1/3
Q1 3 2 1/6
Q5 3 2 -5/6
Q7 3 2 7/6
T1 3 3 -1/3
T2 3 3 2/3"""


def models():
    for table in (SCALARS,FERMIONS):
        for line in table.splitlines():
            name,c,w,y=line.split()
            c,w=int(c),int(w)
            color={1:[0,0],3:[1,0],6:[2,0],-6:[0,2],8:[1,1]}[c]
            reps=dict(color={'dynkin':color},weak={'dynkin':[w-1]},hyper=y)
            kind='dirac' if table==FERMIONS else ('real_scalar' if y=='0' else 'complex_scalar')
            spec=dict(model=name,gauge_groups=[dict(name='color',group='SU',N=3),
                dict(name='weak',group='SU',N=2),dict(name='hyper',group='U1')],
                fields=[dict(name=name,type=kind,representations=reps)],limits=dict(components=110000))
            yield name,abs(c)*w,spec


if __name__=='__main__':
    out=Path('dictionary32')
    out.mkdir(exist_ok=True)
    with open('coverage32.csv','w') as f:
        writer=csv.writer(f)
        writer.writerow(['name','type','dimension','masses','quartic','seconds'])
        for name,n,spec in models():
            (out/(("PhiOctet" if name=="Phi" else name)+".yaml")).write_text(yaml.safe_dump(spec,sort_keys=False))
            start=perf_counter()
            m=Model(spec)
            assert all(x.dimension==n for x in m.slots.values())
            counts=compile_model(m)['counts']
            mass=counts.get('mass2',counts.get('mass',0))
            assert mass
            writer.writerow([name,spec['fields'][0]['type'],n,mass,counts.get('quartic',0),round(perf_counter()-start,3)])
            f.flush()
