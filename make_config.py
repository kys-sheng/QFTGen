from pathlib import Path
import yaml
families=[]
for i,(kind,n) in enumerate([('SO',3),('SO',5),('SU',2),('SU',3),('USp',4),('G2',None),('SU',2),('U1',None)]):
    groups=[dict(name='A',group=kind,**(dict(N=n) if n else {}))]
    if i==6:groups.append(dict(name='B',group='SU',N=2))
    if kind!='U1':groups.append(dict(name='X',group='U1'))
    opts=[]
    for typ in ['weyl','dirac']:
        for r in ['singlet','fundamental']:
            for q in [-2,-1,0,1,2]:
                rep={'A':r,'X':q} if kind!='U1' else {'A':q if r=='singlet' else 3*q}
                opts.append(dict(type=typ,representations=rep))
    if i==6:
        opts.extend(dict(type='weyl',representations=dict(A='fundamental',B='fundamental',X=q)) for q in [0,1])
    scalars=[dict(type='real_scalar'),dict(type='complex_scalar',representations={'A':1} if kind=='U1' else {'X':1})]
    if kind in ['SO','G2']:scalars.append(dict(type='real_scalar',representations={'A':'vector'}))
    if kind in ('SU','USp'):scalars.append(dict(type='complex_scalar',representations={'A':'fundamental','X':1}))
    if i==6: scalars.append(dict(type='complex_scalar',representations={'B':'fundamental','X':1}))
    families.append(dict(gauge_groups=groups,pools=[dict(choose=[1,1],options=scalars),dict(choose=[2,4],options=opts)]))
config=dict(mode='random',anomalies='off',ufo='off',families=families)
Path('configs/production.yaml').write_text(yaml.safe_dump(config,sort_keys=False))
for kind,n in [('SO',5),('USp',4),('G2',None),('SU',3)]:
    group=dict(name='A',group=kind)
    if n:group['N']=n
    options=[dict(type=t,representations={'A':rep},charges={'P':z})
             for t in ['weyl','dirac'] for rep in ['fundamental','singlet'] for z in range(3)]
    scalar=dict(type='real_scalar',representations={'A':'vector'}) if kind in ('SO','G2') else dict(type='complex_scalar',representations={'A':'fundamental'})
    families.append(dict(gauge_groups=[group],global_symmetries=[dict(name='P',group='Z',N=3)],
        pools=[dict(choose=[1,1],options=[dict(type="real_scalar"),scalar]),
               dict(choose=[1,4],options=options)]))
families.append(dict(gauge_groups=[],pools=[dict(choose=[1,5],options=[dict(type=t) for t in ['real_scalar','majorana','weyl','dirac']])]))
Path('configs/production.yaml').write_text(yaml.safe_dump(config,sort_keys=False))
