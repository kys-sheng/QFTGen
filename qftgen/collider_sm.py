"""Project compatible QFTGen multiplets onto a fixed physical SM."""
from fractions import Fraction
from .electroweak import register, rotated
from .collider import standard_model, UP, DOWN, LEPTONS, NU
from .compiler import compile_model
from .search import normalized
from .model import Model

# Physical flavour convention. The up component of Q is chosen diagonal.
ROLES = {
    ('fundamental','fundamental',Fraction(1,6),'L'): 'Q',
    ('fundamental','singlet',Fraction(2,3),'R'): 'u',
    ('fundamental','singlet',Fraction(-1,3),'R'): 'd',
    ('singlet','fundamental',Fraction(-1,2),'L'): 'L',
    ('singlet','singlet',Fraction(-1),'R'): 'e',
}


def project(spec,data=None,*,invisible=(),stable=()):
    m=Model(spec)
    groups=spec.get('gauge_groups',[])
    labels={(g['group'],g.get('N')):g['name'] for g in groups}
    if len(groups)!=3 or set(labels)!={('SU',3),('SU',2),('U1',None)}:
        raise ValueError('Require exactly SU(3) x SU(2) x U(1) with SM hypercharge')
    color,weak,hyper=labels['SU',3],labels['SU',2],labels['U1',None]
    if set(m.groups)!=set(labels.values()):
        raise ValueError('Only discrete additional global symmetries are supported')
    def representation(f,key):
        return normalized(m.groups[key],f.get('representations',{}).get(key))
    roles={k:[] for k in ROLES.values()}
    extra={}
    higgs=[]
    for f in spec['fields']:
        c,w=representation(f,color),representation(f,weak)
        y=Fraction(representation(f,hyper))
        n=f.get('generations',1)
        names=[f['name']+(f'[{i+1}]' if n>1 else '') for i in range(n)]
        if f['type']=='weyl' and (c,w,y,f.get('chirality','L')) in ROLES:
            role=ROLES[c,w,y,f.get('chirality','L')]
            roles[role].extend(names)
        elif not any(f.get('charges',{}).values()) and (c,w,y,f['type'])==('singlet','fundamental',Fraction(1,2),'complex_scalar'):
            higgs.extend(names)
        elif f['type'] in ('real_scalar','complex_scalar','majorana','dirac') and c in (
                'singlet','fundamental','anti','adjoint'):
            for x in names:
                if f['type']=='dirac':
                    l,r=m.slots[x+'.L'],m.slots[x+'.Rc']
                    if l.blocks!=r.conjugate(x).blocks or any(
                            (a+b)%n for a,b,n in zip(l.discrete,r.discrete,m.moduli.values())):
                        raise ValueError(f'{x} must be vector-like')
                extra[x]=(c,y,f['type'])
        else:
            raise ValueError(f"Unsupported field {f['name']}")
    if len(higgs)!=1 or any(len(v)!=3 for v in roles.values()):
        raise ValueError('Require one SM Higgs and three generations of each SM fermion')
    h=higgs[0]
    t=standard_model()
    if any(m.slots[h].discrete):
        raise ValueError('Charged Higgs under a discrete symmetry requires symmetry breaking')
    components={}
    for role,slots in roles.items():
        for i,k in enumerate(slots):
            if role in ('u','d','e'):
                k+='.Rc'
            components[k]={'Q':(UP[i],DOWN[i]),'L':(NU[i],LEPTONS[i]+'-'),
                           'u':(UP[i]+'~',),'d':(DOWN[i]+'~',),'e':(LEPTONS[i]+'+',)}[role]
    components={k:{i:[(p,1)] for i,p in enumerate(names)} for k,names in components.items()}
    weak_index=list(m.groups).index(weak)
    bsm=set()
    for x,info in extra.items():
        if x in ('j','MET','gamma','l'):
            raise ValueError(f'Invalid signature assignment for {x}')
        slots=register(t,m,x,info,weak_index)
        bsm.update(slots)
        components.update(slots)
    t.configure(invisible,stable)
    for p in t.invisible-t.sm:
        if t.components[p]['color']!='singlet':
            raise ValueError('Colored particles cannot be marked invisible')
    if data is None:
        data=compile_model(m)
    t.factor_sources={
        'g_s': dict(kind='gauge', input_parameter='g_'+color),
        'g_2': dict(kind='gauge', input_parameter='g_'+weak),
        **{key: dict(kind='electroweak', gauge_inputs=['g_'+weak,'g_'+hyper])
           for key in ('e','g_Z','g_WWZ')},
    }
    sm_yukawas=0
    for term in data['operators']:
        slots=term['slots']
        new=[k for k in slots if k in bsm]
        if not new:
            sm_yukawas+=term['kind']=='yukawa'
            continue
        if term.get('parameter'):
            t.factor_sources[term['parameter']]=dict(kind='operator',slots=slots,
                tensor_id=term.get('tensor_id'),complex=bool(term.get('add_hc')))
        if term['kind']=='tadpole':
            raise ValueError('Unresolved singlet vacuum or Higgs mixing')
        for legs in rotated(m,data,term,weak_index,components,h):
            # A neutral Higgs insertion can induce a bilinear or a tadpole.
            residual=[p for p in legs if p!='h']
            if len(residual)<2 or (len(residual)==2 and residual[0]!=t.anti[residual[1]]):
                raise ValueError(f'Unresolved vacuum or mass mixing in {slots}')
            if len(legs)>=3:
                t.add(*legs,parameter=term.get("parameter"),complex_parameter=term.get("add_hc",False))
            if len(legs)==4 and 'h' in legs:
                triple=list(legs)
                triple.remove('h')
                t.add(*triple,parameter=term.get("parameter"),complex_parameter=term.get("add_hc",False),
                      factors=("vev",))
    if sm_yukawas!=27:
        raise ValueError('Require all three SM Yukawa matrices without flavour restrictions')
    return t
