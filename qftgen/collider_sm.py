"""Project compatible QFTGen scalar extensions onto a fixed physical SM."""
from fractions import Fraction
from math import prod
from .collider import standard_model, UP, DOWN, LEPTONS, NU
from .compiler import compile_model
from .compact import entries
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
    scalars={}
    higgs=[]
    for f in spec['fields']:
        c,w=representation(f,color),representation(f,weak)
        y=Fraction(representation(f,hyper))
        n=f.get('generations',1)
        names=[f['name']+(f'[{i+1}]' if n>1 else '') for i in range(n)]
        if f['type']=='weyl' and (c,w,y,f.get('chirality','L')) in ROLES:
            role=ROLES[c,w,y,f.get('chirality','L')]
            roles[role].extend(names)
        elif (c,w,y,f['type'])==('singlet','fundamental',Fraction(1,2),'complex_scalar'):
            higgs.extend(names)
        elif w=='singlet' and f['type'] in ('real_scalar','complex_scalar') and c in (
                'singlet','fundamental','anti','adjoint'):
            for x in names:
                scalars[x]=(c,y,f['type'])
        else:
            raise ValueError(f"Unsupported field {f['name']}. Require SM plus weak-singlet scalars")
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
    for x,(c,y,kind) in scalars.items():
        if x in ('j','MET','gamma','l') or (c!='singlet' and x in invisible):
            raise ValueError(f'Invalid signature assignment for {x}')
        anti=x+'~' if kind=='complex_scalar' else x
        t.particle(x,anti,y)
        components[x]=(x,)
        if anti!=x:
            components[x+'*']=(anti,)
        # From |D S|^2, T3=0. Seagulls include the mixed gauge terms.
        gauge=(['g'] if c!='singlet' else [])+(['a','Z'] if y else [])
        for i,v in enumerate(gauge):
            t.add(v,x,anti)
            for w in gauge[i:]:
                t.add(v,w,x,anti)
    t.configure(invisible,stable)
    for p in t.invisible-t.sm:
        if scalars[t.base[p]][0]!='singlet':
            raise ValueError('Colored particles cannot be marked invisible')
    if data is None:
        data=compile_model(m)
    weak_index=list(m.groups).index(weak)
    def component(k,i):
        stride=prod(m.slots[k].dims[weak_index+1:])
        return (i//stride)%m.slots[k].dims[weak_index]
    sm_yukawas=0
    for term in data['operators']:
        slots=term['slots']
        new=[k for k in slots if k.rstrip('*') in scalars]
        if not new:
            sm_yukawas+=term['kind']=='yukawa'
            continue
        if term['kind']=='tadpole' or (len(new)==1 and term['kind']=='cubic'):
            raise ValueError('Unresolved singlet vacuum or Higgs mixing')
        if term['kind']=='mass2':
            if len(new)!=2 or components[new[0]][0]!=t.anti[components[new[1]][0]]:
                raise ValueError('Unresolved scalar mass mixing')
            continue
        for indices,value in entries(m,data,term):
            legs=[]
            for k,i in zip(slots,indices):
                j=component(k,i)
                if k in (h,h+'*'):
                    if j!=1:
                        break
                    legs.append('h')
                else:
                    legs.append(components[k][j])
            else:
                t.add(*legs)
                if legs.count('h')==2:
                    legs.remove('h')
                    t.add(*legs)
    if sm_yukawas!=27:
        raise ValueError('Require all three SM Yukawa matrices without flavour restrictions')
    return t
