"""Small unbroken models with isolated elastic and annihilation channels."""
from qftgen import Model, compile_model, export_ufo


def model(name):
    fields = [dict(name='S', type='real_scalar')]
    if name == 'Abelian':
        group = dict(name='X', group='U1')
        fields.extend([dict(name='D', type='dirac', representations={'X':1}),
                       dict(name='H', type='complex_scalar', representations={'X':3})])
    elif name == 'Chiral':
        group = dict(name='X', group='U1')
        fields = [dict(name='F',type='weyl',representations={'X':1}),
                  dict(name='B',type='complex_scalar',representations={'X':-2})]
    elif name == 'Orthogonal':
        group = dict(name='G', group='SO', N=3)
        fields.append(dict(name='N', type='majorana', representations={'G':'vector'}))
    else:
        raise ValueError(name)
    return Model(dict(gauge_groups=[group], fields=fields))

def build(name, path):
    m = model(name)
    return export_ufo(m, compile_model(m), path, diagonal=True)


def processes(name, info):
    slots = info['slot_map']
    v = [k for k,p in info['particles'].items() if p['spin']==3]
    s = slots['S[0]']
    if name=='Abelian':
        d,db,h,hb = [slots[k] for k in ('D.L[0]','D.Rc[0]','H[0]','H*[0]')]
        return {'DD_SS':(d,db,s,s), 'DD_VV':(d,db,v[0],v[0]),
                'HH_SS':(h,hb,s,s), 'HH_VV':(h,hb,v[0],v[0])}
    n = slots['N[0]']
    return {'NN_SS':(n,n,s,s), 'NN_NN':(n,n,n,n), 'NN_VV':(n,n,v[0],v[0]),
            'VV_WW':(v[0],v[0],v[1],v[1]), 'SS_SS':(s,s,s,s)}


def parameters(name,c):
    if name=='Chiral':
        return dict(g_X=c['g'], Mmass2_1=c['scalar'], quartic_1=c['quartic'],
                    yukawa_1=c['y'], im_yukawa_1=c['imag'])
    shared = dict(Mmass_1=c['fermion'], yukawa_1=c['y'], im_yukawa_1=c['imag'])
    if name=='Abelian':
        return dict(**shared,g_X=c['g'], Mmass2_1=c['charged'], Mmass2_2=c['scalar'],
                    cubic_1=c['portal'], cubic_2=c['cubic'], quartic_1=0.15,
                    quartic_2=c['mixed'],quartic_3=c['quartic'])
    return dict(**shared,g_G=c['g'], Mmass2_1=c['scalar'],
                cubic_1=c['cubic'], quartic_1=c['quartic'])
