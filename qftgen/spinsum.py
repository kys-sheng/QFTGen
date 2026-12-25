"""Exact external-state sums in a physical centre-of-mass frame (+---)."""
from collections import defaultdict
from itertools import product, combinations_with_replacement
import sympy as sp

from .amplitude import S,T,U

I = sp.I
ID = sp.eye(4)
LEFT = ID[:2,:]
RIGHT = ID[2:,:]
PAULI = (sp.Matrix([[0,1],[1,0]]),sp.Matrix([[0,-I],[I,0]]),sp.diag(1,-1))
G0 = LEFT.T*RIGHT+RIGHT.T*LEFT
G = (G0,)+tuple(LEFT.T*m*RIGHT-RIGHT.T*m*LEFT for m in PAULI)
C = I*G[2]*G0
METRIC = (1,-1,-1,-1)
P,Q,R = sp.symbols('_P _Q _R',real=True)
ENERGY = sp.symbols('_e1:5',real=True)


def slash(p):
    return sum((c*x*g for c,x,g in zip(METRIC,p,G)),sp.zeros(4))


def frame(amp):
    """Use z for the beam and xz for the final plane. R is longitudinal."""
    m = amp.masses
    a,b,c,d = ENERGY
    if len(m)==3:
        if not m[0]:
            raise ValueError('A massless parent has no two-body rest frame')
        momenta = [(a,0,0,0),(b,0,0,P),(c,0,0,-P)]
        e = (m[0],(m[0]**2+m[1]**2-m[2]**2)/(2*m[0]))
        energy = (*e,m[0]-e[1])
    else:
        momenta = [(a,0,0,P),(b,0,0,-P),(c,Q,0,R),(d,-Q,0,-R)]
        energy = tuple((S+m[i]**2-m[i^1]**2)/(2*sp.sqrt(S)) for i in range(4))
    return momenta,dict(zip(ENERGY,energy))


def reduce_frame(expr,amp,energy):
    """Remove azimuth and beam sign before replacing energies. Eliminate u."""
    m = amp.masses
    a,b,c,d = ENERGY
    p2 = (a*a-m[0]**2 if len(m)==4 else b*b-m[1]**2)
    pr = a*c+(T-m[0]**2-m[2]**2)/2
    r2 = pr**2/p2
    q2 = c*c-m[2]**2-r2
    terms = []
    for (p,q,r),coeff in sp.Poly(expr,P,Q,R,domain='EX').terms():
        if q%2 or (p+r)%2:
            raise ValueError('Uncontracted angular dependence in spin sum')
        common = min(p,r)
        terms.append(coeff*pr**common*p2**((p-common)//2)*r2**((r-common)//2)*q2**(q//2))
    answer = sp.Add(*terms).xreplace(energy)
    return sp.factor_terms(sp.cancel(sp.together(answer)))


def polarizations(amp):
    choices = []
    for i in getattr(amp,'vector_legs',()):
        # Both opposite legs can use the same real linear polarization basis.
        x = (0,1,0,0)
        if len(amp.masses)==4 and i>2:
            e = ENERGY[i-1]
            x = (0,R/e,0,-Q/e)
        choices.append(((f'E{i}',x),(f'E{i}',(0,0,1,0))))
    for state in product(*choices):
        yield dict(state)


def matrices(vectors):
    env = dict(Id4=ID,C=C,eps=C[:2,:2],PL=LEFT.T*LEFT,PR=RIGHT.T*RIGHT)
    for name,p in vectors.items():
        key = name.removeprefix('k')
        g = slash(p)
        env['gamma'+key] = g
        env['sigma'+key] = g[:2,2:]
        env['barsigma'+key] = g[2:,:2]
    return env


def tensor(expr,legs,vectors):
    """Open each chain at its external spin indices in a common leg order."""
    dots = {}
    for symbol in expr.free_symbols:
        if symbol.name.startswith(('k','E')) and 'dot' in symbol.name:
            a,b = symbol.name.split('dot')
            dots[symbol] = sum(x*y*z for x,y,z in zip(vectors[a],vectors[b],METRIC))
    expr = expr.xreplace(dots)
    if expr==0:
        return {}
    if not legs:
        return {():expr}
    env = matrices(vectors)
    result = defaultdict(int)
    projections = dict(w=ID,x=LEFT,y=RIGHT)
    for term in sp.Add.make_args(sp.expand_mul(expr)):
        coeff,ops = term.args_cnc()
        scalar = sp.Mul(*coeff)
        if scalar==0:
            continue
        names = [x.name for x in ops]
        summed = any(x.endswith('Up') for x in names)
        for mu in range(4 if summed else 1):
            if summed:
                for suffix,sign in [('Up',1),('Down',METRIC[mu])]:
                    g = sign*G[mu]
                    env['gamma'+suffix] = g
                    env['sigma'+suffix] = g[:2,2:]
                    env['barsigma'+suffix] = g[2:,:2]
            pairs = []
            for name in names:
                if name.endswith('T'):
                    first = int(name[1])
                    mat = projections[name[0]].T
                elif name[0] in projections:
                    second = int(name[1])
                    mat = mat*projections[name[0]]
                    pairs.append([(first,second,i,j,x) for (i,j),x in mat.todok().items()])
                else:
                    mat = mat*env[name]
            for assignment in product(*pairs):
                indices = {}
                value = scalar
                for a,b,i,j,x in assignment:
                    indices[a],indices[b] = i,j
                    value *= x
                result[tuple(indices[i] for i in legs)] += value
    return {i:x for i,x in result.items() if x!=0}


def contract(tensor,densities):
    # Apply sum_s w_i(s) w_j(s)* along each external axis. Closing with
    # the conjugate tensor computes the spin traces even for crossed pairs.
    for axis,density in enumerate(densities):
        out = defaultdict(int)
        for index,value in tensor.items():
            for j in range(4):
                x = density[index[axis],j]
                if x:
                    out[index[:axis]+(j,)+index[axis+1:]] += value*x
        tensor = out
    return tensor


def spin_sums(amp):
    if not amp.diagrams:
        return ()
    p,energy = frame(amp)
    n = len(amp.incoming)
    legs = amp.fermion_legs
    density = [(slash(p[i-1])+(1 if i<=n else -1)*amp.masses[i-1]*ID)*G0 for i in legs]
    vectors = {f'k{i}':tuple(x if i<=n else -x for x in q) for i,q in enumerate(p,1)}
    nums = [sp.cancel(d.denominator*d.value) if not legs else d.denominator*d.value
            for d in amp.diagrams]
    pairs = list(combinations_with_replacement(range(len(nums)),2))
    sums = defaultdict(int)
    for pol in polarizations(amp):
        raw = [tensor(num,legs,{**vectors,**pol}) for num in nums]
        closed = [contract(x,density) for x in raw]
        for i,j in pairs:
            z = sum(closed[i].get(k,0)*sp.conjugate(x) for k,x in raw[j].items())
            sums[i,j] += z if i==j else z+sp.conjugate(z)
    u = sum(x*x for x in amp.masses)-S-T
    den = [d.denominator.subs(U,u) for d in amp.diagrams]
    return tuple((i+1,j+1,reduce_frame(sums[i,j],amp,energy)/(den[i]*den[j])) for i,j in pairs)
