"""Independent tree-level amplitudes. Metric +---, all momenta physical."""
from itertools import product
from math import sqrt
import numpy as np

I2 = np.eye(2)
Z = np.zeros((2,2))
PAULI = (np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1]))
G0 = np.diag([1,1,-1,-1])
G = [np.block([[Z,sigma],[-sigma,Z]]) for sigma in PAULI]
G5 = 1j*G0@G[0]@G[1]@G[2]
I4 = np.eye(4)


def slash(p):
    return p[0]*G0 - sum(x*g for x,g in zip(p[1:],G))


def dot(p,q):
    return p[0]*q[0] - p[1:]@q[1:]


def sq(p):
    return dot(p,p)


def momenta(energy, cosine, mi, mf):
    e = energy/2
    k = sqrt(e*e-mi*mi)
    l = sqrt(e*e-mf*mf)
    x,z = l*sqrt(1-cosine*cosine), l*cosine
    return np.array([[e,0,0,k],[e,0,0,-k],[e,x,0,z],[e,-x,0,-z]])


def polarizations(p):
    return (np.array([0.,0.,1.,0.]),np.array([0.,p[3],0.,-p[1]])/p[0])


def spinors(p,m):
    r = sqrt(p[0]+m)
    return (np.vstack([r*I2, sum(x*sigma for x,sigma in zip(p[1:],PAULI))/r])).T


def bar(u):
    return u.conj()@G0


def anti(u):
    return 1j*G[1]@u.conj()


def current(p,q,a,b):
    return dot(a,b)*(p-q)+2*dot(q,a)*b-2*dot(p,b)*a


def yang_mills(p,pol):
    # Fixed SO(3) components 11 -> 22, with the squared structure constant
    # factored out. The s channel vanishes.
    a,b,c,d = pol
    i,j,k,l = p[0],p[1],-p[2],-p[3]
    contact = 2*dot(a,b)*dot(c,d)-dot(a,c)*dot(b,d)-dot(a,d)*dot(b,c)
    t = dot(current(i,k,a,c),current(j,l,b,d))/sq(i+k)
    u = dot(current(i,l,a,d),current(j,k,b,c))/sq(i+l)
    return contact+t+u


def scalar_qed(p,pol):
    i,j,k,l = p
    a,b = pol
    return (2*dot(a,b) + dot(2*i-k,a)*dot(2*j-l,b)/(sq(i-k)-sq(i))
            + dot(2*i-l,b)*dot(2*j-k,a)/(sq(i-l)-sq(i)))


def squared(channel,p,c):
    """Average initial spins and include 1/2! for every identical final pair."""
    i,j,k,l = p
    s,t,u = sq(i+j),sq(i-k),sq(i-l)
    m,h = c['fermion'], c['scalar']
    g,y,b = c['g'], c['y'], c['imag']
    mu = c['cubic']
    Y = y*I4 - 1j*b*G5
    def prop(q):
        return (slash(q)+m*I4)/(sq(q)-m*m)

    if channel=='SS_SS':
        return (c['quartic']+mu**2*sum(1/(x-h*h) for x in (s,t,u)))**2/2
    if channel=='HH_SS':
        r, a = c['charged'], c['portal']
        return (c['mixed']+a*mu/(s-h*h)+a*a*(1/(t-r*r)+1/(u-r*r)))**2/2
    if channel=='HH_VV':
        return (3*g)**4*sum(scalar_qed(p,pol)**2 for pol in
                            product(polarizations(k),polarizations(l)))/2
    if channel=='VV_WW':
        return (g/sqrt(2))**4*sum(yang_mills(p,pol)**2 for pol in
                                   product(*map(polarizations,p)))/8
    total = 0.
    for a,d in product(spinors(i,m),spinors(j,m)):
        initial = bar(anti(d))
        if channel in ('DD_SS','NN_SS'):
            op = Y@(prop(i-k)+prop(i-l))@Y + Y*mu/(s-h*h)
            total += abs(initial@op@a)**2
        elif channel in ('DD_VV','NN_VV'):
            charge = g if channel=='DD_VV' else g/sqrt(2)
            for x,z in product(polarizations(k),polarizations(l)):
                op = slash(z)@prop(i-k)@slash(x) + slash(x)@prop(i-l)@slash(z)
                total += charge**4*abs(initial@op@a)**2
        elif channel=='NN_NN':
            for e,f in product(spinors(k,m),spinors(l,m)):
                # One scalar in all three channels. Antisymmetrize final legs.
                mt = (bar(e)@Y@a)*(bar(f)@Y@d)/(t-h*h)
                mu_ex = (bar(f)@Y@a)*(bar(e)@Y@d)/(u-h*h)
                ms = (initial@Y@a)*(bar(e)@Y@anti(f))/(s-h*h)
                total += abs(mt-mu_ex+ms)**2
        else:
            raise ValueError(channel)
    return float(total/8)
