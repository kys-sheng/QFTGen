from itertools import combinations
from pathlib import Path
import unittest
import sympy as s
from qftgen import Model,solve,algebra,compile_model
from qftgen.groups import rep
from qftgen.higher import number

ROOT=Path(__file__).resolve().parents[1]

class Higher(unittest.TestCase):
    def test_exact_input(self):
        data=[[[0,"1/sqrt(2)"],["-1/sqrt(2)",0]],
              [[0,"I/sqrt(2)"],[[0,"sqrt(2)/2"],0]],
              [["I/sqrt(2)",0],[0,"-I/sqrt(2)"]]]
        self.assertEqual(list(algebra("SU",2)[0]),rep(dict(group="SU",N=2),dict(matrices=data)))
        for text in ["sqrt(-1)","1/0","__import__('os')","x","2**100","sqrt(2,3)"]:
            with self.assertRaises(ValueError): number(text)

    def test_weights(self):
        # C2 values in trace-one fundamental normalization.
        for labels,d,c in [([3],4,s.Rational(15,2)),([4],5,12),([2,0],6,s.Rational(20,3)),
                            ([0,2],6,s.Rational(20,3)),([3,0],10,12),
                            ([0,1,0,0],10,s.Rational(36,5)),([2,0,0,0],15,s.Rational(56,5))]:
            n=len(labels)+1
            g=rep(dict(group='SU',N=n),dict(dynkin=labels))
            adj=algebra('SU',n)[1]
            self.assertTrue(all(a.shape==(d,d) and a.H==-a for a in g))
            self.assertEqual(-sum((a*a for a in g),s.zeros(d)),c*s.eye(d))
            for i,j in combinations(range(len(g)),2):
                rhs=sum((v*g[k] for (k,_),v in adj[i][:,j].todok().items()),s.zeros(d))
                self.assertEqual(g[i]*g[j]-g[j]*g[i],rhs)

    def test_labels(self):
        for labels in ([1],[-1,0],[1,1.0],[2,2,1],[True,0]):
            with self.assertRaises(ValueError):rep(dict(group='SU',N=3),dict(dynkin=labels))

    def test_portals(self):
        # Q, u.Rc and d.Rc have the sign conventions of examples/sm1.yaml.
        for k,fields in [('Theta1',['H','H','H*','Theta1*']),
                         ('Theta3',['H','H','H','Theta3*']),
                         ('Omega1',['u.Rc','d.Rc','Omega1']),
                         ('Omega2',['d.Rc','d.Rc','Omega2']),
                         ('Omega4',['u.Rc','u.Rc','Omega4']),
                         ('Upsilon',['Q','Q','Upsilon*'])]:
            spec=Model.load(ROOT/'examples/sm1.yaml').spec
            f=Model.load(ROOT/'dictionary32'/(k+'.yaml')).spec['fields'][0]
            spec['fields'].append(f)
            self.assertEqual(len(solve(Model(spec),fields)),1,k)
            if 'color' in f['representations'] and f['representations']['color']['dynkin']==[2,0]:
                f['representations']['color']['dynkin']=[0,2]
                self.assertFalse(solve(Model(spec),fields),k)

    def test_su5(self):
        m=Model(dict(gauge_groups=[dict(name='G',group='SU',N=5)],fields=[
            dict(name='T',type='weyl',representations={'G':dict(dynkin=[0,1,0,0])}),
            dict(name='H',type='complex_scalar',representations={'G':'fundamental'})]))
        self.assertEqual(len(solve(m,['T','T','H'])),1)

    def test_factorization(self):
        spec=Model.load(ROOT/'examples/product.yaml').spec
        from qftgen.factors import factorized
        m=Model(spec)
        names=['H','H','H*','H*']
        x=factorized([m.slots[k] for k in names],names,False,500)
        # Sym^2(2,4) = (3,10) + (1,5) + (1,1)
        self.assertEqual(len(x),3)
        from qftgen.invariants import _solve
        direct=_solve([m.slots[k] for k in names],names,False,500)
        self.assertEqual(len(direct),3)
        keys=set().union(*x,*direct)
        self.assertEqual(s.Matrix([[t.get(k,0) for t in x+direct] for k in keys]).rank(),3)
