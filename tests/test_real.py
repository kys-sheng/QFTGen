import unittest
import sympy as s
from qftgen import Model,solve,algebra
from qftgen.groups import rep


def model(group,n,w,kind):
    return Model(dict(gauge_groups=[dict(name='G',group=group,N=n)],fields=[
        dict(name='F',type=kind,representations={'G':dict(dynkin=w)})]))


class Real(unittest.TestCase):
    def test_real(self):
        for n,w,d,cubic,quartic in [(2,[4],5,1,1),(2,[6],7,0,2),(4,[0,1,0],6,0,1)]:
            m=model('SU',n,w,'real_scalar')
            self.assertEqual(list(m.slots),['F'])
            g=m.slots['F'].blocks[0]
            self.assertTrue(all(a.rows==d and a.conjugate()==a and a.T==-a for a in g))
            for k,count in enumerate([1,cubic,quartic],2):
                self.assertEqual(len(solve(m,['F']*k)),count)
            self.assertEqual(len(solve(model('SU',n,w,'majorana'),['F','F'])),1)
        for w in ([1],[3]):
            with self.assertRaises(ValueError): model('SU',2,w,'real_scalar')

    def test_complex(self):
        for kind,n,w,d,c in [('SU',3,[2,1],15,s.Rational(32,3)),
                             ('Spin',10,[0,0,0,0,1],16,s.Rational(45,8))]:
            m=model(kind,n,w,'weyl')
            g=m.slots['F'].blocks[0]
            self.assertEqual(-sum((a*a for a in g),s.zeros(d)),c*s.eye(d))
            dual=[1,2] if n==3 else [0,0,0,1,0]
            self.assertEqual(tuple(a.conjugate() for a in g),
                             tuple(rep(dict(group=kind,N=n),dict(dynkin=dual))))
            adj=algebra(kind,n)[1]
            for i,a in enumerate(g):
                self.assertEqual(a.H,-a)
                for j in range(i):
                    rhs=sum((v*g[k] for (k,_),v in adj[i][:,j].todok().items()),s.zeros(d))
                    self.assertEqual((a*g[j]-g[j]*a-rhs).expand(),s.zeros(d))
            self.assertEqual(len(solve(m,['F','F'])),0)
        with self.assertRaisesRegex(ValueError,'Spin'):
            model('SO',10,w,'weyl')

    def test_limit(self):
        g=dict(group='SU',N=2)
        r=dict(dynkin=[256])
        self.assertEqual(rep(g,r,257)[0].rows,257)
        with self.assertRaises(ValueError): rep(g,r)

    def test_spin_yukawa(self):
        from pathlib import Path
        m=Model.load(Path(__file__).resolve().parents[1]/'examples/spin10.yaml')
        self.assertEqual(len(solve(m,['F','F','H'])),1)
