from itertools import combinations
import unittest
import sympy as s
from qftgen import Model,solve,algebra
from qftgen.weights import dimension
from qftgen.groups import rep


def field(kind,n,w):
    return Model(dict(gauge_groups=[dict(name='G',group=kind,N=n)],
                      fields=[dict(name='X',type='real_scalar',representations={'G':dict(dynkin=w)})]))


class HighestWeight(unittest.TestCase):
    def test_classical(self):
        for kind,n,w,d,c in [('SU',3,[2,2],27,16),('SU',4,[0,2,0],20,12),
                             ('SO',5,[2,0],14,5),('Spin',5,[0,1],4,s.Rational(5,4)),
                             ('USp',4,[1,1],16,s.Rational(15,2)),
                             ('Spin',8,[0,0,1,0],8,s.Rational(7,2))]:
            with self.subTest(group=kind,n=n,w=w):
                g=rep(dict(group=kind,N=n),dict(dynkin=w))
                self.assertTrue(all(a.rows==d and a.H==-a for a in g))
                self.assertEqual(-sum((a*a for a in g),s.zeros(d)),c*s.eye(d))
                adj=algebra(kind,n)[1]
                for i,j in combinations(range(len(g)),2):
                    rhs=sum((v*g[k] for (k,_),v in adj[i][:,j].todok().items()),s.zeros(d))
                    self.assertEqual((g[i]*g[j]-g[j]*g[i]-rhs).expand(),s.zeros(d))

    def test_real_weights(self):
        for kind,n,w in [('SU',3,[2,2]),('SU',4,[0,2,0]),('Spin',8,[0,0,0,1]),('USp',4,[0,1])]:
            m=field(kind,n,w)
            self.assertTrue(all(a.T==-a for a in m.slots['X'].blocks[0]))
        self.assertEqual([len(solve(m,['X']*k)) for k in (2,3,4)],[1,0,1])
        for kind,n,w in [('USp',4,[1,1]),('SU',3,[3,1]),('Spin',5,[0,1]),('SO',8,[0,0,0,1])]:
            with self.assertRaises(ValueError): field(kind,n,w)

    def test_gut_dimensions(self):
        for w,d in [([0,0,1,0,0],120),([0,0,0,0,2],126),([0,0,0,1,1],210),
                    ([1,0,0,1,0],144),([2,0,0,0,0],54)]:
            self.assertEqual(dimension('Spin',10,w),d)
        with self.assertRaisesRegex(ValueError,'representation'):
            rep(dict(group='Spin',N=10),dict(dynkin=[0,2,0,0,0]))
