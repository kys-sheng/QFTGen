import json
from pathlib import Path
import unittest

from qftgen import Model
from qftgen.collider import catalogue, decay_table, production
from qftgen.collider_sm import project

ROOT=Path(__file__).resolve().parents[1]
EXAMPLE=ROOT/'examples/sm_multiplets.yaml'


def extension(*fields):
    spec=Model.load(EXAMPLE).spec
    spec['fields']=spec['fields'][:6]+list(fields)
    return spec


class Multiplets(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t=project(Model.load(EXAMPLE).spec)

    def test_charges(self):
        t=self.t
        self.assertEqual(len(t.components),10)
        self.assertEqual(t.anti['N:0'],'N:0')
        self.assertEqual(t.anti['D:0'],'D:0~')
        self.assertEqual(t.anti['T:+1'],'T:-1')
        self.assertNotIn(('N:0','N:0','Z'),t.vertices)
        self.assertIn(('D:0','D:0~','Z'),t.vertices)
        self.assertTrue(all(not sum(t.charge[p] for p in v) for v in t.vertices))
        self.assertFalse(any(x in t.components for x in decay_table(t)))
        with self.assertRaisesRegex(ValueError,'neutral'):
            t.configure(['D:-1'])

    def test_madgraph_graph_fixture(self):
        report=json.loads((ROOT/'validation/collider_results.json').read_text())
        self.assertEqual(report['total'],3630)
        self.assertEqual(report['mismatches'],[])
        observed={' '.join(ab)+' > '+' '.join(xy) for ab,xy in production(self.t,5)
                  if len(xy)==2 and all(x in self.t.components for x in xy)}
        self.assertEqual(observed,set(report['allowed']))

    def test_real_quintet(self):
        t=project(extension(dict(name='P',type='real_scalar',charges={'parity':1},
                                 representations={'weak':{'dynkin':[4]}})))
        self.assertEqual(set(t.components),{'P:'+s for s in ('+2','+1','0','-1','-2')})
        self.assertIn(('P:+2','P:-2','h'),t.vertices)
        self.assertIn(('P:-2','P:0','W+','W+'),t.vertices)
        self.assertIn(('P:+1','P:-2','W+'),t.vertices)
        self.assertNotIn(('P:0','P:0','Z'),t.vertices)

    def test_doublet(self):
        doublet=dict(name='E',type='complex_scalar',charges={'number':1},
                     representations={'weak':'fundamental','hyper':'1/2'})
        t=project(extension(doublet),invisible=['E:0'])
        self.assertIn('E:0~',t.invisible)
        self.assertIn(('E:+1~','E:0','W+'),t.vertices)
        self.assertIn(('E:+1~','E:0','W+','a'),t.vertices)
        doublet['charges']={'parity':1}
        with self.assertRaisesRegex(ValueError,'mixing'):
            project(extension(doublet))

    def test_fractional_doublet(self):
        t=project(Model.load(ROOT/'examples/sm_doublet_lq.yaml').spec)
        self.assertEqual(t.components['R:+5/3~']['color'],'anti')
        self.assertEqual(t.components['R:+2/3']['charge'],'2/3')
        table=decay_table(t)
        self.assertIn(('e+','u'),table['R:+5/3'])
        self.assertIn(('d','e+'),table['R:+2/3'])
        self.assertIn(('u','ve~'),table['R:+2/3'])
        self.assertNotIn(('u','ve~'),table['R:+5/3'])

    def test_decays_keep_dirac_flow(self):
        spec=extension(dict(name='D',type='dirac',charges={'number':1}),
                       dict(name='S',type='complex_scalar',charges={'number':1},
                            representations={'hyper':1}))
        t=project(spec,invisible=['D'])
        table=decay_table(t)
        self.assertIn(('D','e+'),table['S'])
        self.assertNotIn(('D~','e+'),table['S'])
        self.assertIn(('D~','e-'),table['S~'])
        self.assertIn('l+ + l- + MET',catalogue(t,depth=1)['signatures'])

    def test_reject_mixing(self):
        with self.assertRaisesRegex(ValueError,'mixing'):
            project(extension(dict(name='N',type='majorana')))
        with self.assertRaisesRegex(ValueError,'vector-like'):
            project(extension(dict(name='F',type='dirac',representations={'hyper':2},
                                   right_representations={'hyper':3})))
