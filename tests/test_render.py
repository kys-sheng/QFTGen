import unittest
from qftgen import Model,compile_model,latex

class Render(unittest.TestCase):
    def test_compact(self):
        m=Model(dict(gauge_groups=[dict(name='W',group='SU',N=2),dict(name='G',group='SO',N=3)],
                     fields=[dict(name='Phi',type='complex_scalar',representations=dict(W='fundamental',G='vector'))]))
        data=compile_model(m)
        tex=latex(m,data)
        self.assertIn(r'\Phi',tex)
        self.assertIn(r'\lambda_{1}',tex)
        self.assertIn(r'\epsilon_{a_1 a_2}',tex)
        self.assertNotIn('Component tables',tex)
        self.assertIn('Component tables',latex(m,data,components=True))
        term=next(t for t in data['operators'] if len(t['slots'])==4)
        term['tensor']=term['tensor'][1:]
        self.assertIn('nonzero entries',latex(m,data))
