from dataclasses import replace
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import sympy as sp

from qftgen import VectorTrees, Model
from qftgen.amplitude_cli import main
from qftgen.vector_trees import dot
from validation.amplitudes.models import model

ROOT = Path(__file__).resolve().parents[1]
NUMPY = importlib.util.find_spec('numpy')


class GaugeTrees(unittest.TestCase):
    def test_exact_scalar_ward(self):
        trees = VectorTrees(model('Abelian'),diagonal=True)
        a = trees.amplitude('H H~ > X X')
        self.assertEqual(a.vector_legs,(3,4))
        self.assertEqual([d.channel for d in a.diagrams],['contact','t','u'])
        # k3.E4 = -(k1+k2).E4 and 2 ki.k3 = t or u minus m^2.
        z = a.ward(3).subs({dot('3','E4'):-dot('1','E4')-dot('2','E4'),
                            dot('1','3'):a.diagrams[1].denominator/2,
                            dot('2','3'):a.diagrams[2].denominator/2})
        self.assertEqual(sp.cancel(z),0)
        broken = replace(a,diagrams=a.diagrams[1:])
        self.assertNotEqual(sp.cancel(broken.ward(3).subs({
            dot('1','3'):a.diagrams[1].denominator/2,
            dot('2','3'):a.diagrams[2].denominator/2})),0)
        with self.assertRaises(ValueError):
            a.ward(2)
        with self.assertRaises(ValueError):
            _ = a.squared

    def test_crossed_and_three_point(self):
        trees = VectorTrees(model('Abelian'),diagonal=True)
        self.assertEqual(len(trees.amplitude('X > H H~').diagrams),1)
        self.assertEqual(len(trees.amplitude('H > H X').diagrams),1)
        self.assertEqual(len(trees.amplitude('X > D D~').diagrams),1)
        self.assertEqual(trees.amplitude('X X > X X').total,0)
        self.assertEqual({d.channel for d in trees.amplitude('D X > D X').diagrams},{'s','u'})
        with self.assertRaises(ValueError):
            trees.amplitude('D D~ > S S')
        for basis in ('two','four'):
            a = trees.amplitude('D D~ > X X',basis=basis)
            self.assertFalse(any('E3' in s.name for s in a.ward(3).free_symbols))

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out,tex = Path(tmp)/'out.json',Path(tmp)/'out.tex'
            args = [str(ROOT/'examples/vector_scattering.yaml'),'-o',str(out)]
            main(args+['--list-particles'])
            self.assertEqual(json.loads(out.read_text())['vectors'],['G:0','G:1','G:2'])
            main(args+['--vectors','--diagonal','--process','N:0 N:1 > G:1 G:2',
                       '--spinor','both','--tex',str(tex),'--cache-dir',tmp])
            results = json.loads(out.read_text())['processes']
            self.assertEqual([a['vector_legs'] for a in results],[[3,4],[3,4]])
            self.assertIn(r'\varepsilon_3',tex.read_text())

    @unittest.skipUnless(NUMPY,'requires NumPy')
    def test_nonabelian_scalar(self):
        from validation.amplitudes.vector import states, momenta
        m = Model(dict(gauge_groups=[dict(name='G',group='SO',N=3)],
                       fields=[dict(name='P',type='real_scalar',representations={'G':'vector'})]))
        trees = VectorTrees(m,diagonal=True)
        a = trees.amplitude('P:0 P:1 > G:1 G:2')
        p = momenta(500.,0.3,100.,0.)
        self.assertEqual(len(a.diagrams),3)
        for i in a.vector_legs:
            self.assertLess(max(abs(states(a,trees.defaults,p,i))),1e-12)

    @unittest.skipUnless(NUMPY,'requires NumPy')
    def test_madgraph(self):
        from validation.amplitudes.vector import compare
        rows = json.loads((ROOT/'validation/amplitudes/vector_results.json').read_text())['points']
        self.assertEqual(len(rows),54)
        self.assertEqual(compare(rows),0)
