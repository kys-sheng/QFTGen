import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import sympy as sp

from qftgen import FermionTrees
from qftgen.amplitude_cli import main
from qftgen.fermion_trees import op
from validation.amplitudes.models import model

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT/'examples/spin_scattering.yaml'


class SpinTrees(unittest.TestCase):
    def test_weyl_conjugate(self):
        trees = FermionTrees(model('Chiral'))
        y,z = sp.symbols('yukawa_1 im_yukawa_1',real=True)
        for label,proj,col,c in [('B','PL','x',-y-sp.I*z),('B~','PR','y',-y+sp.I*z)]:
            p = label+' > F F'
            a = trees.amplitude(p)
            self.assertEqual(a.symmetry_factor,sp.S.Half)
            self.assertEqual(a.total,c*op('w2T')*op('C')*op(proj)*op('w3'))
            b = trees.amplitude(p,basis='two')
            expected = (1 if col=='x' else -1)*c*op(col+'2T')*op('eps')*op(col+'3')
            self.assertEqual(sp.expand(b.total-expected),0)

    def test_dirac_crossing(self):
        t = FermionTrees(model('Abelian'),diagonal=True)
        self.assertEqual(t.amplitude('D D > S S').total,0)
        self.assertEqual(t.amplitude('D > D S').total,t.amplitude('D~ > D~ S').total)
        a = t.amplitude('D S > D S')
        self.assertEqual({d.channel:d.mediator for d in a.diagrams},
                         {'s':'D~','t':'S','u':'D~'})
        with self.assertRaises(ValueError):
            _ = a.squared
        for p in ['S S > S S','D > S S','D > D','D D~ > X X']:
            with self.assertRaises(ValueError):
                t.amplitude(p)

    def test_identical_exchange(self):
        t = FermionTrees(model('Orthogonal'),diagonal=True)
        a = t.amplitude('N:0 N:0 > N:0 N:0')
        self.assertEqual([d.channel for d in a.diagrams],['s','t','u'])
        _,x,y = a.diagrams
        swap = {op('w3'):op('w4'),op('w4'):op('w3')}
        self.assertEqual(sp.expand((x.value*x.denominator).xreplace(swap)+y.value*y.denominator),0)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out,tex = Path(tmp)/'out.json',Path(tmp)/'out.tex'
            main([str(EXAMPLE),'--list-particles','-o',str(out)])
            self.assertEqual(json.loads(out.read_text())['fermions'],['D','D~'])
            for basis,status in [('four','miss'),('both','miss'),('both','hit')]:
                main([str(EXAMPLE),'--process','D D~ > S S','--diagonal','--cache-dir',tmp,
                      '--spinor',basis,'-o',str(out),'--tex',str(tex)])
                data = json.loads(out.read_text())
                self.assertEqual(data['cache'],status)
            self.assertEqual([r['spinor_basis'] for r in data['processes']],['four','two'])
            self.assertIn(r'\bar\sigma',tex.read_text())
            self.assertIn(r'\gamma',tex.read_text())

    @unittest.skipUnless(importlib.util.find_spec('numpy'),'requires NumPy')
    def test_madgraph_regression(self):
        from validation.amplitudes.fermion import compare
        rows = json.loads((ROOT/'validation/amplitudes/fermion_results.json').read_text())['points']
        self.assertEqual(len(rows),69)
        self.assertEqual(compare(rows),0)
