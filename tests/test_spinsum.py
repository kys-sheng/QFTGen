import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import sympy as sp

from qftgen import FermionTrees,VectorTrees
from qftgen.amplitude import S,T,U
from qftgen.amplitude_cli import main
from validation.amplitudes.models import model

ROOT = Path(__file__).resolve().parents[1]
M,H,Y,Z,G = sp.symbols('Mmass_1 Mmass2_2 yukawa_1 im_yukawa_1 g_X',real=True)


class Sums(unittest.TestCase):
    def test_decay(self):
        trees = FermionTrees(model('Abelian'),diagonal=True)
        for basis in ('two','four'):
            amp = trees.amplitude('S > D D~',basis=basis)
            self.assertEqual(amp.initial_average,1)
            self.assertEqual(sp.expand(amp.averaged-2*((H**2-4*M**2)*Y**2+H**2*Z**2)),0)
        self.assertEqual(trees.amplitude('D D > S S').averaged,0)

    def test_massless_qed_and_crossing(self):
        trees = VectorTrees(model('Abelian'),diagonal=True)
        u = -S-T
        for proc,expected in [('D D~ > X X',2*G**4*(T/u+u/T)),
                              ('D X > D X',-2*G**4*(S/u+u/S))]:
            amp = trees.amplitude(proc)
            self.assertEqual(amp.initial_average,sp.Rational(1,4))
            self.assertEqual(sp.cancel(amp.averaged.subs(M,0)-expected),0)
            self.assertFalse(amp.averaged.has(U))
            self.assertEqual(len(list(amp.interference())),1)
        self.assertEqual(trees.amplitude('D D~ > X X').symmetry_factor,sp.S.Half)
        with self.assertRaisesRegex(ValueError,'massless parent'):
            _ = trees.amplitude('X > D D~').squared

    def test_identical_crossed_traces(self):
        trees = FermionTrees(model('Orthogonal'),diagonal=True)
        a = trees.amplitude('N:0 N:0 > N:0 N:0')
        self.assertEqual(len(a.contributions),6)
        self.assertEqual(len(list(a.interference())),3)
        self.assertEqual(sp.cancel(a.squared-a.squared.subs(T,4*M**2-S-T)),0)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out,tex = Path(tmp)/'out.json',Path(tmp)/'out.tex'
            main([str(ROOT/'examples/spin_scattering.yaml'),'--process','S > D D~',
                  '--diagonal','--squared','--spinor','both','--tex',str(tex),
                  '--no-cache','-o',str(out)])
            a,b = json.loads(out.read_text())['processes']
            self.assertEqual(a['averaged'],b['squared'])
            self.assertEqual(a['diagrams'][0]['squared'],a['squared'])
            self.assertEqual(a['initial_average'],'1')
            self.assertIn('initial average',tex.read_text())

    @unittest.skipUnless(importlib.util.find_spec('numpy'),'requires NumPy')
    def test_standalone_results(self):
        from validation.amplitudes.spinsum import validate
        rows = validate()
        self.assertEqual(len(rows),123)
        self.assertTrue(all(r['passed'] for r in rows))
