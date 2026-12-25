import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import sympy as sp

from qftgen import Model, ScalarTrees, compile_model
from qftgen.amplitude import S,T,U
from qftgen.amplitude_cli import main
from qftgen.dataset import generate

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT/'examples/scattering.yaml'


class ScalarTests(unittest.TestCase):
    def setUp(self):
        self.model = Model.load(EXAMPLE)
        self.engine = ScalarTrees(self.model,diagonal=True)

    def test_singlet(self):
        e = ScalarTrees(Model(dict(fields=[dict(name='S',type='real_scalar')])),diagonal=True)
        a = e.amplitude('S S > S S')
        m,mu,lam = sp.symbols('Mmass2_1 cubic_1 quartic_1',real=True)
        self.assertEqual(sp.expand(a.total+lam+mu**2*sum(1/(x-m**2) for x in (S,T,U))),0)
        self.assertEqual(a.symmetry_factor,sp.S.Half)
        self.assertEqual([d.channel for d in a.diagrams],['contact','s','t','u'])

    def test_interference(self):
        a = self.engine.amplitude('H H~ > H H~')
        self.assertEqual(len(a.diagrams),5)
        diagonal = sum(d.value*d.value.conjugate() for d in a.diagrams)
        cross = list(a.interference())
        self.assertEqual(len(cross),10)
        self.assertEqual(sp.expand(a.squared-diagonal-sum(x for i,j,x in cross)),0)
        self.assertEqual(a.symmetry_factor,1)

    def test_complex_crossing(self):
        m = Model(dict(fields=[dict(name='X',type='complex_scalar')]))
        e = ScalarTrees(m,diagonal=True)
        a,b = e.amplitude('X > X~ X~'),e.amplitude('X~ > X X')
        self.assertEqual(a.total.conjugate(),b.total)
        self.assertNotEqual(a.total,b.total)
        self.assertEqual(self.engine.amplitude('H H > S S').squared,0)
        self.assertEqual(self.engine.amplitude('S > H H*').total,-sp.Symbol('cubic_1',real=True))

    def test_processes(self):
        self.assertEqual(len(self.engine.processes()),8)
        with self.assertRaisesRegex(ValueError,'Too many'):
            self.engine.processes(2)
        with self.assertRaisesRegex(ValueError,'diagonal'):
            ScalarTrees(self.model)
        for process in ('H > S','X > H H','H H H > H H'):
            with self.assertRaises(ValueError):
                self.engine.amplitude(process)

    def test_components_and_factorization(self):
        m = Model(dict(gauge_groups=[dict(name='G',group='SO',N=3)],fields=[
            dict(name='A',type='real_scalar',representations={'G':'vector'})]))
        for fmt in ('expanded','factorized'):
            a = ScalarTrees(m,compile_model(m,tensor_format=fmt)).amplitude('A:0 A:0 > A:1 A:1')
            self.assertEqual([d.mediator for d in a.diagrams],[None,'G:0','G:0'])
            self.assertEqual(a.total.xreplace({T:U,U:T}),a.total)

    def test_sqlite_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            db = root/'models.sqlite'
            result = root/'result.json'
            tex = root/'sample.tex'
            generate(dict(families=[{k:v for k,v in self.model.spec.items() if k != "model"}],tensor_format='factorized'),db,1)
            original = db.read_bytes()
            main([str(db),'--model','1','--list-scalars','-o',str(result)])
            self.assertEqual(set(json.loads(result.read_text())['scalars']),{'X0','X1','X1~'})
            args = [str(db),'--model','1','--diagonal','--cache-dir',tmp,
                    '--process','X0 X0 > X0 X0','-o',str(result),'--tex',str(tex)]
            main(args)
            first = json.loads(result.read_text())
            self.assertEqual(first['cache'],'miss')
            self.assertIn('mathcal M',tex.read_text())
            with patch('qftgen.amplitude_cli.compute',side_effect=AssertionError):
                main(args)
            second = json.loads(result.read_text())
            self.assertEqual(second['cache'],'hit')
            self.assertEqual(first['processes'],second['processes'])
            main(args+['--squared'])
            self.assertEqual(json.loads(result.read_text())['cache'],'miss')
            self.assertEqual(original,db.read_bytes())

    def test_madgraph_replay(self):
        report = json.loads((ROOT/'validation/amplitudes/scalar_results.json').read_text())
        self.assertEqual(len(report['points']),26)
        for row in report['points']:
            c = report['cards'][row['card']]
            a = self.engine.amplitude(row['process'])
            values = dict(c)
            if row['cosine'] is not None:
                s = row['energy']**2
                m,n = (c[str(a.masses[i])] for i in [0,2])
                shift = m*m+n*n-s/2
                delta = 2*row['cosine']*((s/4-m*m)*(s/4-n*n))**0.5
                values.update(s=s,t=shift+delta,u=shift-delta)
            e = a.squared*a.symmetry_factor
            val = float(e.subs({x:values[x.name] for x in e.free_symbols}))
            self.assertAlmostEqual(val/row['madgraph'],1,delta=1e-9)
