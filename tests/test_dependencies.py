import json
from pathlib import Path
import tempfile
import unittest

from qftgen import Model
from qftgen.collider import catalogue, standard_model
from qftgen.collider_cli import main
from qftgen.collider_sm import project
from qftgen.dependencies import minimal

ROOT = Path(__file__).resolve().parents[1]/'examples'


class DependencyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.portal = project(Model.load(ROOT/'sm_portal.yaml').spec, invisible=['chi'])
        cls.virtual = project(Model.load(ROOT/'sm_virtual.yaml').spec)

    def compare(self, t, **opts):
        full = catalogue(t, dependencies=True, **opts)
        small = catalogue(t, dependencies=True, compressed=True, **opts)
        self.assertEqual(full['signature_dependencies'], small['signature_dependencies'])
        self.assertEqual(set(full['signatures']), set(small['signature_dependencies']))
        return full

    def test_sm_paths(self):
        t = standard_model()
        r = self.compare(t, initial=['e-','e+'], primary_filter=['mu-','mu+'], depth=0, include_sm=True)
        s = r['signature_dependencies']['l+ + l-']
        self.assertEqual(s['minimal_coupling_sets'], [['e'],['g_Z'],['y_e','y_mu']])
        self.assertIn(dict(powers={'g_Z':2},conjugate_powers={},masses=['Z','e-','mu-']),s['alternatives'])
        self.assertEqual(len(s['alternatives']),3)
        self.assertEqual(t.factors[tuple(sorted(('W+','u~','d')))],{('V_ud*','g_2')})
        self.assertEqual(t.factors[tuple(sorted(('W-','u','d~')))],{('V_ud','g_2')})

    def test_portal(self):
        r = self.compare(self.portal, initial=['b','b~'], primary_filter=['chi','chi'], depth=0)
        s = r['signature_dependencies']['MET']
        self.assertEqual(s['alternatives'],[dict(powers={'y_b':1,'quartic_2':1,'vev':1},
                         conjugate_powers={},masses=['b','chi','h'])])
        self.assertEqual(s['minimal_coupling_sets'],[['quartic_2','y_b']])
        self.compare(self.portal, initial=['u','u~'], depth=1, max_production=3, max_final=4)

    def test_seagull(self):
        r = self.compare(self.virtual, initial=['g','g'], primary_filter=['S','S~'], depth=0)
        for path in r['production'][0]['mechanisms']:
            self.assertEqual(path['dependencies'][0]['powers'],{'g_s':2})
        self.assertTrue(all(self.virtual.factors.get(v) for v in self.virtual.vertices))
        self.assertEqual(r['factor_sources']['g_s']['input_parameter'],'g_color')

    def test_conjugate_pair(self):
        r = self.compare(self.virtual, initial=['d','d~'], primary_filter=['B','B'],
                         auto_mediators=True, max_decay=3, depth=1)
        for path in r['production'][0]['mechanisms']:
            self.assertEqual(path['dependencies'], [dict(powers={'yukawa_1':1},
                             conjugate_powers={'yukawa_1':1},masses=['B','S','d'])])
        self.assertTrue(r['factor_sources']['yukawa_1']['complex'])
        s = r['signature_dependencies']['6j']
        self.assertIn(['yukawa_1','yukawa_16'],s['minimal_coupling_sets'])
        for term in s['alternatives']:
            self.assertEqual(sum(term['powers'].values())+sum(term['conjugate_powers'].values()),6)
            self.assertIn('S',term['masses'])

    def test_minimal_and_limits(self):
        self.assertEqual(minimal(map(frozenset,['ab','a','bc','abc'])),[['a'],['b','c']])
        t = standard_model()
        opts = dict(initial=['e-','e+'], primary_filter=['mu-','mu+'], depth=0, include_sm=True)
        for small in (False,True):
            with self.assertRaisesRegex(ValueError,'Dependency limit'):
                catalogue(t,dependencies=True,compressed=small,limit=1,**opts)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'out.json'
            for mode in ('--summary','--compressed'):
                main([str(ROOT/'sm_portal.yaml'),'--dependencies',mode,'--initial','b','b~',
                      '--primary','chi','chi','--depth','0','--invisible','chi','-o',str(out)])
                r = json.loads(out.read_text())
                self.assertIn('MET',r['signature_dependencies'])
                self.assertNotIn('histories',r)
