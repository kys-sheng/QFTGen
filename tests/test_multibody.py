import json
from pathlib import Path
import tempfile
import unittest

from qftgen import Model
from qftgen.collider import Theory, catalogue
from qftgen.collider_cli import main
from qftgen.collider_sm import project
from qftgen.multibody import direct,final_radiation

ROOT=Path(__file__).resolve().parents[1]
PORTAL=ROOT/'examples/sm_portal.yaml'


class Multibody(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t=project(Model.load(PORTAL).spec,invisible=['chi'])

    def test_graph_quotient(self):
        for degree,expected in [(3,{3:3,4:7}),(4,{4:2})]:
            t=Theory()
            t.particle('g','g',0)
            t.add(*(['g']*degree))
            rows=direct(t,[('g','g')],4,lambda _:True)
            self.assertEqual({len(f):len(paths) for _,f,paths,_ in rows},expected)

    def test_radiation_and_origin(self):
        r=catalogue(self.t,initial=['u~','u'],depth=1,max_production=3)
        self.assertIn('j + MET',r['by_origin']['direct'])
        self.assertIn('j + MET',r['by_origin']['cascade'])
        self.assertEqual(r['signatures'].count('j + MET'),1)
        p={x['primary']:x for x in r['production']}
        mono=p['chi','chi','g']
        self.assertEqual(len(mono['trees']),2)
        self.assertTrue(all('ISR' in x['features'] for x in mono['trees']))
        self.assertEqual(mono['threshold'],'sqrt(shat) >= m(chi) + m(chi) + 0')
        self.assertTrue(any(r['histories'][i]['origin']=='cascade' for i in p['g','h']['histories']))
        self.assertNotIn(('chi','chi','g','g'),p)
        self.assertTrue(final_radiation('h(b(b,g),b~)'))
        self.assertFalse(final_radiation('h(b(B,g),b~)'))

    def test_fusion_and_association(self):
        r=catalogue(self.t,initial=['d','u'],depth=0,max_production=4)
        p=next(x for x in r['production'] if x['primary']==('chi','chi','d','u'))
        self.assertTrue(any({'VBF','associated'}<=set(x['features']) for x in p['trees']))
        self.assertIn('2j + MET',r['by_origin']['direct'])
        self.assertEqual(r['by_origin']['cascade'],[])

    def test_leptoquark_radiation_and_virtual_exchange(self):
        t=project(Model.load(ROOT/'examples/sm_leptoquark.yaml').spec)
        r=catalogue(t,depth=0,max_production=3,initial=['u','u~'])
        rows={x['primary']:x for x in r['production']}
        pair=rows['S1','S1~','g']
        self.assertTrue(any('FSR' in tree['features'] for tree in pair['trees']))
        self.assertEqual(rows['e+','e-','g']['production_class'],'SM_MODIFIED')
        self.assertEqual(rows['e+','g','mu-']['production_class'],'BSM_INDUCED')

    def test_madgraph_counts(self):
        report=json.loads((ROOT/'validation/multibody_results.json').read_text())
        self.assertFalse(report['mismatches'])
        r=catalogue(self.t,depth=0,max_production=4,summary=True)
        for n in (3,4):
            self.assertEqual(r['primary_counts'][n],report['counts'][str(n)]['positive'])
        self.assertNotIn('production',r)
        self.assertNotIn('histories',r)

    def test_cli_and_bounds(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'summary.json'
            main([str(PORTAL),'--summary','--initial','u','u~','--depth','0',
                  '--max-production','3','--invisible','chi','-o',str(out)])
            r=json.loads(out.read_text())
            self.assertEqual(r['primary_counts'],{'2':1,'3':4})
            self.assertIn('j + MET',r['signatures'])
        with self.assertRaises(ValueError):
            catalogue(self.t,max_production=4,max_final=3)
        with self.assertRaises(ValueError):
            catalogue(self.t,initial=['b','g'],flavours=4)
